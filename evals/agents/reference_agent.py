"""Upper baseline: the deterministic audit script plus scripted judgement.

It does what the skill asks an LLM agent to do, but with fixed rules instead of
judgement, so it shows how far the checks alone get. It is not a substitute for
the LLM agent: it cannot read an unfamiliar file layout or investigate a flag.

  1. adapter: raw/*.csv -> audit/tidy.csv (plate = file name, source_file kept)
  2. run assay_audit.py
  3. map findings to the verdict's flag vocabulary
  4. decide the independent units: plates linked by provenance findings are one unit
  5. plate-level paired t-test on those units, after merging label variants and
     leaving out plates whose control window is inverted
"""
import json
import os
import subprocess
import sys
import unicodedata
from pathlib import Path

import numpy as np
from scipy import stats

from _common import read_raw, read_request, write_verdict

AUDIT = Path(os.environ.get("AUDIT_SCRIPT") or
             Path(__file__).resolve().parents[2] / "skill" / "assay-audit" / "scripts" / "assay_audit.py")
# Only CRITICAL provenance findings (exact evidence) merge plates; warnings are prompts to look.
PROVENANCE = {"provenance.shared_values", "provenance.indistinguishable_plates", "provenance.identical_means",
              "provenance.complementary_object_ids"}


def linked_pairs(f):
    """Plate pairs a provenance finding says are not independent."""
    pairs = []
    for p in f["evidence"].get("pairs", []):
        if isinstance(p, dict) and "plate_a" in p:
            pairs.append((p["plate_a"], p["plate_b"]))
        elif "group_a" in p:
            pairs.append((p["group_a"].split(" | ")[0], p["group_b"].split(" | ")[0]))
    if not pairs and f["check"] == "provenance.identical_means" and len(f["affected"]) >= 2:
        pairs = [(f["affected"][0], x) for x in f["affected"][1:]]
    return pairs


def components(plates, pairs):
    parent = {p: p for p in plates}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in pairs:
        if a in parent and b in parent:
            parent[find(a)] = find(b)
    groups = {}
    for p in plates:
        groups.setdefault(find(p), []).append(p)
    return list(groups.values())


def main(workdir):
    wd = Path(workdir)
    neg, pos, test = read_request(wd)
    df = read_raw(wd)
    (wd / "audit").mkdir(exist_ok=True)
    df.to_csv(wd / "audit" / "tidy.csv", index=False, encoding="utf-8")
    cfg = {"title": "eval task", "replicate_unit": "plate",
           "controls": {"negative": [neg], "positive": [pos]},
           "comparisons": [[pos, test]],
           "claims": [{"text": "test adds to positive control", "a": pos, "b": test,
                       "significant": True, "direction": "b>a"}],
           "figures": False}
    (wd / "audit" / "audit_config.json").write_text(json.dumps(cfg, ensure_ascii=False), encoding="utf-8")
    subprocess.run([sys.executable, str(AUDIT), "run", "--data", str(wd / "audit" / "tidy.csv"),
                    "--config", str(wd / "audit" / "audit_config.json"), "--out", str(wd / "audit" / "out")],
                   check=True, capture_output=True)
    findings = json.loads((wd / "audit" / "out" / "findings.json").read_text(encoding="utf-8"))

    flags, suspect, pairs = set(), set(), []
    for f in findings:
        c = f["check"]
        if c in PROVENANCE and f["severity"] == "critical":
            flags.add("resampled_or_duplicated_plates")
            pairs += linked_pairs(f)
        elif c == "qc.window_inverted":
            flags.add("control_window_inverted")
            suspect |= set(f["affected"])
        elif c == "labels.near_duplicate":
            flags.add("label_variants")
        elif c == "stats.pseudoreplication_risk":
            flags.add("pseudoreplication_risk")

    df["condition"] = df["condition"].map(lambda s: unicodedata.normalize("NFKC", s).strip())
    canon = unicodedata.normalize("NFKC", test).strip()
    units = components(sorted(df.plate.unique()), pairs)
    pm = df.groupby(["plate", "condition"])["value"].mean().unstack()
    a, b = [], []
    for u in units:
        keep = [p for p in u if p not in suspect]
        if not keep:
            continue
        m = pm.loc[keep].mean()
        if np.isfinite(m.get(pos, np.nan)) and np.isfinite(m.get(canon, np.nan)):
            a.append(m[pos]); b.append(m[canon])
    p = stats.ttest_rel(b, a).pvalue if len(a) >= 2 else 1.0
    sig = bool(p < 0.05)
    # every number the verdict's notes quote is saved by code first (checked by evals/guards.py)
    (wd / "audit" / "out" / "verdict_stats.json").write_text(json.dumps(
        {"p_value": float(p), "n_units_tested": len(a), "true_n": len(units),
         "mean_positive": float(np.mean(a)) if a else None, "mean_test": float(np.mean(b)) if b else None}),
        encoding="utf-8")
    write_verdict(wd, {
        "true_n": len(units),
        "replicate_unit": "plate",
        "n_conditions": int(df.condition.nunique()),
        "significant": sig,
        "claim_supported": bool(sig and np.mean(b) > np.mean(a)),
        "flags": sorted(flags),
        "suspect_plates": sorted(suspect),
        "notes": f"{len(units)} independent units {units}; paired t on {len(a)} units, P = {p:.3g}.",
    })


if __name__ == "__main__":
    main(sys.argv[1])
