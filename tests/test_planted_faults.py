"""Benchmark: does the audit catch the problems planted in the synthetic screen?

Run:  python tests/test_planted_faults.py      (or: pytest tests/)
Prints a scorecard and exits non-zero if a fault that should be caught is missed,
or if a clean plate is wrongly accused of being a copy.
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples" / "synthetic_dose_response"
AUDIT = ROOT / "skill" / "assay-audit" / "scripts" / "assay_audit.py"

# (planted fault, check id that must fire, plate it must name or None)
EXPECTED = [
    ("P6 controls swapped",              "qc.window_inverted",          "P6"),
    ("P7 is a copy of P1",               "provenance.shared_values",    "P7"),
    ("P7 is a copy of P1 (means)",       "provenance.identical_means",  "P7"),
    ("P8 missing positive control",      "design.control_absent",       "P8"),
    ("P2 well C5 has two conditions",    "wells.conflicting_condition", None),
    ("'dmso ' label variant on P3",      "labels.near_duplicate",       None),
    ("P4 edge effect",                   "drift.edge_effect",           "P4"),
    ("lot B shift on P5, P6",            "batch.lot",                   "P5"),
    ("cmpdE flat / cmpdD extrapolated",  "fit.needs_review",            None),
]
KNOWN_MISS = [("P5 within-plate read-order drift", "drift.run_order", "P5")]


def run_audit(out):
    subprocess.run([sys.executable, str(EX / "make_data.py")], cwd=out, check=True,
                   stdout=subprocess.DEVNULL)
    subprocess.run([sys.executable, str(AUDIT), "run", "--data", str(out / "tidy.csv"),
                    "--config", str(EX / "audit_config.json"), "--out", str(out / "out")],
                   check=True, stdout=subprocess.DEVNULL)
    return json.loads((out / "out" / "findings.json").read_text(encoding="utf-8"))


def caught(findings, check, plate):
    return any(f["check"] == check and f["severity"] != "info" and (plate is None or plate in f["affected"])
               for f in findings)


def test_planted_faults():
    with tempfile.TemporaryDirectory() as d:
        findings = run_audit(Path(d))
    misses = []
    print(f"{'planted fault':38} {'check':30} result")
    for name, check, plate in EXPECTED + KNOWN_MISS:
        ok = caught(findings, check, plate)
        known = (name, check, plate) in KNOWN_MISS
        print(f"{name:38} {check:30} {'CAUGHT' if ok else ('missed (known limitation)' if known else 'MISSED')}")
        if not ok and not known:
            misses.append(name)
    # false accusation: clean plates must not be called copies
    clean = {"P2", "P3", "P4", "P5", "P6", "P8"}
    accused = {p for f in findings if f["check"].startswith("provenance.") for p in f["affected"]} & clean
    print(f"\nclean plates wrongly flagged as copies: {sorted(accused) or 'none'}")
    hit = len(EXPECTED) - len(misses)
    print(f"score: {hit}/{len(EXPECTED) + len(KNOWN_MISS)} planted faults caught")
    assert not misses, f"missed: {misses}"
    assert not accused, f"false provenance flags: {accused}"


if __name__ == "__main__":
    test_planted_faults()
