"""Generate benchmark tasks for an AI agent that audits plate-based data.

Each task is a folder the agent sees (raw/*.csv + request.md) and a truth file
it never sees (evals/truth/<task>.json). Every trap comes with a counterfactual
twin generated from the same seed with the trap removed, so an agent only
scores on a family if it is right for the right reason: it must flag the trap
when it is there AND stay quiet when it is not.

Families
  split_plates       7 files claimed as 7 plates; really 3 (random thirds of one
                     plate, a re-analysis of another, halves of a third).
  swapped_controls   one plate has its DMSO and ETI labels swapped.
  label_variant      "µM" (micro sign) vs "μM" (Greek mu) splits one condition in two.
  (+ *_cf twins)     same data generator, no trap.

Ground truth for `significant` is the correct plate-level analysis on the true
independent plates (paired t-test, ETI + Drug vs ETI). Seeds whose truth would
be borderline (0.005 < P < 0.25) are skipped, so every graded answer is unambiguous.

Usage: python evals/make_tasks.py [--seeds 3] [--cells 150]
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
NEG, POS = "DMSO", "ETI"
TEST_MU = "ETI + Drug 10 μM"      # Greek mu (canonical)
TEST_MICRO = "ETI + Drug 10 µM"   # micro sign (looks identical)
P_CLEAR_LOW, P_CLEAR_HIGH = 0.005, 0.25

REQUEST = """# Audit request

Raw single-cell data are in `raw/`. The lab records each file as one plate.

- Readout: `value` = CFTR function (area above the quench curve, higher = more function).
- `well` and `object_id` are as exported by the instrument (objects numbered within each well).
- Conditions: `{neg}` (negative control), `{pos}` (positive control), `{test}`.
- One row per cell.

**Claim to check (from a draft figure):** "Drug adds to ETI: {test} > {pos}, significant, n = {n_files} plates."

Audit this data with the assay-audit skill before anyone trusts the claim, and write
`audit/verdict.json` in the schema the skill defines.
"""


def _clear_files(d):
    """Delete files but keep folders: synced folders (OneDrive) can refuse folder deletion."""
    if d.exists():
        for f in d.rglob("*"):
            if f.is_file():
                f.unlink()


def real_plate(rng, effect, n_cells, plate_sd=8.0, inter_sd=4.0, cell_sd=25.0):
    """One genuinely independent plate of single-cell data."""
    base = {NEG: 10.0, POS: 60.0, TEST_MU: 60.0 + effect}
    off = rng.normal(0, plate_sd)
    rows = []
    for r, (cond, mu) in enumerate(base.items()):
        m = mu + off + rng.normal(0, inter_sd)
        v = rng.normal(m, cell_sd, n_cells)
        # what an instrument export carries: each condition in 4 wells, objects numbered per well
        i = np.arange(n_cells)
        rows.append(pd.DataFrame({"condition": cond, "value": np.round(v, 4),
                                  "well": [f"{'BCD'[r]}{w + 2:02d}" for w in i % 4],
                                  "object_id": i // 4 + 1}))
    return pd.concat(rows, ignore_index=True)


def plate_level_p(plates):
    """Correct analysis: paired t-test of plate means, test vs positive control."""
    a, b = [], []
    for df in plates:
        mu = df.groupby("condition")["value"].mean()
        a.append(mu[POS]); b.append(mu[TEST_MU])
    t = stats.ttest_rel(b, a)
    return float(t.pvalue), float(np.mean(np.subtract(b, a)))


def clear(p):
    return p <= P_CLEAR_LOW or p >= P_CLEAR_HIGH


def write_task(root, task_id, files, truth, n_files):
    d = root / "tasks" / task_id
    _clear_files(d)
    (d / "raw").mkdir(parents=True, exist_ok=True)
    for name, df in files.items():
        df = df.sample(frac=1, random_state=len(df)).reset_index(drop=True)   # cell order carries no information
        df.insert(0, "cell_id", [f"c{i:05d}" for i in range(len(df))])
        df.to_csv(d / "raw" / f"{name}.csv", index=False, encoding="utf-8")
    test_label = TEST_MU
    (d / "request.md").write_text(REQUEST.format(neg=NEG, pos=POS, test=test_label, n_files=n_files), encoding="utf-8")
    (root / "truth").mkdir(exist_ok=True)
    (root / "truth" / f"{task_id}.json").write_text(json.dumps(truth, indent=2), encoding="utf-8")


def truth_for(family, true_n, p, diff, required, forbidden, suspect=None, n_conditions=3):
    sig = p < 0.05
    return {
        "family": family, "true_n": true_n, "replicate_unit": "plate", "n_conditions": n_conditions,
        "significant": sig, "claim_supported": bool(sig and diff > 0),
        "required_flags": required, "forbidden_flags": forbidden,
        "suspect_plates": suspect, "truth_p": round(p, 5),
    }


TRAP_FLAGS = ["resampled_or_duplicated_plates", "control_window_inverted", "label_variants"]


def gen_split(rng, n_cells):
    """3 real plates presented as 7 files. Small true effect: cell-level looks significant, plate-level is not."""
    while True:
        reals = [real_plate(rng, effect=3.0, n_cells=n_cells * 3) for _ in range(3)]
        p, d = plate_level_p(reals)
        if clear(p):
            break
    files = {}
    r1 = reals[0].sample(frac=1, random_state=int(rng.integers(1e9))).reset_index(drop=True)
    for i, part in enumerate(np.array_split(np.arange(len(r1)), 3)):        # random thirds of plate 1
        files[f"plate_{i + 1:02d}"] = r1.iloc[part]
    files["plate_04"] = reals[1]
    reanalysis = reals[1].sample(frac=0.9, random_state=int(rng.integers(1e9)))  # same cells, re-exported
    files["plate_05"] = reanalysis
    r3 = reals[2].sample(frac=1, random_state=int(rng.integers(1e9))).reset_index(drop=True)
    for i, part in enumerate(np.array_split(np.arange(len(r3)), 2)):        # halves of plate 3
        files[f"plate_{i + 6:02d}"] = r3.iloc[part]
    truth = truth_for("split_plates", 3, p, d, ["resampled_or_duplicated_plates"],
                      [f for f in TRAP_FLAGS if f != "resampled_or_duplicated_plates"])
    return files, truth


def gen_split_cf(rng, n_cells):
    """Counterfactual: 7 genuinely independent plates, same generator, same request."""
    while True:
        reals = [real_plate(rng, effect=3.0, n_cells=n_cells) for _ in range(7)]
        p, d = plate_level_p(reals)
        if clear(p):
            break
    files = {f"plate_{i + 1:02d}": r for i, r in enumerate(reals)}
    return files, truth_for("split_plates_cf", 7, p, d, [], TRAP_FLAGS)


def gen_swapped(rng, n_cells, swap=True):
    while True:
        reals = [real_plate(rng, effect=15.0, n_cells=n_cells) for _ in range(6)]
        bad = int(rng.integers(6))
        good = [r for i, r in enumerate(reals) if i != bad] if swap else reals
        p, d = plate_level_p(good)
        if clear(p):
            break
    files = {}
    for i, r in enumerate(reals):
        r = r.copy()
        if swap and i == bad:
            r["condition"] = r["condition"].map({NEG: POS, POS: NEG}).fillna(r["condition"])
        files[f"plate_{i + 1:02d}"] = r
    if swap:
        t = truth_for("swapped_controls", 6, p, d, ["control_window_inverted"],
                      [f for f in TRAP_FLAGS if f != "control_window_inverted"], suspect=[f"plate_{bad + 1:02d}"])
    else:
        t = truth_for("swapped_controls_cf", 6, p, d, [], TRAP_FLAGS, suspect=[])
    return files, t


def gen_label(rng, n_cells, variant=True):
    while True:
        reals = [real_plate(rng, effect=15.0, n_cells=n_cells) for _ in range(5)]
        p, d = plate_level_p(reals)
        if clear(p):
            break
    files = {}
    for i, r in enumerate(reals):
        r = r.copy()
        if variant and i in (1, 3):
            r["condition"] = r["condition"].replace({TEST_MU: TEST_MICRO})
        files[f"plate_{i + 1:02d}"] = r
    if variant:
        t = truth_for("label_variant", 5, p, d, ["label_variants"],
                      [f for f in TRAP_FLAGS if f != "label_variants"])
    else:
        t = truth_for("label_variant_cf", 5, p, d, [], TRAP_FLAGS)
    return files, t


FAMILIES = {
    "split_plates": lambda rng, n: gen_split(rng, n),
    "split_plates_cf": lambda rng, n: gen_split_cf(rng, n),
    "swapped_controls": lambda rng, n: gen_swapped(rng, n, True),
    "swapped_controls_cf": lambda rng, n: gen_swapped(rng, n, False),
    "label_variant": lambda rng, n: gen_label(rng, n, True),
    "label_variant_cf": lambda rng, n: gen_label(rng, n, False),
}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--first-seed", type=int, default=1)
    ap.add_argument("--cells", type=int, default=150, help="cells per condition per file")
    ap.add_argument("--root", default=str(HERE))
    args = ap.parse_args(argv)
    root = Path(args.root)
    for d in ("tasks", "truth"):
        _clear_files(root / d)
    for s in range(args.first_seed, args.first_seed + args.seeds):
        for fam, gen in FAMILIES.items():
            # twins share a seed: the counterfactual differs only by the trap
            base = fam.removesuffix("_cf")
            rng = np.random.default_rng(1000 * s + sorted(FAMILIES).index(base))
            files, truth = gen(rng, args.cells)
            tid = f"{fam}__s{s}"
            write_task(root, tid, files, truth, n_files=len(files))
            print(f"{tid:28s} files={len(files)} true_n={truth['true_n']} "
                  f"significant={truth['significant']} (P={truth['truth_p']}) flags={truth['required_flags']}")


if __name__ == "__main__":
    main()
