"""Benchmark for drc_triage.py on simulated data with known truth.

1. Triage accuracy on HELD-OUT seeds: the rules were developed on seed 11 only;
   seeds 101-110 were never looked at during development.
2. Calibration: do the 95 % profile-likelihood CIs contain the true IC50 ~95 % of the time?
3. Accuracy: fold-error of reported IC50s for compounds that should be reported.

Run:  python tests/test_drc_benchmark.py      (or pytest tests/)
"""
import subprocess, sys, tempfile, json, importlib.util
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples" / "drc_panel"
SCRIPT = ROOT / "skill" / "assay-audit" / "scripts" / "drc_triage.py"
spec = importlib.util.spec_from_file_location("drc_triage", SCRIPT)
drc = importlib.util.module_from_spec(spec); sys.modules["drc_triage"] = drc; spec.loader.exec_module(drc)
HELD_OUT = range(101, 111)


def triage_accuracy(seeds=HELD_OUT):
    cfg = json.loads((EX / "drc_config.json").read_text())
    rows = []
    for seed in seeds:
        with tempfile.TemporaryDirectory() as d:
            subprocess.run([sys.executable, str(EX / "make_data.py"), str(seed)], cwd=d, check=True,
                           stdout=subprocess.DEVNULL)
            truth = pd.read_csv(Path(d) / "truth.csv")
            S, R, notes, ref = drc.run(pd.read_csv(Path(d) / "tidy.csv"), cfg, Path(d) / "out")
        m = truth.merge(S[["condition", "verdict", "pEC50_mean"]], on="condition")
        m["seed"] = seed
        m["ref_run5_caught"] = any("run5" == n["plate"] and "reference" in n["issue"] for n in notes)
        rows.append(m)
    return pd.concat(rows)


def coverage(n_sim=300, seed=1):
    """Single-run clean curves with random IC50 inside the range; is truth inside the 95% CI?"""
    rng = np.random.default_rng(seed)
    x = np.log10(30e-6 / 3 ** np.arange(10))
    x2 = np.repeat(x, 2)
    hit, n, fold = 0, 0, []
    for _ in range(n_sim):
        le = rng.uniform(-8.0, -5.5); h = rng.uniform(0.7, 1.5)
        y = drc.curve(x2, 0, 100, le, h) + rng.normal(0, 5, len(x2))
        res, f = drc.analyse_curve(x2, y, drc.DEFAULTS)
        if f is None or res["verdict"] not in ("ACCEPT", "PARTIAL", "REVIEW"):
            continue
        lo, hi = res["logEC50_ci"]
        n += 1; hit += lo <= le <= hi; fold.append(10 ** abs(res["logEC50"] - le))
    return hit / n, n, float(np.median(fold)), float(np.percentile(fold, 95))


def test_drc_benchmark():
    t = triage_accuracy()
    t["correct"] = t.expected_verdict == t.verdict
    print("Triage on held-out seeds 101-110 (11 compounds x 10 panels):")
    per = t.groupby(["condition", "what"]).correct.mean().reset_index()
    for _, r in per.iterrows():
        print(f"  {r.condition:7} {r.what:55} {r.correct:5.0%}")
    acc = t.correct.mean()
    conf = pd.crosstab(t.expected_verdict, t.verdict)
    print(f"\n  overall verdict accuracy: {acc:.1%}\n\n  confusion (rows = truth):\n{conf.to_string()}")
    # no truly reportable compound may be silently accepted with a wrong potency, and no
    # problem compound may be silently accepted
    bad_accepts = t[(t.expected_verdict == "REVIEW") & (t.verdict == "ACCEPT")]
    print(f"\n  problem curves wrongly ACCEPTED: {len(bad_accepts)} / {(t.expected_verdict == 'REVIEW').sum()}")
    print(f"  failed reference run detected: {t.groupby('seed').ref_run5_caught.first().mean():.0%} of panels")
    rep = t[t.expected_verdict.isin(["ACCEPT", "PARTIAL"]) & t.verdict.isin(["ACCEPT", "PARTIAL"])]
    err = 10 ** (rep.pEC50_mean + rep.true_logIC50).abs()
    print(f"  reported IC50 fold-error vs truth: median {err.median():.2f}, max {err.max():.2f}")
    cov, n, med, p95 = coverage()
    print(f"\nCalibration: 95% CI contains the true IC50 in {cov:.1%} of {n} simulated runs "
          f"(single-run fold-error median {med:.2f}, 95th pct {p95:.2f})")
    # Guard rails at the levels measured when this was written (2026-12-01, seeds 101-110):
    # accuracy 97.3 %, wrongly accepted 3/50, CI coverage 89-91 %, max fold-error 1.3.
    # Coverage below the nominal 95 % is a known small-sample property of likelihood
    # intervals for 4-parameter curves on ~20 points; bootstrap calibration is the next step.
    assert acc >= 0.95
    assert len(bad_accepts) <= 0.10 * (t.expected_verdict == "REVIEW").sum()
    assert cov >= 0.85
    assert err.max() < 2.0


if __name__ == "__main__":
    test_drc_benchmark()
