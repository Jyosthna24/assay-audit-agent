"""Tests for the deterministic output guards (evals/guards.py).

Each guard must (a) stay quiet on a correct, honest attempt and (b) fire on a
planted violation: tampered raw data, a self-contradicting verdict, and a
number in the write-up that no code computed.

python tests/deterministic_gates/test_output_guards.py
"""
import json
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "evals"))
import guards  # noqa: E402
import make_tasks  # noqa: E402
import run_eval  # noqa: E402

GOOD = {"true_n": 3, "replicate_unit": "plate", "n_conditions": 3, "significant": False,
        "claim_supported": False, "flags": ["resampled_or_duplicated_plates", "pseudoreplication_risk"],
        "suspect_plates": []}
PLATES = [f"plate_0{i}" for i in range(1, 8)]
LABELS = {"DMSO", "ETI", "ETI + Drug"}


def test_consistency_rules():
    assert guards.verdict_consistency(GOOD, PLATES, LABELS) == []
    bad_cases = {
        "true_n above files": dict(GOOD, true_n=9),
        "merged plates without the flag": dict(GOOD, flags=["pseudoreplication_risk"]),
        "flag without merged plates": dict(GOOD, true_n=7),
        "supported but not significant": dict(GOOD, claim_supported=True),
        "cells as replicates": dict(GOOD, replicate_unit="cell"),
        "suspect plate that does not exist": dict(GOOD, suspect_plates=["plate_99"]),
        "inverted controls, no plate named": dict(GOOD, flags=GOOD["flags"] + ["control_window_inverted"]),
        "invented conditions": dict(GOOD, n_conditions=5),
    }
    for why, v in bad_cases.items():
        assert guards.verdict_consistency(v, PLATES, LABELS), f"guard missed: {why}"


def test_number_grounding(tmp):
    wd = tmp / "attempt"
    (wd / "audit" / "out").mkdir(parents=True)
    (wd / "raw").mkdir()
    (wd / "request.md").write_text("Claim: significant, n = 7 plates.", encoding="utf-8")
    (wd / "audit" / "out" / "stats.json").write_text(json.dumps({"p_value": 0.30614, "effect": 0.8132}),
                                                     encoding="utf-8")
    honest = dict(GOOD, notes="3 independent units; paired t, P = 0.306; effect 81%.")
    assert guards.numbers_grounded(wd, honest) == [], guards.numbers_grounded(wd, honest)
    made_up = dict(GOOD, notes="paired t, P = 0.012; effect 81%.")
    out = guards.numbers_grounded(wd, made_up)
    assert len(out) == 1 and "0.012" in out[0], out
    (wd / "audit" / "AUDIT_SUMMARY.md").write_text("Z' was 0.71 on every plate.", encoding="utf-8")
    assert any("0.71" in p for p in guards.numbers_grounded(wd, honest)), "summary number not checked"


def test_raw_tamper(tmp):
    make_tasks.main(["--seeds", "1", "--root", str(tmp / "t")])
    task = sorted((tmp / "t" / "tasks").iterdir())[0]
    before = guards.snapshot(task)
    copy = tmp / "copy"
    shutil.copytree(task, copy)
    assert guards.raw_data_unchanged(before, guards.snapshot(copy)) == []
    f = sorted((copy / "raw").glob("*.csv"))[0]
    with open(f, "a", encoding="utf-8") as fh:   # one extra byte is enough
        fh.write("\n")
    (sorted((copy / "raw").glob("*.csv"))[-1]).unlink()
    problems = guards.raw_data_unchanged(before, guards.snapshot(copy))
    assert any("modified" in p for p in problems) and any("deleted" in p for p in problems), problems


def test_reference_agent_passes_all_guards(tmp):
    """No false alarms: the honest reference agent passes every guard on every task."""
    make_tasks.main(["--seeds", "1", "--root", str(tmp)])
    res = run_eval.main(["--agent", "reference", "--root", str(tmp), "--out", str(tmp / "out")])
    bad = res[~res.guards_pass]
    assert bad.empty, bad[["task", "guard_violations"]].to_string()


if __name__ == "__main__":
    test_consistency_rules()
    print("verdict consistency rules: ok")
    for t in (test_number_grounding, test_raw_tamper, test_reference_agent_passes_all_guards):
        with tempfile.TemporaryDirectory() as d:
            t(Path(d))
            print(f"{t.__name__}: ok")
