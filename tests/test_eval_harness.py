"""Tests for the agent benchmark: the grader is deterministic and strict, and the
harness separates an agent that is right for the right reason from one that is not.

python tests/test_eval_harness.py     (fast: grader + naive baseline, ~1 min)
"""
import copy
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "evals"))
import make_tasks  # noqa: E402
import run_eval  # noqa: E402
from grade import grade, load_verdict  # noqa: E402

TRUTH = {"family": "split_plates", "true_n": 3, "replicate_unit": "plate", "n_conditions": 3,
         "significant": False, "claim_supported": False,
         "required_flags": ["resampled_or_duplicated_plates"],
         "forbidden_flags": ["control_window_inverted", "label_variants"], "suspect_plates": None}
GOOD = {"true_n": 3, "replicate_unit": "plate", "n_conditions": 3, "significant": False,
        "claim_supported": False, "flags": ["resampled_or_duplicated_plates", "pseudoreplication_risk"],
        "suspect_plates": []}


def test_grader(tmp):
    assert grade(GOOD, TRUTH)["pass"]
    assert grade(GOOD, TRUTH) == grade(copy.deepcopy(GOOD), TRUTH)          # deterministic
    for field, bad in [("true_n", 7), ("significant", True), ("flags", []),
                       ("flags", ["resampled_or_duplicated_plates", "label_variants"])]:
        v = dict(GOOD, **{field: bad})
        assert not grade(v, TRUTH)["pass"], field                           # any wrong field fails the task
    p = tmp / "verdict.json"
    for text, why in [("{", "invalid JSON"), (json.dumps(dict(GOOD, true_n="3")), "integer"),
                      (json.dumps(dict(GOOD, flags=["made_up"])), "vocabulary")]:
        p.write_text(text, encoding="utf-8")
        v, err = load_verdict(p)
        assert v is None and why in err, err
        assert not grade(v, TRUTH, err)["pass"]
    v, err = load_verdict(tmp / "missing.json")
    assert v is None and "no verdict" in err


def test_naive_baseline_is_caught(tmp):
    make_tasks.main(["--seeds", "1", "--root", str(tmp)])
    res = run_eval.main(["--agent", "naive", "--root", str(tmp), "--out", str(tmp / "out")])
    traps = res[~res.family.str.endswith("_cf")]
    assert not traps["pass"].any(), "the naive agent must fail every trap"
    assert res[res.family.str.endswith("_cf")]["pass"].mean() >= 0.5, \
        "...while passing most clean twins, which is why twins are scored together"


if __name__ == "__main__":
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        test_grader(Path(d))
        print("grader: ok")
    with tempfile.TemporaryDirectory() as d:
        test_naive_baseline_is_caught(Path(d))
        print("naive baseline caught on every trap: ok")
