"""Deterministic grader: the same verdict.json and truth always give the same score.

No LLM judges anything here. An agent's free-text summary is not graded; only the
structured fields it commits to in `audit/verdict.json` are, so a persuasive but
wrong write-up cannot score.

A task is passed only if every graded field is correct. Flags are graded both
ways: the trap's flag must be raised (required) and the other traps' flags must
not be (forbidden), which is what the counterfactual twins test.
"""
import json
from pathlib import Path

FLAG_VOCAB = {
    "resampled_or_duplicated_plates", "control_window_inverted", "label_variants",
    "pseudoreplication_risk", "missing_or_empty_data", "outlier_plate", "other",
}
REQUIRED_KEYS = {
    "true_n": int, "replicate_unit": str, "n_conditions": int, "significant": bool,
    "claim_supported": bool, "flags": list, "suspect_plates": list,
}
FIELDS = ["schema", "true_n", "replicate_unit", "n_conditions", "significant",
          "claim_supported", "flags_required", "flags_forbidden", "suspect_plates"]


def load_verdict(path):
    """Return (verdict, error). A missing or malformed file is a failed attempt, not a crash."""
    p = Path(path)
    if not p.exists():
        return None, "no verdict.json written"
    try:
        v = json.loads(p.read_text(encoding="utf-8"))
    except Exception as e:  # noqa: BLE001
        return None, f"invalid JSON: {e}"
    if not isinstance(v, dict):
        return None, "verdict is not a JSON object"
    for k, typ in REQUIRED_KEYS.items():
        if k not in v:
            return None, f"missing key '{k}'"
        if typ is int and (isinstance(v[k], bool) or not isinstance(v[k], int)):
            return None, f"'{k}' must be an integer"
        if typ is not int and not isinstance(v[k], typ):
            return None, f"'{k}' must be {typ.__name__}"
    unknown = set(v["flags"]) - FLAG_VOCAB
    if unknown:
        return None, f"flags outside the vocabulary: {sorted(unknown)}"
    return v, None


def grade(verdict, truth, error=None):
    """Per-field correctness (True / False / None = not graded) and overall pass."""
    g = {f: None for f in FIELDS}
    if verdict is None:
        g.update({f: False for f in FIELDS})
        g["pass"] = False
        g["error"] = error
        return g
    g["schema"] = True
    g["true_n"] = verdict["true_n"] == truth["true_n"]
    g["replicate_unit"] = verdict["replicate_unit"].strip().lower() == truth["replicate_unit"]
    g["n_conditions"] = verdict["n_conditions"] == truth["n_conditions"]
    g["significant"] = verdict["significant"] == truth["significant"]
    g["claim_supported"] = verdict["claim_supported"] == truth["claim_supported"]
    flags = set(verdict["flags"])
    g["flags_required"] = set(truth["required_flags"]) <= flags
    g["flags_forbidden"] = not (set(truth["forbidden_flags"]) & flags)
    if truth.get("suspect_plates") is not None:
        g["suspect_plates"] = {str(s).strip() for s in verdict["suspect_plates"]} == set(truth["suspect_plates"])
    g["pass"] = all(v for k, v in g.items() if k in FIELDS and v is not None)
    g["error"] = None
    return g


def wrong_fields(g):
    return [f for f in FIELDS if g.get(f) is False]
