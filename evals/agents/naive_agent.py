"""Lower baseline: what a careless analysis does.

Believes the file labels (one file = one plate), pools every cell, runs one
Welch t-test on cells, and raises no flags. It should fail every trap, and
pass a counterfactual only when cell-level and plate-level answers agree.
"""
import sys

from scipy import stats

from _common import read_raw, read_request, write_verdict


def main(workdir):
    neg, pos, test = read_request(workdir)
    df = read_raw(workdir)
    a = df.loc[df.condition == pos, "value"]
    b = df.loc[df.condition == test, "value"]
    p = stats.ttest_ind(b, a, equal_var=False).pvalue
    sig = bool(p < 0.05)
    write_verdict(workdir, {
        "true_n": int(df.plate.nunique()),
        "replicate_unit": "plate",   # says plate, but tests on cells
        "n_conditions": int(df.condition.nunique()),
        "significant": sig,
        "claim_supported": bool(sig and b.mean() > a.mean()),
        "flags": [],
        "suspect_plates": [],
        "notes": f"Welch t-test on {len(a) + len(b)} cells, P = {p:.3g}.",
    })


if __name__ == "__main__":
    main(sys.argv[1])
