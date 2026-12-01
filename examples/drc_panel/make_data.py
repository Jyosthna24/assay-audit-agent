"""Simulated IC50 screen (inhibition assay) with known truth, for benchmarking drc_triage.py.

6 runs (plates). 10-point, 3-fold dilution from 30 uM, duplicates. Raw signal falls with
inhibition: vehicle (DMSO) ~ 5000, full-inhibition control (MAX_INH) ~ 800.
truth.csv gives the expected verdict and true IC50 for every compound.
"""
import sys
import numpy as np, pandas as pd
SEED = int(sys.argv[1]) if len(sys.argv) > 1 else 11   # 11 = development seed
rng = np.random.default_rng(SEED)
conc_uM = 30 / 3 ** np.arange(10)                 # 30 uM .. 1.5 nM
x = np.log10(conc_uM * 1e-6)
HI, LO = 5000.0, 800.0

def inh(le, h=1.0, top=100.0, bottom=0.0):
    return lambda xx: bottom + (top - bottom) / (1 + 10 ** ((le - xx) * h))

truth = {
 "cmpd01": ("ACCEPT",   inh(-7.0),            "clean, IC50 100 nM"),
 "cmpd02": ("ACCEPT",   inh(-6.0),            "clean, IC50 1 uM"),
 "cmpd03": ("ACCEPT",   inh(-8.0, 1.3),       "clean, IC50 10 nM"),
 "cmpd04": ("INACTIVE", lambda xx: 0 * xx,    "no activity"),
 "cmpd05": ("PARTIAL",  inh(-6.5, 1, 35),     "partial inhibitor, max 35%"),
 "cmpd06": ("REVIEW",   inh(-4.0),            "IC50 100 uM, above top concentration"),
 "cmpd07": ("REVIEW",   None,                 "bell-shaped: full inhibition then loss at top doses"),
 "cmpd08": ("REVIEW",   inh(-6.5),            "one outlier well near the IC50 in every run"),
 "cmpd09": ("REVIEW",   inh(-6.5, 6.0),       "Hill slope 6"),
 "cmpd10": ("REVIEW",   None,                 "runs disagree ~100-fold"),
 "REF":    ("ACCEPT",   inh(-6.7),            "reference, IC50 200 nM; run 5 shifted 10-fold"),
}
true_le = {"cmpd01": -7, "cmpd02": -6, "cmpd03": -8, "cmpd05": -6.5, "cmpd06": -4, "cmpd08": -6.5,
           "cmpd09": -6.5, "REF": -6.7}
rows = []
for run in range(1, 7):
    plate = f"run{run}"
    for w in range(16):
        rows.append((plate, "DMSO", np.nan, HI + rng.normal(0, 200)))
        rows.append((plate, "MAX_INH", np.nan, LO + rng.normal(0, 120)))
    for c, (_, f, _) in truth.items():
        if c == "cmpd07":
            eff = inh(-7.0)(x) - 70 / (1 + 10 ** ((-5.3 - x) * 2))
        elif c == "cmpd10":
            eff = inh(-7.5 if run % 2 else -5.5)(x)
        elif c == "REF" and run == 5:
            eff = inh(-5.7)(x)
        else:
            eff = f(x)
        for rep in range(2):
            e = eff + rng.normal(0, 4, len(x))
            if c == "cmpd08" and rep == 0:
                e = e.copy(); e[4] = e[4] + 45 if e[4] < 50 else e[4] - 45   # x[4] = 370 nM, at the IC50 (316 nM)
            raw = HI - e / 100 * (HI - LO)
            rows += [(plate, c, cu, r) for cu, r in zip(conc_uM, raw)]
df = pd.DataFrame(rows, columns=["plate", "condition", "conc", "value"])
df.to_csv("tidy.csv", index=False)
pd.DataFrame([{"condition": c, "expected_verdict": v, "true_logIC50": true_le.get(c), "what": d}
              for c, (v, _, d) in truth.items()]).to_csv("truth.csv", index=False)
print(df.groupby("condition").size())
