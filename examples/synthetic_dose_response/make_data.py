"""Synthetic 96-well dose-response screen with KNOWN planted problems (ground truth for testing).
Planted:
 1 P4  edge effect (+35% on edge wells)
 2 P5  within-plate drift with read order
 3 P5,P6 reagent lot B shifts signal down 15%
 4 P6  positive and negative control labels swapped
 5 cmpdE flat (inactive) -> fit must be flagged, not reported as an EC50
 6 cmpdD EC50 above the top concentration -> flagged as extrapolated
 7 P2  well C5 appears twice with two different conditions
 8 P3  some DMSO wells labelled 'dmso ' (label variant)
 9 P7  is an exact copy of P1 under a new name
10 P8  missing the positive control
"""
import numpy as np, pandas as pd
rng = np.random.default_rng(7)
rows_ = "ABCDEFGH"; concs = 10.0 ** np.arange(-9, -5.0 + 1e-9, 4 / 7)   # 8 points, 1 nM..10 uM
cmpds = {"cmpdA": -7.0, "cmpdB": -6.5, "cmpdC": -7.5, "cmpdD": -4.5, "cmpdE": None}
def resp(logc, le):
    return 10 + (90 - 10) / (1 + 10 ** ((le - logc) * 1.0)) if le is not None else np.full_like(logc, 12.0)
recs = []
for p in range(1, 9):
    plate = f"P{p}"; lot = "B" if p in (5, 6) else "A"
    layout = []
    for ci, (c, le) in enumerate(cmpds.items()):           # rows A-E? use columns: compound pairs over rows
        for k, conc in enumerate(concs):
            for rep in range(2):
                r = rows_[(ci * 2 + rep) % 8] if ci < 4 else rows_[rep]
                col = k + 1 if ci < 4 else k + 1
                layout.append((c, conc, np.log10(conc), le))
    # simple deterministic layout: compound i occupies rows 2i,2i+1 (A..H for 4 compounds), cmpdE on cols 9-12 of rows A-D (4 conc pts doubled)
    wells = []
    for ci, (c, le) in enumerate(list(cmpds.items())[:4]):
        for rep in range(2):
            for k, conc in enumerate(concs):
                wells.append((f"{rows_[ci*2+rep]}{k+1}", c, conc, le))
    for i, conc in enumerate(concs):
        wells.append((f"{rows_[i]}9", "cmpdE", conc, None)); wells.append((f"{rows_[i]}10", "cmpdE", conc, None))
    for i in range(8):
        wells.append((f"{rows_[i]}11", "DMSO", np.nan, None)); wells.append((f"{rows_[i]}12", "REF_activator", np.nan, None))
    for order, (w, c, conc, le) in enumerate(wells):
        if c == "DMSO": v = 10 + rng.normal(0, 3)
        elif c == "REF_activator": v = 90 + rng.normal(0, 5)
        else: v = resp(np.log10(conc), le) + rng.normal(0, 4)
        row, col = w[0], int(w[1:])
        if p == 4 and (row in "AH" or col in (1, 12)): v *= 1.35
        if p == 5: v *= 1 + 0.006 * order
        if lot == "B": v *= 0.85
        recs.append({"plate": plate, "well": w, "condition": c, "conc": conc, "value": round(v, 6),
                     "run_order": order, "lot": lot, "date": f"2026-11-{p+1:02d}"})
df = pd.DataFrame(recs)
m = df.plate == "P6"
df.loc[m, "condition"] = df.loc[m, "condition"].map(lambda c: {"DMSO": "REF_activator", "REF_activator": "DMSO"}.get(c, c))
dup = df[(df.plate == "P2") & (df.well == "A1")].copy(); dup["well"] = "C5"
df = pd.concat([df, dup])
m = (df.plate == "P3") & (df.condition == "DMSO") & df.well.isin(["A11", "B11", "C11"])
df.loc[m, "condition"] = "dmso "
p1 = df[df.plate == "P1"].copy(); p1["plate"] = "P7"; p1["date"] = "2026-11-08"
df = pd.concat([df[df.plate != "P7"], p1])
df = df[~((df.plate == "P8") & (df.condition == "REF_activator"))]
df.to_csv("tidy.csv", index=False)
print(df.groupby(["plate", "condition"]).size().unstack())
