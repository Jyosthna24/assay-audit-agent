# -*- coding: utf-8 -*-
"""
drc_triage.py - dose-response (EC50 / IC50) fitting with automated QC triage.

Each fitted potency is returned with a confidence interval and a verdict:

    ACCEPT    clean, fully defined curve
    PARTIAL   real response, but maximal effect < 50 %: relative EC50 reported,
              absolute EC50 not reached (">" top concentration)
    INACTIVE  no response beyond noise / efficacy threshold: EC50 reported as ">" top conc
    REVIEW    a person must look; every reason is listed

What it does, per run (plate) and then across runs:
 1. Normalise every plate to its own controls: 0 % = vehicle (zero-effect) wells, 100 % =
    full-effect control wells. Works for activation (EC50) and inhibition (IC50) alike,
    because % effect always rises with dose. Plates whose controls do not separate
    (Z' below threshold) are flagged, since their % values are unreliable.
 2. Fit by model selection (AICc): full 4PL; 3PL with bottom fixed at 0 %; 2PL with
    bottom 0 % and top 100 %. A flat model is the null for activity (F-test + efficacy threshold).
 3. Confidence: profile-likelihood 95 % CI on log EC50 (asymmetric and honest when the
    curve is poorly defined; can be open-ended, which becomes a ">" or "<" qualifier);
    asymptotic SEs for bottom, top and Hill slope.
 4. QC: EC50 outside the tested range; CI wider than allowed; open CI; implausible Hill
    slope; < 2 concentrations on one side of the EC50; bell-shaped / high-dose drop
    (toxicity, solubility, aggregation); single outlier wells (refit without them and
    report how much potency moves); inverse response.
 5. Across runs: pEC50 mean, SD and geometric-mean EC50 with CI per compound; runs that
    disagree; reference-compound control chart and Minimum Significant Ratio
    (MSR = 10^(2*sqrt(2)*SD), Assay Guidance Manual) as an assay acceptance criterion.

Usage
    python drc_triage.py --data tidy.csv --config drc_config.json --out out

tidy.csv columns: plate, condition, conc, value  (controls have empty/0 conc)
"""
from __future__ import annotations

import argparse
import base64
import json
import math
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

UNIT = {"M": 1.0, "mM": 1e-3, "uM": 1e-6, "µM": 1e-6, "nM": 1e-9, "pM": 1e-12}
DEFAULTS = {
    "controls": {"zero": ["DMSO"], "full": []},
    "conc_unit": "M",
    "reference": None,
    "efficacy_threshold": 20.0,     # % effect a compound must reach to count as active
    "partial_below": 50.0,          # top plateau below this -> PARTIAL
    "max_ci_fold": 10.0,            # 95 % CI on EC50 wider than this -> REVIEW
    "hill_range": [0.4, 4.0],
    "outlier_z": 5.0,
    "run_sd_max": 0.5,              # log units; pEC50 SD across runs above this -> REVIEW
    "reference_limit_log": 0.5,     # reference run outside median +/- this -> run fails
    "zprime_min": 0.4,
    "alpha_active": 0.01,
}


# --------------------------------------------------------------------------- #
# model
# --------------------------------------------------------------------------- #
def sig(x, le, h):
    z = np.clip((le - x) * h, -60, 60)
    return 1.0 / (1.0 + 10.0 ** z)


def curve(x, b, t, le, h):
    return b + (t - b) * sig(x, le, h)


MODELS = {            # name: (fixed bottom, fixed top, n params)
    "4PL": (None, None, 4),
    "3PL_bottom0": (0.0, None, 3),
    "2PL_0_100": (0.0, 100.0, 2),
}


def _linear_rss(x, y, le, h, fb, ft):
    """For fixed log EC50 and Hill slope the model is linear in bottom/top: solve exactly."""
    s = sig(x, le, h)
    if fb is None and ft is None:
        A = np.column_stack([1 - s, s])
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        b, t = coef
    elif ft is None:
        b = fb
        denom = s @ s
        t = (s @ (y - b * (1 - s))) / denom if denom > 0 else b
    else:
        b, t = fb, ft
    r = y - curve(x, b, t, le, h)
    return float(r @ r), b, t


def _profile_rss(x, y, le, fb, ft, hb):
    f = lambda lh: _linear_rss(x, y, le, math.exp(lh), fb, ft)[0]
    res = optimize.minimize_scalar(f, bounds=(math.log(hb[0]), math.log(hb[1])), method="bounded",
                                   options={"xatol": 1e-4})
    return res.fun, math.exp(res.x)


@dataclass
class Fit:
    model: str
    n: int
    k: int
    rss: float
    b: float
    t: float
    le: float
    h: float
    aicc: float = np.nan
    ci: tuple = (np.nan, np.nan)
    ci_open: tuple = (False, False)
    se: dict = field(default_factory=dict)


def fit_model(x, y, name, le_lim, hb=(0.1, 10.0)):
    fb, ft, k = MODELS[name]
    n = len(x)
    if n <= k + 1:
        return None
    best = (np.inf, None, None)
    for le in np.linspace(le_lim[0], le_lim[1], 61):
        for h in np.geomspace(hb[0] * 1.5, hb[1] / 1.5, 12):
            r = _linear_rss(x, y, le, h, fb, ft)[0]
            if r < best[0]:
                best = (r, le, h)

    def obj(p):
        le, lh = p
        if not (le_lim[0] <= le <= le_lim[1]) or not (math.log(hb[0]) <= lh <= math.log(hb[1])):
            return 1e300
        return _linear_rss(x, y, le, math.exp(lh), fb, ft)[0]

    res = optimize.minimize(obj, [best[1], math.log(best[2])], method="Nelder-Mead",
                            options={"xatol": 1e-6, "fatol": 1e-10, "maxiter": 4000})
    le, h = res.x[0], math.exp(res.x[1])
    rss, b, t = _linear_rss(x, y, le, h, fb, ft)
    rss = max(rss, 1e-12)
    aicc = n * math.log(rss / n) + 2 * k + (2 * k * (k + 1)) / max(n - k - 1, 1)
    f = Fit(name, n, k, rss, b, t, le, h, aicc)
    f.se = _asymptotic_se(x, y, f)
    return f


def _asymptotic_se(x, y, f):
    """Numerical Jacobian of the free parameters -> asymptotic standard errors."""
    fb, ft, k = MODELS[f.model]
    names = [n for n, fixed in (("bottom", fb), ("top", ft)) if fixed is None] + ["logEC50", "hill"]
    p0 = {"bottom": f.b, "top": f.t, "logEC50": f.le, "hill": f.h}

    def model(p):
        d = dict(p0); d.update(dict(zip(names, p)))
        return curve(x, d["bottom"], d["top"], d["logEC50"], d["hill"])

    p = np.array([p0[n] for n in names])
    J = np.empty((len(x), len(p)))
    for i in range(len(p)):
        e = 1e-6 * max(1.0, abs(p[i]))
        pp, pm = p.copy(), p.copy(); pp[i] += e; pm[i] -= e
        J[:, i] = (model(pp) - model(pm)) / (2 * e)
    dof = max(f.n - len(p), 1)
    try:
        cov = np.linalg.pinv(J.T @ J) * f.rss / dof
        return {n: float(math.sqrt(max(cov[i, i], 0))) for i, n in enumerate(names)}
    except np.linalg.LinAlgError:
        return {}


def profile_ci(x, y, f, le_lim, level=0.95, hb=(0.1, 10.0)):
    """Profile-likelihood CI for log EC50: values whose best RSS stays below
    RSS_min * (1 + F(1, dof) / dof)."""
    fb, ft, k = MODELS[f.model]
    dof = max(f.n - k, 1)
    thr = f.rss * (1 + stats.f.ppf(level, 1, dof) / dof)
    grid_lo = np.linspace(f.le, le_lim[0], 80)
    grid_hi = np.linspace(f.le, le_lim[1], 80)

    def crossing(grid):
        prev = grid[0]
        for g in grid[1:]:
            r, _ = _profile_rss(x, y, g, fb, ft, hb)
            if r > thr:
                lo, hi = prev, g          # bisection between last inside and first outside
                for _ in range(30):
                    mid = (lo + hi) / 2
                    if _profile_rss(x, y, mid, fb, ft, hb)[0] > thr:
                        hi = mid
                    else:
                        lo = mid
                return (lo + hi) / 2, False
            prev = g
        return grid[-1], True             # never left the region: open-ended

    lo, lo_open = crossing(grid_lo)
    hi, hi_open = crossing(grid_hi)
    f.ci, f.ci_open = (lo, hi), (lo_open, hi_open)
    return f


# --------------------------------------------------------------------------- #
# one curve -> fit + QC flags
# --------------------------------------------------------------------------- #
def analyse_curve(x, y, cfg):
    """x = log10 molar concentration, y = % effect."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    out = {"n_points": len(x), "n_conc": len(np.unique(x)), "reasons": []}
    xmin, xmax = x.min(), x.max()
    le_lim = (xmin - 3, xmax + 3)
    if out["n_conc"] < 5:
        out.update(verdict="REVIEW", reasons=["fewer than 5 concentrations"])
        return out, None
    # activity: flat vs 4PL
    full = fit_model(x, y, "4PL", le_lim)
    rss0 = float(np.sum((y - y.mean()) ** 2))
    df1, df2 = 3, max(len(x) - 4, 1)
    Fv = ((rss0 - full.rss) / df1) / (full.rss / df2) if full.rss > 0 else np.inf
    p_active = float(stats.f.sf(Fv, df1, df2))
    rho = stats.spearmanr(x, y)[0]
    xs = np.unique(x)
    means = np.array([y[x == v].mean() for v in xs])
    max_eff = float(means.max())
    out.update(p_active=p_active, max_mean_effect=max_eff, spearman=rho)
    if rho < -0.5 and p_active < cfg["alpha_active"] and means[-1] < -cfg["efficacy_threshold"]:
        out["reasons"].append("inverse response: effect goes the opposite way to the full-effect control")
    if p_active >= cfg["alpha_active"] or max_eff < cfg["efficacy_threshold"]:
        out.update(verdict="INACTIVE", model="flat", EC50_qualifier=">",
                   logEC50=xmax, logEC50_ci=(xmax, np.inf))
        if out["reasons"]:
            out["verdict"] = "REVIEW"
        return out, None
    # model selection by AICc
    fits = [f for f in (fit_model(x, y, m, le_lim) for m in MODELS) if f is not None]
    fits = [f for f in fits if f.t > f.b]                         # must rise
    if not fits:
        out.update(verdict="REVIEW", reasons=out["reasons"] + ["no rising curve fits the data"])
        return out, None
    f = min(fits, key=lambda f: f.aicc)
    profile_ci(x, y, f, le_lim)
    resid = y - curve(x, f.b, f.t, f.le, f.h)
    s = 1.4826 * np.median(np.abs(resid - np.median(resid))) or resid.std(ddof=1)
    out.update(model=f.model, bottom=f.b, top=f.t, hill=f.h, logEC50=f.le,
               logEC50_ci=f.ci, ci_open=f.ci_open, se=f.se, rss=f.rss, resid_sd=float(s),
               R2=1 - f.rss / rss0 if rss0 else np.nan)
    R = out["reasons"]
    # --- QC rules ---
    lo, hi = f.ci
    if f.le > xmax:
        R.append("EC50 above the top concentration (extrapolated)")
    if f.le < xmin:
        R.append("EC50 below the lowest concentration (extrapolated)")
    if f.ci_open[0] or f.ci_open[1]:
        R.append("95% CI on EC50 is open-ended (curve does not define it)")
    elif 10 ** (hi - lo) > cfg["max_ci_fold"]:
        R.append(f"95% CI on EC50 spans {10 ** (hi - lo):.0f}-fold (> {cfg['max_ci_fold']:.0f})")
    hl, hh = cfg["hill_range"]
    if not (hl <= f.h <= hh):
        R.append(f"Hill slope {f.h:.2f} outside {hl}-{hh} (steep: aggregation/stoichiometric; shallow: mixed mechanisms)")
    below, above = int(np.sum(xs < f.le)), int(np.sum(xs > f.le))
    if min(below, above) < 2 and xmin <= f.le <= xmax:
        R.append(f"EC50 defined by {min(below, above)} concentration(s) on one side")
    # bell shape: observed effect falls at the top doses relative to the peak and to the fit
    peak = int(np.argmax(means))
    drop = means[peak] - means[-1]
    top_resid = np.mean([resid[x == v].mean() for v in xs[-2:]])
    if peak < len(xs) - 1 and drop > max(20.0, 3 * s) and top_resid < -2 * s:
        R.append(f"bell-shaped: effect drops {drop:.0f}% after the peak at the top doses "
                 "(toxicity, solubility or aggregation); top doses may need excluding")
    # single outlier wells: refit without and report the potency shift
    if s > 0 and len(x) >= 10:
        z = np.abs(resid) / s
        j = int(np.argmax(z))
        if z[j] > cfg["outlier_z"]:
            keep = np.ones(len(x), bool); keep[j] = False
            g = fit_model(x[keep], y[keep], f.model, le_lim)
            shift = abs(g.le - f.le) if g else np.nan
            out["outlier"] = {"log_conc": float(x[j]), "value": float(y[j]), "robust_z": float(z[j]),
                              "logEC50_shift_without_it": float(shift)}
            if shift > 0.15:
                R.append(f"outlier well at log conc {x[j]:.2f} (z={z[j]:.1f}) moves EC50 {10 ** shift:.1f}-fold")
            else:
                out.setdefault("notes", []).append(
                    f"outlier well at log conc {x[j]:.2f} (z={z[j]:.1f}); potency robust to it ({10 ** shift:.2f}-fold)")
    # verdict and qualifiers
    q = ""
    if f.le > xmax or f.ci_open[1]:
        q = ">"
    if f.le < xmin or f.ci_open[0]:
        q = "<"
    out["EC50_qualifier"] = q
    if f.t < cfg["partial_below"]:
        out["partial"] = True
        out["absolute_EC50_qualifier"] = ">"   # never reaches 50 % effect
    if R:
        out["verdict"] = "REVIEW"
    elif out.get("partial"):
        out["verdict"] = "PARTIAL"
    else:
        out["verdict"] = "ACCEPT"
    return out, f


# --------------------------------------------------------------------------- #
# dataset level
# --------------------------------------------------------------------------- #
def normalise(df, cfg, notes):
    zero, full = cfg["controls"]["zero"], cfg["controls"]["full"]
    rows = []
    for p, d in df.groupby("plate"):
        z = d.loc[d.condition.isin(zero), "value"]; fl = d.loc[d.condition.isin(full), "value"]
        if len(z) < 2:
            notes.append({"plate": p, "issue": "no zero-effect control: plate not normalised"}); continue
        if full and len(fl) < 2:
            notes.append({"plate": p, "issue": "no full-effect control: plate not normalised"}); continue
        m0 = z.mean(); m1 = fl.mean() if full else np.nan
        win = m1 - m0
        zp = 1 - 3 * (z.std(ddof=1) + fl.std(ddof=1)) / abs(win) if full and win else np.nan
        rows.append({"plate": p, "zero_mean": m0, "full_mean": m1, "Z_prime": zp,
                     "direction": "activation" if win > 0 else "inhibition"})
        d = d.copy()
        d["effect"] = 100 * (d["value"] - m0) / win if full else d["value"] - m0
        yield_rows = d
        rows[-1]["_d"] = yield_rows
    qc = pd.DataFrame([{k: v for k, v in r.items() if k != "_d"} for r in rows])
    if len(qc):
        for _, r in qc.iterrows():
            if np.isfinite(r.Z_prime) and r.Z_prime < cfg["zprime_min"]:
                notes.append({"plate": r.plate, "issue": f"Z' {r.Z_prime:.2f} < {cfg['zprime_min']}: "
                              "controls barely separate, % effect on this plate is unreliable"})
        dirs = qc.direction.unique()
        if len(dirs) > 1:
            notes.append({"plate": "all", "issue": f"controls point in different directions on different plates: {dict(zip(qc.plate, qc.direction))}"})
    data = pd.concat([r["_d"] for r in rows]) if rows else df.iloc[:0]
    return data, qc


def run(df, cfg, out):
    cfg = {**DEFAULTS, **cfg, "controls": {**DEFAULTS["controls"], **cfg.get("controls", {})}}
    out = Path(out); (out / "figures").mkdir(parents=True, exist_ok=True)
    notes = []
    df = df.copy()
    df["plate"] = df["plate"].astype(str); df["condition"] = df["condition"].astype(str).str.strip()
    df["value"] = pd.to_numeric(df["value"], errors="coerce")
    df["conc"] = pd.to_numeric(df["conc"], errors="coerce")
    data, plate_qc = normalise(df, cfg, notes)
    unit = UNIT[cfg["conc_unit"]]
    cmp = data[data.conc > 0].copy()
    cmp["x"] = np.log10(cmp["conc"] * unit)
    bad_plates = {n["plate"] for n in notes if "Z'" in n["issue"] or "not normalised" in n["issue"]}

    per_run, fits = [], {}
    for (c, p), d in cmp.groupby(["condition", "plate"]):
        res, f = analyse_curve(d.x.values, d.effect.values, cfg)
        if p in bad_plates:
            res["reasons"] = res.get("reasons", []) + ["plate failed normalisation QC"]
            res["verdict"] = "REVIEW"
        res.update(condition=c, plate=p)
        per_run.append(res); fits[(c, p)] = (d, f)
    R = pd.DataFrame(per_run)
    # reference compound control chart
    ref_rows, failed_runs = None, set()
    ref = cfg.get("reference")
    if ref and ref in set(R.condition):
        rr = R[(R.condition == ref) & R.verdict.isin(["ACCEPT", "PARTIAL"])][["plate", "logEC50"]].copy()
        rr["pEC50"] = -rr.logEC50
        if len(rr) >= 3:
            med = rr.pEC50.median()
            rr["deviation_log"] = rr.pEC50 - med
            rr["within_limit"] = rr.deviation_log.abs() <= cfg["reference_limit_log"]
            failed_runs = set(rr.loc[~rr.within_limit, "plate"])
            good = rr[rr.within_limit]
            sd = good.pEC50.std(ddof=1) if len(good) >= 2 else np.nan
            msr = 10 ** (2 * math.sqrt(2) * sd) if np.isfinite(sd) else np.nan
            ref_rows = {"table": rr, "median_pEC50": med, "sd_pEC50": sd, "MSR": msr}
            missing = set(R.plate) - set(rr.plate)
            for p in missing:
                notes.append({"plate": p, "issue": f"reference '{ref}' has no acceptable fit on this run"})
                failed_runs.add(p)
            for p in failed_runs:
                notes.append({"plate": p, "issue": f"reference '{ref}' potency outside median +/- "
                              f"{cfg['reference_limit_log']} log: whole run fails acceptance"})
    if failed_runs:
        m = R.plate.isin(failed_runs)
        R.loc[m, "verdict"] = "RUN_FAILED"
    # across runs, per compound
    summ = []
    xmax_by_c = cmp.groupby("condition")["x"].max()
    xmin_by_c = cmp.groupby("condition")["x"].min()
    for c, g_all in R.groupby("condition"):
        g = g_all[g_all.verdict != "RUN_FAILED"]
        usable = g[g.verdict.isin(["ACCEPT", "PARTIAL"])]
        pe = -usable.logEC50.astype(float)
        n = len(pe)
        row = {"condition": c, "n_runs": len(g), "n_usable": n, "n_runs_failed": int(len(g_all) - len(g)),
               "verdicts": dict(g.verdict.value_counts())}
        if n:
            mean, sd = pe.mean(), (pe.std(ddof=1) if n > 1 else np.nan)
            half = stats.t.ppf(0.975, n - 1) * sd / math.sqrt(n) if n > 1 else np.nan
            row.update(pEC50_mean=mean, pEC50_sd=sd, EC50_geomean_M=10 ** -mean,
                       EC50_ci_low_M=10 ** -(mean + half) if n > 1 else np.nan,
                       EC50_ci_high_M=10 ** -(mean - half) if n > 1 else np.nan,
                       top_mean=float(usable.top.mean()), hill_mean=float(usable.hill.mean()))
        reasons, examples = {}, {}
        for r in g.reasons:
            for x in r:
                key = re.sub(r"(?<![A-Za-z\d])-?\d+(\.\d+)?", "#", x.split(" (")[0])
                reasons[key] = reasons.get(key, 0) + 1
                examples.setdefault(key, x)
        reasons = {examples[k] if v == 1 else k.replace("#", "…"): v for k, v in reasons.items()}
        notes_c = [nn for lst in g.get("notes", pd.Series(dtype=object)).dropna() for nn in lst]
        row["notes"] = notes_c
        if "outlier" in g:
            oc = [round(o["log_conc"], 2) for o in g.outlier.dropna() if isinstance(o, dict)]
            if oc:
                common = max(set(oc), key=oc.count)
                if oc.count(common) >= max(2, len(g) / 2):
                    reasons[f"outlier at the same concentration (log {common}) in {oc.count(common)} of {len(g)} runs: "
                            "systematic dilution or dispensing error, not noise"] = oc.count(common)
        if n > 1 and sd > cfg["run_sd_max"]:
            reasons[f"runs disagree: pEC50 SD {sd:.2f} log across runs (> {cfg['run_sd_max']})"] = n
        vc = g.verdict.value_counts()
        top2 = vc.sort_values(ascending=False)
        verdict = "REVIEW" if len(top2) > 1 and top2.iloc[0] == top2.iloc[1] else top2.idxmax()
        if any(k.startswith(("runs disagree", "outlier at the same concentration")) for k in reasons):
            verdict = "REVIEW"
        if verdict == "ACCEPT" and (g.verdict == "PARTIAL").sum() >= len(g) / 2:
            verdict = "PARTIAL"
        row["verdict"] = verdict
        if verdict == "INACTIVE":
            top_c = cmp.loc[cmp.condition == c, "conc"].max() * unit
            row["EC50_report"] = f"> {top_c:.3g} M"
        elif n:
            q = "".join(sorted(set(usable.EC50_qualifier.dropna()) - {""}))
            row["EC50_report"] = f"{q}{row['EC50_geomean_M']:.3g} M" + (f" (95% CI {row['EC50_ci_low_M']:.3g}-{row['EC50_ci_high_M']:.3g})" if n > 1 else "")
        elif len(g) and g.logEC50.astype(float).median() >= xmax_by_c[c] - 1e-9:
            row["EC50_report"] = f"> {10 ** xmax_by_c[c]:.3g} M (beyond tested range)"
        elif len(g) and g.logEC50.astype(float).median() <= xmin_by_c[c] + 1e-9:
            row["EC50_report"] = f"< {10 ** xmin_by_c[c]:.3g} M (beyond tested range)"
        else:
            row["EC50_report"] = "not reportable"
        row["reasons"] = reasons
        summ.append(row)
    S = pd.DataFrame(summ)
    # write
    Rw = R.copy()
    for col in ("logEC50_ci", "ci_open", "se", "reasons", "outlier", "notes"):
        if col in Rw:
            Rw[col] = Rw[col].map(lambda v: json.dumps(v, default=float) if isinstance(v, (list, tuple, dict)) else v)
    Rw.to_csv(out / "drc_per_run.csv", index=False)
    S.assign(reasons=S.reasons.map(json.dumps), notes=S.notes.map(json.dumps), verdicts=S.verdicts.map(lambda d: json.dumps({k: int(v) for k, v in d.items()}))
             ).to_csv(out / "drc_summary.csv", index=False)
    plate_qc.to_csv(out / "drc_plate_normalisation.csv", index=False)
    if ref_rows:
        ref_rows["table"].to_csv(out / "drc_reference_chart.csv", index=False)
    (out / "drc_notes.json").write_text(json.dumps(notes, indent=1, default=str), encoding="utf-8")
    figs = _figures(cmp, R, S, fits, ref_rows, cfg, out)
    _report(S, R, notes, plate_qc, ref_rows, figs, cfg, out)
    return S, R, notes, ref_rows


COL = {"RUN_FAILED": "#7d3c98", "ACCEPT": "#1e8449", "PARTIAL": "#2874a6", "INACTIVE": "#7f8c8d", "REVIEW": "#c0392b"}


def _figures(cmp, R, S, fits, ref_rows, cfg, out):
    figs = []
    comps = list(S.condition)
    ncol = 4; nrow = math.ceil(len(comps) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 2.8 * nrow), squeeze=False)
    plates = sorted(cmp.plate.unique()); pal = plt.cm.tab10(np.linspace(0, 1, max(len(plates), 2)))
    for ax, c in zip(axes.flat, comps):
        v = S.set_index("condition").loc[c, "verdict"]
        for i, p in enumerate(plates):
            if (c, p) not in fits:
                continue
            d, f = fits[(c, p)]
            ax.plot(d.x, d.effect, "o", ms=2.5, color=pal[i], alpha=.6)
            if f is not None:
                xx = np.linspace(d.x.min() - .5, d.x.max() + .5, 200)
                ax.plot(xx, curve(xx, f.b, f.t, f.le, f.h), "-", lw=1, color=pal[i])
        ax.axhline(0, color="grey", lw=.5); ax.axhline(100, color="grey", lw=.5, ls=":")
        ax.set_title(f"{c}: {v}", fontsize=9, color=COL.get(v, "k"))
        ax.set_xlabel("log10 [M]", fontsize=7); ax.set_ylabel("% effect", fontsize=7); ax.tick_params(labelsize=7)
        for sp in ax.spines.values():
            sp.set_edgecolor(COL.get(v, "k")); sp.set_linewidth(1.5)
    for ax in list(axes.flat)[len(comps):]:
        ax.axis("off")
    fig.tight_layout()
    p = out / "figures" / "drc_panel.png"; fig.savefig(p, dpi=120); plt.close(fig); figs.append(("Curves by compound (one colour per run)", p))
    if ref_rows:
        t = ref_rows["table"]
        fig, ax = plt.subplots(figsize=(7, 3))
        ax.plot(range(len(t)), t.pEC50, "o-", color="#1f4e79")
        m = ref_rows["median_pEC50"]; L = cfg["reference_limit_log"]
        for yv, ls in ((m, "-"), (m + L, "--"), (m - L, "--")):
            ax.axhline(yv, color="grey", ls=ls, lw=1)
        bad = ~t.within_limit.values
        ax.plot(np.arange(len(t))[bad], t.pEC50.values[bad], "o", color="#c0392b", ms=9, mfc="none")
        ax.set_xticks(range(len(t)), t.plate, rotation=45, ha="right", fontsize=8)
        ax.set_ylabel("pEC50"); ax.set_title(f"Reference '{cfg['reference']}' by run; MSR = {ref_rows['MSR']:.2f}")
        p = out / "figures" / "reference_chart.png"; fig.savefig(p, dpi=120, bbox_inches="tight"); plt.close(fig)
        figs.append(("Reference-standard control chart", p))
    return figs


def _report(S, R, notes, plate_qc, ref_rows, figs, cfg, out):
    esc = lambda s: str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    img = lambda p: "data:image/png;base64," + base64.b64encode(Path(p).read_bytes()).decode()
    rows = ""
    for _, r in S.iterrows():
        reasons = "<br>".join(f"{esc(k)} ({v} run{'s' if v > 1 else ''})" for k, v in r.reasons.items())
        rows += (f"<tr><td>{esc(r.condition)}</td><td style='color:{COL.get(r.verdict)};font-weight:600'>{r.verdict}</td>"
                 f"<td>{esc(r.EC50_report)}</td><td>{'' if pd.isna(r.get('pEC50_mean')) else f'{r.pEC50_mean:.2f} ± {r.pEC50_sd:.2f}' if pd.notna(r.get('pEC50_sd')) else f'{r.pEC50_mean:.2f}'}</td>"
                 f"<td>{'' if pd.isna(r.get('top_mean')) else f'{r.top_mean:.0f}%'}</td><td>{r.n_usable}/{r.n_runs}</td><td style='text-align:left'>{reasons}{'<br><i>' + esc('; '.join(r.notes)) + '</i>' if r.notes else ''}</td></tr>")
    ref = ""
    if ref_rows:
        ok = ref_rows["MSR"] < 3
        ref = (f"<p>Reference <b>{esc(cfg['reference'])}</b>: median pEC50 {ref_rows['median_pEC50']:.2f}, "
               f"SD {ref_rows['sd_pEC50']:.2f} log across accepted runs, <b>MSR {ref_rows['MSR']:.2f}</b> "
               f"({'meets' if ok else 'fails'} the common acceptance criterion MSR &lt; 3: two compounds must differ "
               f"by more than {ref_rows['MSR']:.1f}-fold in potency to be called different).</p>")
    n = "".join(f"<li><b>{esc(x['plate'])}</b>: {esc(x['issue'])}</li>" for x in notes)
    html = f"""<!doctype html><meta charset=utf-8><title>Dose-response triage</title>
<style>body{{font:14px/1.45 system-ui,sans-serif;max-width:1150px;margin:2em auto;padding:0 1em}}
table{{border-collapse:collapse;font-size:13px}}td,th{{padding:4px 10px;border-bottom:1px solid #ddd;text-align:right;vertical-align:top}}img{{max-width:100%}}</style>
<h1>Dose-response triage</h1>
<p>Normalised per plate: 0% = {esc(cfg['controls']['zero'])}, 100% = {esc(cfg['controls']['full'])}. Per-run fits with
AICc model selection and profile-likelihood 95% CIs; compound summary = geometric mean across usable runs.</p>
<h2>Compounds</h2><table><tr><th>compound</th><th>verdict</th><th>EC50 / IC50</th><th>pEC50 ± SD</th><th>max effect</th><th>usable runs</th><th>reasons to review <i>(notes)</i></th></tr>{rows}</table>
<h2>Run and plate acceptance</h2>{ref}<ul>{n or '<li>No plate-level problems.</li>'}</ul>
{''.join(f'<h3>{esc(t)}</h3><img src="{img(p)}">' for t, p in figs)}
<p><small>ACCEPT: clean. PARTIAL: real but max effect &lt; {cfg['partial_below']:.0f}% (absolute EC50 not reached). INACTIVE: no response beyond noise/threshold.
REVIEW: a person must look. Flags are prompts to inspect the curve and raw wells, not automatic exclusions.</small></p>"""
    (out / "drc_report.html").write_text(html, encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True); ap.add_argument("--config", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    cfg = json.loads(Path(a.config).read_text(encoding="utf-8"))
    S, R, notes, ref = run(pd.read_csv(a.data), cfg, a.out)
    for _, r in S.iterrows():
        print(f"{r.condition:12} {r.verdict:9} {r.EC50_report:40} {'; '.join(r.reasons) if r.reasons else ''}")
    if ref:
        print(f"\nreference {cfg['reference']}: MSR {ref['MSR']:.2f}")
    for x in notes:
        print(f"[run] {x['plate']}: {x['issue']}")
    print(f"\nReport: {Path(a.out, 'drc_report.html').resolve()}")


if __name__ == "__main__":
    main()
