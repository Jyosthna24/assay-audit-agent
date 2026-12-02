# -*- coding: utf-8 -*-
"""
assay_audit.py - data-agnostic audit of plate-based experimental data.

Deterministic checks only: the same tidy table and config always give the same
findings. The agent (see SKILL.md) is responsible for turning arbitrary raw
files into the tidy table and for investigating what this script flags.

Tidy table (CSV), one row per observation (a cell, a well, a replicate...):
    required : plate, condition, value
    optional : well (A1..P24), unit_id, conc, run_order, date, lot,
               group (e.g. compound / genotype), source_file

Commands
    python assay_audit.py profile FILE [FILE ...]     describe raw files
    python assay_audit.py run --data tidy.csv --config audit_config.json --out DIR

Outputs in DIR: findings.json, report.html, unit_means.csv, stats_*.csv,
provenance.json, figures/*.png
"""
from __future__ import annotations

import argparse
import base64
import difflib
import hashlib
import io
import itertools
import json
import math
import platform
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import curve_fit

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

VERSION = "0.1.0"

DEFAULTS = {
    "value_label": "value",
    "replicate_unit": "plate",          # independent unit of replication
    "aggregate": "mean",                # mean | median, observations -> unit
    "alpha": 0.05,
    "controls": {"negative": [], "positive": []},
    "comparisons": [],                  # [[a, b], ...]; empty = all pairs
    "claims": [],                       # [{"a":..,"b":..,"significant":true,"direction":"b>a"}]
    "plate_format": None,               # 96 | 384 | None
    "min_units": 3,
    "min_obs_per_group": 1,
    "zprime_fail": 0.0,
    "zprime_marginal": 0.5,
    "plate_order": None,                # explicit order for control charts
    "exclude_plates": [],               # analysed as a sensitivity run only
    "dose_response": None,              # {"group_by": "group", "fit_per": "pooled"|"plate"}
    "split_lr_warn": 10,                # LR 'one plate split' vs 'independent plates' that triggers a warning
    "figures": True,                    # False: skip figures (faster batch runs)
}


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
class Findings:
    def __init__(self):
        self.items = []

    def add(self, severity, check, message, evidence=None, affected=None):
        assert severity in ("critical", "warning", "info")
        self.items.append({
            "severity": severity, "check": check, "message": message,
            "evidence": _jsonable(evidence or {}), "affected": _jsonable(affected or []),
        })

    def sorted(self):
        order = {"critical": 0, "warning": 1, "info": 2}
        return sorted(self.items, key=lambda f: order[f["severity"]])


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, set)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else round(float(x), 6)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def robust_sd(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 2:
        return np.nan
    mad = np.median(np.abs(x - np.median(x)))
    return 1.4826 * mad if mad > 0 else np.std(x, ddof=1)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fig_to_file(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)
    return path


def holm(pvals):
    p = np.asarray(pvals, float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    idx = np.argsort(p[ok])
    m = ok.sum()
    adj = np.empty(m)
    running = 0.0
    for rank, i in enumerate(idx):
        running = max(running, (m - rank) * p[ok][i])
        adj[i] = min(1.0, running)
    out[ok] = adj
    return out


def parse_well(w):
    m = re.fullmatch(r"\s*([A-Pa-p])\s*0*(\d{1,2})\s*", str(w))
    if not m:
        return None, None
    return m.group(1).upper(), int(m.group(2))


# --------------------------------------------------------------------------- #
# profile: help the agent understand unknown raw files
# --------------------------------------------------------------------------- #
def profile(paths):
    out = []
    for p in paths:
        p = Path(p)
        entry = {"file": str(p), "sha256": sha256(p), "bytes": p.stat().st_size, "tables": []}
        try:
            if p.suffix.lower() in (".xlsx", ".xlsm", ".xls"):
                sheets = pd.read_excel(p, sheet_name=None, nrows=200)
            elif p.suffix.lower() in (".csv", ".txt", ".tsv"):
                sep = "\t" if p.suffix.lower() == ".tsv" else None
                sheets = {"(csv)": pd.read_csv(p, sep=sep, engine="python", nrows=200)}
            else:
                entry["note"] = "unsupported type; inspect manually"
                out.append(entry)
                continue
        except Exception as e:  # noqa: BLE001
            entry["error"] = repr(e)
            out.append(entry)
            continue
        for name, d in sheets.items():
            cols = []
            for c in d.columns[:80]:
                s = d[c]
                info = {"name": str(c), "dtype": str(s.dtype), "n_unique": int(s.nunique()),
                        "n_missing": int(s.isna().sum())}
                if s.dtype == object or s.nunique() <= 25:
                    info["examples"] = [str(v) for v in s.dropna().unique()[:8]]
                else:
                    info["range"] = [float(np.nanmin(s)), float(np.nanmax(s))] if pd.api.types.is_numeric_dtype(s) else None
                cols.append(info)
            looks = []
            names = " ".join(str(c).lower() for c in d.columns)
            if re.search(r"plate", names): looks.append("has plate column")
            if re.search(r"\bwell\b|^well", names): looks.append("has well column")
            if re.search(r"cond|treat|sample|compound|drug", names): looks.append("has condition-like column")
            if d.shape[1] > 3 and all(pd.api.types.is_numeric_dtype(d[c]) for c in d.columns):
                looks.append("wide numeric: columns may be conditions (melt needed)")
            entry["tables"].append({"name": str(name), "shape_first_200_rows": list(d.shape),
                                    "columns": cols, "hints": looks,
                                    "head": d.head(3).astype(str).values.tolist()})
        out.append(entry)
    return out


# --------------------------------------------------------------------------- #
# audit
# --------------------------------------------------------------------------- #
class Audit:
    def __init__(self, df, cfg, out):
        self.cfg = {**DEFAULTS, **cfg}
        self.cfg["controls"] = {**DEFAULTS["controls"], **(cfg.get("controls") or {})}
        self.out = Path(out)
        self.figdir = self.out / "figures"
        self.F = Findings()
        self.figs = []        # (title, path)
        self.tables = {}      # name -> DataFrame
        self.df = self._prepare(df)

    # ---------------- preparation & validation ---------------- #
    def _prepare(self, df):
        F = self.F
        df = df.copy()
        df.columns = [str(c).strip() for c in df.columns]
        missing = [c for c in ("plate", "condition", "value") if c not in df.columns]
        if missing:
            raise SystemExit(f"tidy table is missing required columns: {missing}")
        df["plate"] = df["plate"].astype(str).str.strip()
        df["condition"] = df["condition"].astype(str)
        raw_labels = sorted(df["condition"].unique())
        stripped = df["condition"].str.strip()
        changed = sorted(set(df["condition"][df["condition"] != stripped]))
        if changed:
            F.add("warning", "labels.whitespace",
                  "Condition labels with leading/trailing spaces were found; they were stripped.",
                  {"labels": changed})
        df["condition"] = stripped
        n0 = len(df)
        df["value"] = pd.to_numeric(df["value"], errors="coerce")
        bad = df["value"].isna() | ~np.isfinite(df["value"])
        if bad.any():
            sev = "warning" if bad.mean() > 0.01 else "info"
            per = df[bad].groupby(["plate", "condition"]).size().sort_values(ascending=False)
            F.add(sev, "values.missing",
                  f"{int(bad.sum())} of {n0} observations have missing or non-numeric values and were dropped.",
                  {"by_plate_condition_top": per.head(10).to_dict()})
        df = df[~bad].copy()
        if "conc" in df.columns:
            df["conc"] = pd.to_numeric(df["conc"], errors="coerce")
        if "run_order" in df.columns:
            ro = pd.to_numeric(df["run_order"], errors="coerce")
            if ro.isna().all():
                ro = pd.to_datetime(df["run_order"], errors="coerce").astype("int64")
            df["run_order"] = ro
        self.raw_labels = raw_labels
        return df

    def check_labels(self):
        import unicodedata
        labels = sorted(self.df["condition"].unique())
        lookalike = [l for l in labels if unicodedata.normalize("NFKC", l) != l or not l.isascii()]
        if lookalike:
            self.F.add("info", "labels.unicode",
                       "Labels contain non-ASCII characters (e.g. µ micro sign vs μ Greek mu look identical "
                       "but do not match). Check that every file uses the same characters.",
                       {"labels": lookalike})
        norm = {l: re.sub(r"[\s_\-\.]+", "", unicodedata.normalize("NFKC", l).lower()) for l in labels}
        pairs = []
        for a, b in itertools.combinations(labels, 2):
            if norm[a] == norm[b]:
                pairs.append((a, b, 1.0))
            else:
                r = difflib.SequenceMatcher(None, norm[a], norm[b]).ratio()
                if r >= 0.9 and len(norm[a]) > 3:
                    pairs.append((a, b, round(r, 2)))
        if pairs:
            self.F.add("warning", "labels.near_duplicate",
                       "Some condition labels look like spelling variants of each other. If they are the "
                       "same condition, the data are split; if not, confirm the naming is intentional.",
                       {"pairs": pairs})
        # unknown controls
        for kind in ("negative", "positive"):
            for c in self.cfg["controls"][kind]:
                if c not in labels:
                    self.F.add("critical", "config.control_missing",
                               f"{kind} control '{c}' is not a condition in the data.",
                               {"conditions": labels})

    def check_design(self):
        df, F = self.df, self.F
        counts = df.pivot_table(index="plate", columns="condition", values="value", aggfunc="size").fillna(0).astype(int)
        self.tables["design_counts"] = counts
        holes = [(p, c) for p in counts.index for c in counts.columns if counts.loc[p, c] == 0]
        if holes:
            F.add("warning", "design.incomplete",
                  f"{len(holes)} plate x condition combinations have no data. Paired/blocked "
                  "comparisons lose those plates.", {"missing": holes[:40]})
        for kind in ("negative", "positive"):
            for c in self.cfg["controls"][kind]:
                if c in counts.columns:
                    lacking = counts.index[counts[c] == 0].tolist()
                    if lacking:
                        F.add("critical", "design.control_absent",
                              f"Plates without the {kind} control '{c}': these plates cannot be QC'd "
                              "or normalised against it.", affected=lacking)
        mo = self.cfg["min_obs_per_group"]
        if mo > 1:
            low = counts[(counts > 0) & (counts < mo)].stack()
            if len(low):
                F.add("warning", "design.low_count",
                      f"{len(low)} plate x condition groups have fewer than {mo} observations.",
                      {"groups": {f"{p} | {c}": int(n) for (p, c), n in low.items()}})
        units = counts.gt(0).sum()
        few = units[units < self.cfg["min_units"]]
        if len(few):
            F.add("warning", "design.few_units",
                  f"Conditions measured on fewer than {self.cfg['min_units']} independent "
                  f"{self.cfg['replicate_unit']}s.", {"units_per_condition": few.to_dict()})
        # wells
        if "well" in df.columns:
            parsed = df["well"].map(parse_well)
            badw = df.loc[parsed.map(lambda t: t[0] is None), "well"].unique()
            if len(badw):
                F.add("warning", "wells.unparseable", "Well IDs that are not like A1..P24.",
                      {"examples": [str(x) for x in badw[:10]]})
            fmt = self.cfg["plate_format"]
            if fmt in (96, 384):
                maxr, maxc = ("H", 12) if fmt == 96 else ("P", 24)
                oor = df.loc[parsed.map(lambda t: t[0] is not None and (t[0] > maxr or t[1] > maxc)), "well"].unique()
                if len(oor):
                    F.add("critical", "wells.out_of_range",
                          f"Wells outside a {fmt}-well plate: wrong plate format or mislabelled data.",
                          {"wells": [str(x) for x in oor[:20]]})
            wc = df.groupby(["plate", "well"])["condition"].nunique()
            clash = wc[wc > 1]
            if len(clash):
                ex = df.set_index(["plate", "well"]).loc[clash.index[:10], "condition"]
                F.add("critical", "wells.conflicting_condition",
                      "The same plate and well carries more than one condition: a swapped or "
                      "mislabelled sample, or two plates sharing a name.",
                      {"examples": ex.groupby(level=[0, 1]).unique().map(list).to_dict()})

    def check_duplicated_data(self):
        """Continuous measurements should practically never repeat exactly.
        Shared values between two groups means copied, resampled or re-analysed data."""
        df = self.df
        groups = {}
        for (p, c), s in df.groupby(["plate", "condition"])["value"]:
            v = s.to_numpy()
            if len(v) < 5:
                continue
            r = np.round(v, 9)
            vals, cnt = np.unique(r, return_counts=True)
            keep = vals[(cnt == 1) & (vals != 0) & (vals != 1) & (np.abs(vals - np.round(vals)) > 1e-9)]
            if len(keep) >= 5:
                groups[(p, c)] = set(keep.tolist())
        hits = []
        keys = list(groups)
        for a, b in itertools.combinations(keys, 2):
            if a[0] == b[0]:
                continue  # same plate, different conditions: handled below
            sa, sb = groups[a], groups[b]
            inter = len(sa & sb)
            if inter == 0:
                continue
            frac = inter / min(len(sa), len(sb))
            if frac >= 0.05:
                hits.append({"group_a": f"{a[0]} | {a[1]}", "group_b": f"{b[0]} | {b[1]}",
                             "shared_values": inter, "fraction_of_smaller": round(frac, 3)})
        for p in df["plate"].unique():
            ks = [k for k in keys if k[0] == p]
            for a, b in itertools.combinations(ks, 2):
                inter = len(groups[a] & groups[b])
                frac = inter / max(1, min(len(groups[a]), len(groups[b])))
                if frac >= 0.05:
                    hits.append({"group_a": f"{a[0]} | {a[1]}", "group_b": f"{b[0]} | {b[1]}",
                                 "shared_values": inter, "fraction_of_smaller": round(frac, 3)})
        if hits:
            plates = sorted({h["group_a"].split(" | ")[0] for h in hits} | {h["group_b"].split(" | ")[0] for h in hits})
            self.F.add("critical", "provenance.shared_values",
                       "Different groups share identical measurement values. Independent measurements "
                       "should not repeat exactly, so these 'plates' or conditions are probably copies, "
                       "re-analyses or random splits of the same data, and are NOT independent replicates.",
                       {"pairs": sorted(hits, key=lambda h: -h["fraction_of_smaller"])[:30]},
                       affected=plates)
        self.shared_value_hits = hits
        self._indistinguishable_plates()
        self._complementary_object_ids()

    @staticmethod
    def _split_likelihood_ratios(g, t):
        """For each plate pair: LR of its condition-mean differences under 'same plate' (sampling
        error only) vs 'independent plates' (plus plate offset and plate x condition variance,
        estimated by two-way moments from all plates). Also the largest LR the design could give."""
        M = g["mean"].unstack(); V = (g["var"] / g["size"]).unstack()
        full = M.dropna(axis=1)
        lr = np.full(len(t), np.nan); lrmax = np.full(len(t), np.nan)
        if full.shape[0] < 3 or full.shape[1] < 2:
            return lr, lrmax
        P, K = full.shape
        resid = full.sub(full.mean(axis=0), axis=1).sub(full.mean(axis=1), axis=0) + full.values.mean()
        ms_res = float((resid.values ** 2).sum()) / ((P - 1) * (K - 1))
        ms_plate = K * float(full.mean(axis=1).var(ddof=1))
        vbar = float(V[full.columns].values.mean())
        s_int = max(ms_res - vbar, 0.0)
        s_off = max((ms_plate - ms_res) / K, 0.0)
        for i, (a, b) in enumerate(zip(t.plate_a, t.plate_b)):
            cols = [c for c in full.columns if np.isfinite(V.loc[a, c]) and np.isfinite(V.loc[b, c])]
            k = len(cols)
            if k < 2:
                continue
            d = (M.loc[a, cols] - M.loc[b, cols]).to_numpy(float)
            S = np.diag((V.loc[a, cols] + V.loc[b, cols]).to_numpy(float))
            G = S + 2 * s_int * np.eye(k) + 2 * s_off * np.ones((k, k))
            ll_s = stats.multivariate_normal(np.zeros(k), S).logpdf(d)
            ll_g = stats.multivariate_normal(np.zeros(k), G).logpdf(d)
            lr[i] = math.exp(min(ll_s - ll_g, 700))
            lrmax[i] = math.exp(min(0.5 * (np.linalg.slogdet(G)[1] - np.linalg.slogdet(S)[1]), 700))
        return lr, lrmax

    def _complementary_object_ids(self):
        """Exact provenance evidence from identifiers. Instrument exports number the objects (cells)
        in each well. Independent plates each have their own complete numbering, so two plates'
        (well, object_id) keys overlap heavily. Random subsets of ONE acquisition instead hold
        disjoint, gappy pieces of the same numbering that fill each other's gaps."""
        df = self.df
        if not {"well", "object_id"} <= set(df.columns):
            return
        ids = pd.to_numeric(df["object_id"], errors="coerce")
        d = df.assign(object_id=ids).dropna(subset=["object_id"])
        keys = {p: set(zip(s["well"].astype(str), s["object_id"].astype(int))) for p, s in d.groupby("plate")}

        def gap(k):
            per = {}
            for w, o in k:
                per.setdefault(w, []).append(o)
            tot = sum(max(v) for v in per.values())
            return 1 - sum(len(v) for v in per.values()) / tot if tot else 0.0
        gaps = {p: gap(k) for p, k in keys.items()}
        hits = []
        for a, b in itertools.combinations(sorted(keys), 2):
            ka, kb = keys[a], keys[b]
            if not ka or not kb or not ({w for w, _ in ka} & {w for w, _ in kb}):
                continue
            overlap = len(ka & kb) / min(len(ka), len(kb))
            g_union = gap(ka | kb)
            if overlap < 0.01 and min(gaps[a], gaps[b]) > 0.2 and g_union < min(gaps[a], gaps[b]) - 0.1:
                hits.append({"plate_a": a, "plate_b": b, "id_overlap": round(overlap, 4),
                             "gap_a": round(gaps[a], 3), "gap_b": round(gaps[b], 3),
                             "gap_combined": round(g_union, 3)})
        if hits:
            self.F.add("critical", "provenance.complementary_object_ids",
                       "These 'plates' hold disjoint pieces of the SAME object numbering: each has gaps in its "
                       "(well, object_id) sequence that the other fills. Independent plates each number their "
                       "own objects from the start. These are subsets of one acquisition, not independent replicates.",
                       {"pairs": hits}, affected=sorted({h["plate_a"] for h in hits} | {h["plate_b"] for h in hits}))

    def _indistinguishable_plates(self):
        """Independent plates differ by more than sampling error (plate effects). Two 'plates'
        that agree within sampling error on every condition look like one plate split in parts
        (e.g. random subsets of its cells), even when they share no values."""
        df = self.df
        g = df.groupby(["plate", "condition"])["value"].agg(["mean", "var", "size"])
        if g["size"].median() < 20:
            return  # needs many observations per group (e.g. single cells)
        plates = sorted(df.plate.unique())
        rows = []
        for a, b in itertools.combinations(plates, 2):
            if a not in g.index.get_level_values(0) or b not in g.index.get_level_values(0):
                continue
            ca, cb = g.loc[a], g.loc[b]
            common = ca.index.intersection(cb.index)
            common = [c for c in common if ca.loc[c, "size"] >= 20 and cb.loc[c, "size"] >= 20]
            if len(common) < 3:
                continue
            z = [(ca.loc[c, "mean"] - cb.loc[c, "mean"]) /
                 math.sqrt(ca.loc[c, "var"] / ca.loc[c, "size"] + cb.loc[c, "var"] / cb.loc[c, "size"])
                 for c in common]
            chi = float(np.sum(np.square(z)))
            p = stats.chi2.sf(chi, len(common))
            rows.append({"plate_a": a, "plate_b": b, "n_conditions": len(common),
                         "chi2": chi, "p_no_plate_difference": p, "max_abs_z": float(np.max(np.abs(z)))})
        if not rows:
            return
        t = pd.DataFrame(rows)
        # median pair: what normal plate-to-plate difference looks like in this dataset
        typical = t["chi2"].median() / t["n_conditions"].median()
        # Likelihood ratio 'one plate split in parts' vs 'two independent plates', with independent
        # plate differences modelled from this dataset's own plate and plate x condition variance.
        # Means alone are weak evidence when there are few conditions: two genuine plates with
        # similar offsets look like a split (benchmark: evals/). So this is a WARNING that asks for
        # the acquisition metadata, never proof. Exact evidence (shared values, complementary
        # object IDs) is what makes a provenance finding critical.
        t["lr_same_plate"], t["lr_max_possible"] = self._split_likelihood_ratios(g, t)
        self.tables["plate_pair_similarity"] = t
        sus = t[(t["p_no_plate_difference"] > 0.05) & (t["lr_same_plate"] >= self.cfg["split_lr_warn"])]
        if len(sus) and typical > 3:
            self.F.add("warning", "provenance.indistinguishable_plates",
                       "These plate pairs agree within sampling error and are more likely under 'one plate "
                       f"split in parts' than under 'two independent plates' (likelihood ratio >= "
                       f"{self.cfg['split_lr_warn']:g}). Means alone CANNOT prove this: independent plates with "
                       "similar offsets look the same, especially with few conditions. Check acquisition IDs, "
                       "barcodes, object or cell IDs and the file history of these plates.",
                       {"pairs": sus.sort_values("lr_same_plate", ascending=False).round(4).to_dict(orient="records"),
                        "typical_chi2_per_condition": typical,
                        "largest_ratio_this_design_can_give": float(t["lr_max_possible"].median())},
                       affected=sorted(set(sus.plate_a) | set(sus.plate_b)))
        ratio = (t["chi2"] / t["n_conditions"]) / typical if typical > 0 else None
        if ratio is not None and typical > 3:
            per_cond = t["chi2"] / t["n_conditions"]
            near = t[(ratio < 0.2) & (per_cond < 6) & (t["p_no_plate_difference"] <= 0.05)]
            if len(near):
                self.F.add("warning", "provenance.unusually_similar_plates",
                           "These plate pairs differ, but far less than typical plate pairs here (<20% of the "
                           "typical plate-to-plate difference). Consistent with two analysis runs or two "
                           "acquisitions of the same plate. Check their source files and acquisition IDs.",
                           {"pairs": near.assign(fraction_of_typical=ratio[near.index]).round(4).to_dict(orient="records")},
                           affected=sorted(set(near.plate_a) | set(near.plate_b)))

    # ---------------- unit means ---------------- #
    def unit_means(self):
        agg = self.cfg["aggregate"]
        g = self.df.groupby(["plate", "condition"])["value"]
        um = (g.median() if agg == "median" else g.mean()).rename("value").reset_index()
        um["n_obs"] = g.size().values
        self.um = um
        self.wide = um.pivot(index="plate", columns="condition", values="value")
        if self.cfg["plate_order"]:
            order = [p for p in self.cfg["plate_order"] if p in self.wide.index]
            rest = [p for p in self.wide.index if p not in order]
            self.wide = self.wide.loc[order + rest]
        elif "date" in self.df.columns:
            d = self.df.groupby("plate")["date"].first()
            self.wide = self.wide.loc[d.sort_values(kind="stable").index]
        self.tables["unit_means"] = um
        # identical unit means across plates
        same = {}
        for c in self.wide.columns:
            s = self.wide[c].dropna().round(9)
            for v, g in s[s.duplicated(keep=False)].groupby(s):
                same.setdefault(tuple(sorted(g.index)), []).append(c)
        if same:
            self.F.add("critical", "provenance.identical_means",
                       "Different plates have exactly the same mean for one or more conditions: "
                       "the same data entered twice under different plate names.",
                       {" = ".join(k): v for k, v in same.items()},
                       affected=sorted({p for k in same for p in k}))
        # unit-level outliers
        rows = []
        for c in self.wide.columns:
            s = self.wide[c].dropna()
            if len(s) < 4:
                continue
            rsd = robust_sd(s)
            if not rsd or not np.isfinite(rsd):
                continue
            z = (s - s.median()) / rsd
            for p, zz in z[abs(z) > 3.5].items():
                rows.append({"plate": p, "condition": c, "value": s[p], "robust_z": round(zz, 2)})
        if rows:
            self.F.add("warning", "units.outlier",
                       "Plate means far from the other plates for the same condition (|robust z| > 3.5).",
                       {"outliers": rows})

    # ---------------- per-plate QC ---------------- #
    def plate_qc(self):
        neg, pos = self.cfg["controls"]["negative"], self.cfg["controls"]["positive"]
        if not neg or not pos:
            self.F.add("info", "qc.no_controls",
                       "No negative and positive controls defined, so Z' and assay-window checks were skipped.")
            return
        df = self.df
        rows = []
        for p, d in df.groupby("plate"):
            n = d.loc[d.condition.isin(neg), "value"].to_numpy()
            q = d.loc[d.condition.isin(pos), "value"].to_numpy()
            if len(n) < 2 or len(q) < 2:
                continue
            mn, mp, sn, sp = n.mean(), q.mean(), n.std(ddof=1), q.std(ddof=1)
            win = mp - mn
            zp = 1 - 3 * (sp + sn) / abs(win) if win else -np.inf
            rn, rp = robust_sd(n), robust_sd(q)
            rwin = np.median(q) - np.median(n)
            rzp = 1 - 3 * (rp + rn) / abs(rwin) if rwin else -np.inf
            ssmd = win / math.sqrt(sp ** 2 + sn ** 2) if (sp + sn) > 0 else np.nan
            rows.append({"plate": p, "neg_mean": mn, "pos_mean": mp, "window": win,
                         "neg_CV_%": 100 * sn / abs(mn) if mn else np.nan,
                         "Z_prime": zp, "robust_Z_prime": rzp, "SSMD": ssmd,
                         "n_neg": len(n), "n_pos": len(q)})
        if not rows:
            return
        qc = pd.DataFrame(rows).set_index("plate")
        self.tables["plate_qc"] = qc
        expected = np.sign(np.median(qc["window"]))
        wrong = qc.index[np.sign(qc["window"]) != expected].tolist()
        if wrong:
            self.F.add("critical", "qc.window_inverted",
                       "On these plates the positive control does not move in the same direction as on "
                       "the other plates: the assay failed or the controls are swapped.",
                       {"window_by_plate": qc["window"].to_dict()}, affected=wrong)
        # Z' summaries. When observations are single cells, use robust Z' and say so.
        zcol = "robust_Z_prime"
        fail = qc.index[qc[zcol] < self.cfg["zprime_fail"]].tolist()
        marg = qc.index[(qc[zcol] >= self.cfg["zprime_fail"]) & (qc[zcol] < self.cfg["zprime_marginal"])].tolist()
        single_cell = self.df.groupby(["plate", "condition"]).size().median() >= 20
        if fail:
            self.F.add("info" if single_cell else "warning", "qc.zprime_fail",
                       f"Robust Z' below {self.cfg['zprime_fail']}: controls overlap, so single "
                       "observations cannot separate them. For single-cell data this is common and "
                       "the plate-level window (and SSMD) matter more; for well-level screens it is a failure.",
                       {"robust_Z_prime": qc.loc[fail, zcol].to_dict()}, affected=fail)
        if marg:
            self.F.add("info", "qc.zprime_marginal", "Plates with marginal robust Z'.",
                       {"robust_Z_prime": qc.loc[marg, zcol].to_dict()}, affected=marg)
        # tiny window relative to the others
        w = qc["window"].abs()
        small = qc.index[w < 0.25 * w.median()].tolist()
        if small:
            self.F.add("warning", "qc.window_small",
                       "Assay window (positive minus negative control) under a quarter of the median plate.",
                       {"window_by_plate": qc.loc[small, "window"].to_dict()}, affected=small)

    def profile_consistency(self):
        W = self.wide
        if W.shape[1] < 4 or W.shape[0] < 3:
            return
        rows, flagged = [], []
        for p in W.index:
            others = W.drop(index=p).median()
            mine = W.loc[p]
            ok = mine.notna() & others.notna()
            if ok.sum() < 4:
                continue
            rho, pv = stats.spearmanr(mine[ok], others[ok])
            rows.append({"plate": p, "spearman_vs_other_plates": rho, "n_conditions": int(ok.sum())})
            if rho < 0.2:
                flagged.append(p)
        if rows:
            t = pd.DataFrame(rows).set_index("plate")
            self.tables["plate_profile_consistency"] = t
            if flagged:
                self.F.add("critical", "qc.profile_disagrees",
                           "On these plates the ranking of conditions does not resemble the other plates "
                           "(Spearman < 0.2 against the median of the rest). The plate may have failed, "
                           "been mislabelled, or had its layout swapped.",
                           {"spearman": t.loc[flagged, "spearman_vs_other_plates"].to_dict()},
                           affected=flagged)

    # ---------------- drift and batch ---------------- #
    def drift_and_batch(self):
        df, F = self.df, self.F
        # residual within the smallest treatment group (plate x condition [x concentration]),
        # so dose-response or condition effects cannot masquerade as positional effects
        gkeys = ["plate", "condition"] + (["_conc_key"] if "conc" in df.columns else [])
        if "conc" in df.columns:
            df["_conc_key"] = df["conc"].fillna(-1).round(12)
        df["_resid"] = df["value"] - df.groupby(gkeys)["value"].transform("median")
        sd_all = robust_sd(df["_resid"])
        # run order within plate: residual vs position in the read order relative to the
        # other members of the same treatment group
        if "run_order" in df.columns:
            rows = []
            df["_ro_c"] = df["run_order"] - df.groupby(gkeys)["run_order"].transform("mean")
            for p, d in df.dropna(subset=["run_order"]).groupby("plate"):
                d = d[d["_ro_c"].abs() > 0]
                if len(d) < 10:
                    continue
                rho, pv = stats.spearmanr(d["_ro_c"], d["_resid"])
                rows.append({"plate": p, "rho": rho, "p": pv, "n": len(d)})
            if rows:
                t = pd.DataFrame(rows).set_index("plate")
                self.tables["run_order_drift"] = t
                bad = t[(t["p"] < 0.01) & (t["rho"].abs() > 0.3)]
                if len(bad):
                    F.add("warning", "drift.run_order",
                          "Values drift with acquisition order within a plate (after removing condition "
                          "effects). Conditions read late can look different for technical reasons.",
                          {"spearman": bad.to_dict(orient="index")}, affected=bad.index.tolist())
        # edge / row / column effects
        if "well" in df.columns:
            rc = df["well"].map(parse_well)
            df["_row"] = rc.map(lambda t: t[0])
            df["_col"] = rc.map(lambda t: t[1])
            rows = []
            for p, d in df.dropna(subset=["_row"]).groupby("plate"):
                rws = sorted(d["_row"].unique()); cls = sorted(d["_col"].unique())
                if len(rws) < 3 or len(cls) < 3:
                    continue
                fmt = self.cfg["plate_format"]
                lastr, lastc = ({96: ("H", 12), 384: ("P", 24)}.get(fmt) or (rws[-1], cls[-1]))
                edge = d["_row"].isin(["A", lastr]) | d["_col"].isin([1, lastc])
                if edge.sum() < 3 or (~edge).sum() < 3:
                    continue
                we = d.groupby(["well"]).agg(r=("_resid", "mean"), e=("_row", lambda s: 0))
                we["edge"] = edge.groupby(d["well"]).first()
                a, b = we.loc[we.edge, "r"], we.loc[~we.edge, "r"]
                if len(a) < 3 or len(b) < 3:
                    continue
                u, pv = stats.mannwhitneyu(a, b)
                eff = (a.median() - b.median()) / sd_all if sd_all else np.nan
                rows.append({"plate": p, "edge_minus_interior_in_SD": eff, "p": pv})
            if rows:
                t = pd.DataFrame(rows).set_index("plate")
                self.tables["edge_effects"] = t
                bad = t[(t["p"] < 0.01) & (t["edge_minus_interior_in_SD"].abs() > 0.5)]
                if len(bad):
                    F.add("warning", "drift.edge_effect",
                          "Edge wells differ from interior wells after removing condition effects "
                          "(evaporation or temperature gradient). Check whether any condition sits only on the edge.",
                          {"plates": bad.to_dict(orient="index")}, affected=bad.index.tolist())
        # lot / batch
        if "lot" in df.columns and df["lot"].nunique() > 1:
            # lot varies between plates, so test it at plate level: each plate's offset from the
            # condition medians (log ratio when all values are positive, else difference)
            lm = df.groupby(["plate", "condition"]).agg(v=("value", "mean"), lot=("lot", "first")).reset_index()
            med = lm.groupby("condition")["v"].transform("median")
            positive = (lm["v"] > 0).all() and (med > 0).all()
            lm["off"] = np.log(lm["v"] / med) if positive else lm["v"] - med
            po = lm.groupby("plate").agg(off=("off", "median"), lot=("lot", "first"))
            rows = []
            for lot, g in po.groupby("lot"):
                others = po.loc[po.lot != lot, "off"]
                if len(g) < 2 or len(others) < 2:
                    continue
                sd = robust_sd(others) or np.nan
                shift = g["off"].median() - others.median()
                pmw = stats.mannwhitneyu(g["off"], others).pvalue
                rows.append({"lot": lot, "n_plates": len(g), "plates": list(g.index),
                             "shift": (math.expm1(shift) * 100 if positive else shift),
                             "shift_units": "% vs other lots" if positive else "difference",
                             "shift_in_plate_SDs": shift / sd if sd else np.nan, "mannwhitney_p": pmw})
            if rows:
                t = pd.DataFrame(rows).set_index("lot")
                self.tables["lot_effects"] = t
                bad = t[t["shift_in_plate_SDs"].abs() > 3]
                F.add("warning" if len(bad) else "info", "batch.lot",
                      ("Plates from these lots sit systematically away from the others across conditions "
                       "(shift > 3 plate-to-plate SDs). Confounded with anything else run on those plates."
                       if len(bad) else "No lot shift beyond normal plate-to-plate variation."),
                      {"lots": t.to_dict(orient="index")},
                      affected=[p for ps in bad["plates"] for p in ps] if len(bad) else [])
        # control charts across plates
        for c in self.cfg["controls"]["negative"] + self.cfg["controls"]["positive"]:
            if c not in self.wide.columns:
                continue
            s = self.wide[c].dropna()
            if len(s) < 5:
                continue
            centre, sig = s.median(), robust_sd(s)
            if not sig:
                continue
            z = (s - centre) / sig
            viol = []
            for i, (p, zz) in enumerate(z.items()):
                if abs(zz) > 3:
                    viol.append((p, "beyond 3 SD"))
                if i >= 1 and abs(zz) > 2 and abs(z.iloc[i - 1]) > 2 and np.sign(zz) == np.sign(z.iloc[i - 1]):
                    viol.append((p, "2 consecutive beyond 2 SD, same side"))
                if i >= 6 and (np.sign(z.iloc[i - 6:i + 1]) == np.sign(zz)).all() and zz != 0:
                    viol.append((p, "7 consecutive on one side of the centre (shift)"))
            rho, pv = stats.spearmanr(np.arange(len(s)), s.values)
            if viol or (pv < 0.05 and abs(rho) > 0.5):
                F.add("warning", "drift.control_chart",
                      f"Control '{c}' is out of statistical control across plates "
                      f"(order: {'plate_order/date' if (self.cfg['plate_order'] or 'date' in df.columns) else 'as listed'}).",
                      {"violations": viol, "trend_spearman": rho, "trend_p": pv,
                       "centre": centre, "robust_sd": sig}, affected=sorted({v[0] for v in viol}))
            fig, ax = plt.subplots(figsize=(7, 3))
            ax.plot(range(len(s)), s.values, "o-", color="#1f4e79")
            for k, ls in ((0, "-"), (2, "--"), (3, ":")):
                for sgn in ((1, -1) if k else (1,)):
                    ax.axhline(centre + sgn * k * sig, color="grey", ls=ls, lw=1)
            ax.set_xticks(range(len(s)), s.index, rotation=45, ha="right", fontsize=8)
            ax.set_ylabel(self.cfg["value_label"]); ax.set_title(f"Control chart: {c} (median, ±2, ±3 robust SD)")
            self.figs.append((f"Control chart: {c}", fig_to_file(fig, self.figdir / f"control_{_safe(c)}.png")))
        # within-group outliers
        z = df["_resid"] / df.groupby(["plate", "condition"])["value"].transform(robust_sd)
        frac = (z.abs() > 5).groupby([df["plate"], df["condition"]]).mean()
        heavy = frac[frac > 0.05]
        if len(heavy):
            F.add("warning", "outliers.within_group",
                  "Groups where more than 5% of observations are extreme (|robust z| > 5): "
                  "debris, segmentation errors or saturation. Check the images/traces.",
                  {"fraction_extreme": {f"{p} | {c}": v for (p, c), v in heavy.items()}})

    # ---------------- statistics ---------------- #
    def _block_model(self, um, conds):
        """Additive model value ~ condition + plate on unit means (plate as block).
        Balanced complete data: identical to repeated-measures ANOVA. With holes it is
        the least-squares analogue (Tukey-Kramer contrasts)."""
        d = um[um.condition.isin(conds)].dropna(subset=["value"]).copy()
        plates = sorted(d.plate.unique()); k = len(conds)
        # drop plates with a single condition (no within-plate information)
        keep = d.groupby("plate").condition.nunique()
        d = d[d.plate.isin(keep[keep >= 2].index)]
        plates = sorted(d.plate.unique())
        if len(plates) < 2 or k < 2:
            return None
        X = np.zeros((len(d), k + len(plates) - 1))
        ci = {c: i for i, c in enumerate(conds)}
        pi = {p: i for i, p in enumerate(plates)}
        for r, (c, p) in enumerate(zip(d.condition, d.plate)):
            X[r, ci[c]] = 1
            if pi[p] > 0:
                X[r, k + pi[p] - 1] = 1
        y = d.value.to_numpy()
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        resid = y - X @ beta
        rank = np.linalg.matrix_rank(X)
        df_e = len(y) - rank
        if df_e < 1:
            return None
        mse = resid @ resid / df_e
        XtXi = np.linalg.pinv(X.T @ X)
        # F test for condition vs plate-only model
        Xr = np.column_stack([np.ones(len(d)), X[:, k:]])
        br, *_ = np.linalg.lstsq(Xr, y, rcond=None)
        rss_r = np.sum((y - Xr @ br) ** 2); rss_f = resid @ resid
        df1 = rank - np.linalg.matrix_rank(Xr)
        Fv = ((rss_r - rss_f) / df1) / mse if df1 > 0 else np.nan
        pF = stats.f.sf(Fv, df1, df_e) if df1 > 0 else np.nan
        pairs = []
        for a, b in itertools.combinations(conds, 2):
            L = np.zeros(X.shape[1]); L[ci[a]] = -1; L[ci[b]] = 1
            diff = L @ beta
            se = math.sqrt(L @ XtXi @ L * mse)
            q = abs(diff) / se * math.sqrt(2)
            p_t = stats.studentized_range.sf(q, k, df_e)
            qcrit = stats.studentized_range.ppf(1 - self.cfg["alpha"], k, df_e)
            half = qcrit / math.sqrt(2) * se
            pairs.append({"a": a, "b": b, "diff_b_minus_a": diff, "se": se,
                          "ci_low": diff - half, "ci_high": diff + half, "p_tukey": p_t})
        return {"F": Fv, "df1": df1, "df2": df_e, "p": pF, "pairs": pd.DataFrame(pairs),
                "n_plates": len(plates), "plates": plates, "mse": mse}

    def _paired(self, um, comps):
        W = um.pivot(index="plate", columns="condition", values="value")
        rows = []
        for a, b in comps:
            if a not in W or b not in W:
                continue
            d = W[[a, b]].dropna()
            n = len(d)
            if n < 2:
                rows.append({"a": a, "b": b, "n_pairs": n}); continue
            diff = d[b] - d[a]
            t, p = stats.ttest_rel(d[b], d[a])
            se = diff.std(ddof=1) / math.sqrt(n)
            tc = stats.t.ppf(0.975, n - 1)
            rows.append({"a": a, "b": b, "n_pairs": n, "mean_diff": diff.mean(),
                         "ci_low": diff.mean() - tc * se, "ci_high": diff.mean() + tc * se,
                         "t": t, "p_raw": p})
        t = pd.DataFrame(rows)
        if "p_raw" in t:
            t["p_holm"] = holm(t["p_raw"].to_numpy())
        return t

    def statistics(self):
        um = self.um
        conds = list(self.wide.columns)
        comps = [tuple(c) for c in self.cfg["comparisons"]] or list(itertools.combinations(conds, 2))
        bad = [c for c in comps if c[0] not in conds or c[1] not in conds]
        if bad:
            self.F.add("critical", "config.bad_comparison", "Requested comparisons name unknown conditions.",
                       {"comparisons": bad, "conditions": conds})
            comps = [c for c in comps if c not in bad]
        model = self._block_model(um, conds)
        self.model = model
        if model:
            self.tables["stats_blocked_tukey"] = model["pairs"]
            self.F.add("info", "stats.model",
                       f"Condition effect, plate as block, on {model['n_plates']} {self.cfg['replicate_unit']} means: "
                       f"F({model['df1']},{model['df2']}) = {model['F']:.2f}, P = {model['p']:.4g}. "
                       "Pairwise: Tukey(-Kramer).")
        paired = self._paired(um, comps)
        self.tables["stats_paired_requested"] = paired
        # pseudoreplication: how wrong would observation-level tests be?
        rows = []
        for a, b in comps:
            x = self.df.loc[self.df.condition == a, "value"]; y = self.df.loc[self.df.condition == b, "value"]
            if len(x) > 2 and len(y) > 2:
                rows.append({"a": a, "b": b, "n_obs_a": len(x), "n_obs_b": len(y),
                             "p_if_observations_treated_as_independent": stats.ttest_ind(x, y, equal_var=False).pvalue})
        pr = pd.DataFrame(rows)
        self.tables["pseudoreplication_contrast"] = pr
        obs_per_unit = self.um["n_obs"].median()
        if obs_per_unit > 1 and len(pr) and "p_raw" in paired:
            m = pr.merge(paired[["a", "b", "p_raw"]], on=["a", "b"], how="left")
            infl = m[(m["p_if_observations_treated_as_independent"] < self.cfg["alpha"]) & (m["p_raw"] >= self.cfg["alpha"])]
            if len(infl):
                self.F.add("warning", "stats.pseudoreplication_risk",
                           f"Comparisons that look significant only if individual observations "
                           f"(median {obs_per_unit:.0f} per {self.cfg['replicate_unit']}) are treated as "
                           "independent. The unit of replication is the plate; report plate-level statistics.",
                           {"comparisons": infl[["a", "b", "p_if_observations_treated_as_independent", "p_raw"]].to_dict(orient="records")})
        # leave-one-plate-out robustness
        if model and len(model["plates"]) >= 4:
            base = model["pairs"].set_index(["a", "b"])["p_tukey"]
            if self.cfg["comparisons"]:
                wanted = {tuple(c) for c in comps} | {(b, a) for a, b in comps}
                base = base[[k in wanted for k in base.index]]
            flips = {}
            for p in model["plates"]:
                m2 = self._block_model(um[um.plate != p], conds)
                if not m2:
                    continue
                p2 = m2["pairs"].set_index(["a", "b"])["p_tukey"]
                for key in base.index:
                    if key in p2.index and (base[key] < self.cfg["alpha"]) != (p2[key] < self.cfg["alpha"]):
                        flips.setdefault(f"{key[0]} vs {key[1]}", []).append(p)
            self.loo_flips = flips
            if flips:
                self.F.add("warning", "stats.fragile",
                           "Conclusions that change (significant <-> not significant) when a single plate is "
                           "dropped. These depend on one plate and should not be reported as robust.",
                           {"comparison: plates whose removal flips it": flips})
        # sensitivity: excluding flagged plates
        flagged = set(self.cfg["exclude_plates"])
        for f in self.F.items:
            if f["severity"] == "critical" and f["check"] in ("qc.window_inverted", "qc.profile_disagrees"):
                flagged |= set(f["affected"])
        flagged &= set(um.plate)
        if flagged and model:
            m3 = self._block_model(um[~um.plate.isin(flagged)], conds)
            if m3:
                self.tables["stats_blocked_tukey_excluding_flagged"] = m3["pairs"]
                a = model["pairs"].set_index(["a", "b"])["p_tukey"] < self.cfg["alpha"]
                b = m3["pairs"].set_index(["a", "b"])["p_tukey"] < self.cfg["alpha"]
                changed = [f"{k[0]} vs {k[1]}" for k in a.index if a[k] != b.get(k, a[k])]
                self.F.add("warning" if changed else "info", "stats.sensitivity_exclusion",
                           f"Sensitivity analysis without plates {sorted(flagged)}: "
                           f"F({m3['df1']},{m3['df2']}) = {m3['F']:.2f}, P = {m3['p']:.4g}. "
                           + (f"Conclusions that change: {changed}." if changed else "No pairwise conclusion changes."),
                           {"excluded": sorted(flagged)})
        # claims
        for cl in self.cfg["claims"]:
            a, b = cl["a"], cl["b"]
            row = None
            if model:
                pr_ = model["pairs"]
                row = pr_[((pr_.a == a) & (pr_.b == b)) | ((pr_.a == b) & (pr_.b == a))]
            if row is None or not len(row):
                self.F.add("warning", "claims.untestable", f"Claim about {a} vs {b} could not be tested.", cl)
                continue
            r = row.iloc[0]
            n_pairs = int(self.wide[[a, b]].dropna().shape[0]) if a in self.wide and b in self.wide else 0
            if n_pairs < self.cfg["min_units"]:
                self.F.add("critical", "claims.check",
                           f"Claim '{cl.get('text', f'{a} vs {b}')}' CANNOT BE TESTED: only {n_pairs} independent "
                           f"{self.cfg['replicate_unit']}s carry both conditions (minimum {self.cfg['min_units']}).",
                           {"claim": cl, "n_units_with_both": n_pairs})
                continue
            diff = r.diff_b_minus_a if r.a == a else -r.diff_b_minus_a
            sig = r.p_tukey < self.cfg["alpha"]
            ok = True
            if "significant" in cl and bool(cl["significant"]) != sig:
                ok = False
            if cl.get("direction") == "b>a" and diff <= 0: ok = False
            if cl.get("direction") == "a>b" and diff >= 0: ok = False
            self.F.add("info" if ok else "critical", "claims.check",
                       f"Claim '{cl.get('text', f'{a} vs {b}')}' is {'SUPPORTED' if ok else 'NOT SUPPORTED'} "
                       f"by the plate-level analysis (diff {b}-{a} = {diff:.3g}, Tukey P = {r.p_tukey:.3g}).",
                       {"claim": cl})

    # ---------------- dose response ---------------- #
    def dose_response(self):
        dr = self.cfg["dose_response"]
        if not dr or "conc" not in self.df.columns:
            return
        gb = dr.get("group_by", "condition")
        per = dr.get("fit_per", "pooled")
        d = self.df.dropna(subset=["conc"])
        d = d[d.conc > 0]
        rows = []
        keys = [gb] + (["plate"] if per == "plate" else [])
        groups = list(d.groupby(keys))
        ncol = min(4, max(1, len(groups)))
        nrow = math.ceil(len(groups) / ncol) if groups else 0
        fig = plt.figure(figsize=(3.2 * ncol, 2.6 * max(nrow, 1)))
        for i, (key, g) in enumerate(groups):
            key = key if isinstance(key, tuple) else (key,)
            x = np.log10(g.conc.to_numpy()); y = g.value.to_numpy()
            res = fit_4pl(x, y)
            res.update({k: v for k, v in zip(keys, key)})
            rows.append(res)
            ax = fig.add_subplot(nrow, ncol, i + 1)
            ax.plot(x, y, "o", ms=3, alpha=.6, color="#1f4e79")
            if res["converged"]:
                xx = np.linspace(x.min() - .3, x.max() + .3, 200)
                ax.plot(xx, _4pl(xx, res["bottom"], res["top"], res["logEC50"], res["hill"]), "-", color="#c0392b")
            ax.set_title(" | ".join(map(str, key)) + ("" if not res["flags"] else "  ⚑"), fontsize=8)
            ax.set_xlabel("log10 conc", fontsize=7); ax.tick_params(labelsize=7)
        if groups:
            fig.tight_layout()
            self.figs.append(("Dose-response fits (⚑ = flagged)", fig_to_file(fig, self.figdir / "dose_response.png")))
        t = pd.DataFrame(rows)
        self.tables["dose_response_fits"] = t
        flagged = t[t["flags"].map(len) > 0] if len(t) else t
        if len(flagged):
            self.F.add("warning", "fit.needs_review",
                       f"{len(flagged)} of {len(t)} curve fits need a person to look at them.",
                       {"fits": flagged.drop(columns=[c for c in ("bottom", "top") if c in flagged]).to_dict(orient="records")})

    # ---------------- figures ---------------- #
    def figures(self):
        W = self.wide
        flagged = set()
        for f in self.F.items:
            if f["severity"] == "critical":
                flagged |= {a for a in f["affected"] if a in W.index}
        fig, ax = plt.subplots(figsize=(max(6, 0.9 * W.shape[1] + 2), max(3, 0.35 * W.shape[0] + 1.5)))
        Z = (W - W.mean()) / W.std(ddof=1).replace(0, np.nan)
        im = ax.imshow(Z.values, cmap="RdBu_r", vmin=-2.5, vmax=2.5, aspect="auto")
        ax.set_xticks(range(W.shape[1]), W.columns, rotation=45, ha="right", fontsize=8)
        ax.set_yticks(range(W.shape[0]), [("⚑ " if p in flagged else "") + str(p) for p in W.index], fontsize=8)
        for i in range(W.shape[0]):
            for j in range(W.shape[1]):
                v = W.values[i, j]
                ax.text(j, i, "—" if not np.isfinite(v) else f"{v:.3g}", ha="center", va="center", fontsize=7)
        fig.colorbar(im, ax=ax, label="z within condition")
        ax.set_title(f"{self.cfg['replicate_unit'].capitalize()} means ({self.cfg['aggregate']}); ⚑ = critical finding")
        self.figs.insert(0, ("Plate x condition means", fig_to_file(fig, self.figdir / "plate_means_heatmap.png")))
        fig, ax = plt.subplots(figsize=(max(6, 0.9 * W.shape[1] + 2), 3.5))
        for p in W.index:
            ax.plot(range(W.shape[1]), W.loc[p].values, "o-", lw=2 if p in flagged else 1,
                    color="#c0392b" if p in flagged else "#7f8c8d", alpha=1 if p in flagged else .6,
                    label=p if p in flagged else None)
        ax.set_xticks(range(W.shape[1]), W.columns, rotation=45, ha="right", fontsize=8)
        ax.set_ylabel(self.cfg["value_label"]); ax.set_title("Condition profile per plate (red = flagged)")
        if flagged: ax.legend(fontsize=7)
        self.figs.insert(1, ("Profiles", fig_to_file(fig, self.figdir / "plate_profiles.png")))

    # ---------------- run ---------------- #
    def run(self):
        steps = [self.check_labels, self.check_design, self.check_duplicated_data, self.unit_means,
                 self.plate_qc, self.profile_consistency, self.drift_and_batch, self.statistics,
                 self.dose_response] + ([self.figures] if self.cfg["figures"] else [])
        for s in steps:
            try:
                s()
            except Exception as e:  # noqa: BLE001  a failing check must not hide the others
                self.F.add("warning", f"internal.{s.__name__}", f"Check {s.__name__} crashed: {e!r}")
        self.out.mkdir(parents=True, exist_ok=True)
        for name, t in self.tables.items():
            t.to_csv(self.out / f"{name}.csv", index=not isinstance(t.index, pd.RangeIndex))
        (self.out / "findings.json").write_text(json.dumps(self.F.sorted(), indent=2), encoding="utf-8")
        write_report(self)
        return self.F.sorted()


def _safe(s):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(s))[:60]


def _4pl(x, bottom, top, logec50, hill):
    return bottom + (top - bottom) / (1 + 10 ** ((logec50 - x) * hill))


def fit_4pl(x, y):
    res = {"n_points": len(x), "n_conc": len(np.unique(x)), "converged": False, "flags": []}
    if res["n_conc"] < 4:
        res["flags"].append("fewer than 4 concentrations")
        return res
    p0 = [np.percentile(y, 5), np.percentile(y, 95), np.median(x), 1.0]
    if np.corrcoef(x, y)[0, 1] < 0:
        p0[3] = -1.0
    try:
        popt, pcov = curve_fit(_4pl, x, y, p0=p0, maxfev=20000)
    except Exception as e:  # noqa: BLE001
        res["flags"].append(f"fit failed: {type(e).__name__}")
        return res
    perr = np.sqrt(np.diag(pcov)) if np.all(np.isfinite(pcov)) else np.full(4, np.inf)
    yhat = _4pl(x, *popt)
    ss_res = np.sum((y - yhat) ** 2); ss_tot = np.sum((y - y.mean()) ** 2)
    r2 = 1 - ss_res / ss_tot if ss_tot else np.nan
    b, t, le, h = popt
    res.update({"converged": True, "bottom": b, "top": t, "hill": h, "logEC50": le,
                "EC50": 10 ** np.clip(le, -300, 300),
                "EC50_ci_low": 10 ** np.clip(le - 1.96 * perr[2], -300, 300),
                "EC50_ci_high": 10 ** np.clip(le + 1.96 * perr[2], -300, 300), "R2": r2})
    if not np.isfinite(perr[2]) or perr[2] > 0.5:
        res["flags"].append("EC50 poorly determined (95% CI wider than ~10-fold)")
    if le < x.min() or le > x.max():
        res["flags"].append("EC50 outside tested range (extrapolated)")
    if abs(h) > 5 or abs(h) < 0.3:
        res["flags"].append(f"implausible Hill slope {h:.2f}")
    if np.isfinite(r2) and r2 < 0.8:
        res["flags"].append(f"poor fit R2={r2:.2f}")
    span = abs(t - b)
    if span and (abs(yhat[np.argmax(x)] - (t if h > 0 else b)) > 0.2 * span or
                 abs(yhat[np.argmin(x)] - (b if h > 0 else t)) > 0.2 * span):
        res["flags"].append("a plateau is not reached within the tested range")
    return res


# --------------------------------------------------------------------------- #
# report
# --------------------------------------------------------------------------- #
def write_report(a: Audit):
    def img(p):
        return "data:image/png;base64," + base64.b64encode(Path(p).read_bytes()).decode()

    def esc(s):
        return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))

    def table(df, maxrows=60):
        df = df.copy()
        for c in df.columns:
            if pd.api.types.is_float_dtype(df[c]):
                df[c] = df[c].map(lambda v: "" if pd.isna(v) else f"{v:.4g}")
        return df.head(maxrows).to_html(classes="t", border=0, escape=True)

    F = a.F.sorted()
    n = {k: sum(f["severity"] == k for f in F) for k in ("critical", "warning", "info")}
    colour = {"critical": "#b03a2e", "warning": "#b9770e", "info": "#2e6da4"}
    rows = "".join(
        f"<div class='f' style='border-left:5px solid {colour[f['severity']]}'><b>{f['severity'].upper()}</b> "
        f"<code>{esc(f['check'])}</code><br>{esc(f['message'])}"
        + (f"<br><small>Affected: {esc(', '.join(map(str, f['affected'])))}</small>" if f["affected"] else "")
        + (f"<details><summary>evidence</summary><pre>{esc(json.dumps(f['evidence'], indent=1)[:4000])}</pre></details>" if f["evidence"] else "")
        + "</div>" for f in F)
    figs = "".join(f"<h3>{esc(t)}</h3><img src='{img(p)}'>" for t, p in a.figs)
    tabs = "".join(f"<details><summary>{esc(k)}</summary>{table(v)}</details>" for k, v in a.tables.items())
    html = f"""<!doctype html><meta charset="utf-8"><title>Assay audit</title>
<style>body{{font:14px/1.45 system-ui,sans-serif;max-width:1100px;margin:2em auto;padding:0 1em;color:#222}}
.f{{background:#fafafa;margin:.6em 0;padding:.6em .8em}} img{{max-width:100%}}
table.t{{border-collapse:collapse;font-size:12px}} .t td,.t th{{padding:2px 8px;border-bottom:1px solid #ddd;text-align:right}}
pre{{white-space:pre-wrap;font-size:11px}} .k{{display:inline-block;margin-right:1.5em;font-size:18px}}</style>
<h1>Assay audit</h1>
<p>{esc(a.cfg.get('title', ''))}<br>Value: <b>{esc(a.cfg['value_label'])}</b> · unit of replication: <b>{esc(a.cfg['replicate_unit'])}</b>
 · {a.df.plate.nunique()} plates · {a.df.condition.nunique()} conditions · {len(a.df)} observations · generated {datetime.now():%Y-%m-%d %H:%M} · assay_audit {VERSION}</p>
<p><span class=k style="color:{colour['critical']}">{n['critical']} critical</span><span class=k style="color:{colour['warning']}">{n['warning']} warnings</span><span class=k style="color:{colour['info']}">{n['info']} info</span></p>
<h2>Findings</h2>{rows}<h2>Figures</h2>{figs}<h2>Tables</h2>{tabs}
<p><small>Deterministic checks; every flag is a prompt to look at the raw data, not a verdict.</small></p>"""
    (a.out / "report.html").write_text(html, encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p1 = sub.add_parser("profile"); p1.add_argument("files", nargs="+")
    p2 = sub.add_parser("run")
    p2.add_argument("--data", required=True); p2.add_argument("--config", required=True)
    p2.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    if args.cmd == "profile":
        print(json.dumps(profile(args.files), indent=1, default=str))
        return
    cfg = json.loads(Path(args.config).read_text(encoding="utf-8"))
    df = pd.read_csv(args.data)
    a = Audit(df, cfg, args.out)
    F = a.run()
    prov = {"tool": "assay_audit", "version": VERSION, "run_at_utc": datetime.now(timezone.utc).isoformat(),
            "python": platform.python_version(), "pandas": pd.__version__, "numpy": np.__version__,
            "data": {"path": args.data, "sha256": sha256(args.data), "rows": len(df)},
            "config": cfg,
            "sources": [{"path": s, "sha256": sha256(s) if Path(s).exists() else None}
                        for s in cfg.get("sources", [])]}
    Path(args.out, "provenance.json").write_text(json.dumps(prov, indent=2, default=str), encoding="utf-8")
    for f in F:
        if f["severity"] != "info" or f["check"].startswith(("stats.", "claims.")):
            print(f"[{f['severity'].upper():8}] {f['check']}: {f['message']}"
                  + (f"  -> {', '.join(map(str, f['affected']))}" if f["affected"] else ""))
    print(f"\nReport: {Path(args.out, 'report.html').resolve()}")


if __name__ == "__main__":
    main()
