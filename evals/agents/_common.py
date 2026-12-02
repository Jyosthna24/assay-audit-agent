"""Shared helpers for the scripted baseline agents."""
import json
import re
from pathlib import Path

import pandas as pd


def read_request(workdir):
    """Pull the control and test labels out of request.md (backticked, in order)."""
    text = (Path(workdir) / "request.md").read_text(encoding="utf-8")
    line = next(l for l in text.splitlines() if l.lstrip("- ").startswith("Conditions:"))
    neg, pos, test = re.findall(r"`([^`]+)`", line)[:3]
    return neg, pos, test


def read_raw(workdir):
    frames = []
    for f in sorted((Path(workdir) / "raw").glob("*.csv")):
        d = pd.read_csv(f, encoding="utf-8")
        d["plate"], d["source_file"] = f.stem, f.name
        frames.append(d)
    return pd.concat(frames, ignore_index=True)


def write_verdict(workdir, verdict):
    out = Path(workdir) / "audit"
    out.mkdir(exist_ok=True)
    (out / "verdict.json").write_text(json.dumps(verdict, indent=2, ensure_ascii=False), encoding="utf-8")
