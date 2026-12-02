"""Run an agent through the benchmark tasks k times each and grade every attempt.

Each attempt gets a fresh copy of the task folder (raw/ + request.md, never the
truth), the agent is run with that folder as its working directory, and
`audit/verdict.json` is graded by evals/grade.py.

Built-in agents
  reference   the deterministic audit script + scripted judgement (an upper baseline)
  naive       pools all cells, one t-test, believes the file labels (a lower baseline)
  claude      Claude Code in headless mode with the assay-audit skill
Any other agent: --cmd "your command {workdir}"

Usage
  python evals/make_tasks.py
  python evals/run_eval.py --agent reference --k 1
  python evals/run_eval.py --agent claude --k 3 --tasks "split_plates*"
"""
import argparse
import fnmatch
import json
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from grade import FIELDS, grade, load_verdict, wrong_fields  # noqa: E402
import guards  # noqa: E402

AGENTS = {
    "reference": [sys.executable, str(HERE / "agents" / "reference_agent.py"), "{workdir}"],
    "naive": [sys.executable, str(HERE / "agents" / "naive_agent.py"), "{workdir}"],
    "claude": [sys.executable, str(HERE / "agents" / "claude_agent.py"), "{workdir}"],
}


def run_attempt(cmd, task_dir, keep_dir, timeout):
    """Run one attempt in a fresh temp folder outside the repo (so the agent cannot
    find the truth files), then keep only what is needed to grade and debug it."""
    workdir = Path(tempfile.mkdtemp(prefix="assay_eval_")) / task_dir.name
    shutil.copytree(task_dir, workdir)
    rc, secs = _execute(cmd, workdir, timeout)
    guard = guards.check(workdir, before=guards.snapshot(task_dir))
    shutil.rmtree(keep_dir, ignore_errors=True)
    keep_dir.mkdir(parents=True, exist_ok=True)
    (keep_dir / "guards.json").write_text(json.dumps(guard, indent=2, ensure_ascii=False), encoding="utf-8")
    for name in ("audit/verdict.json", "audit/AUDIT_SUMMARY.md", "audit/assumptions.md",
                 "agent_stdout.log", "agent_stderr.log", "trace.jsonl"):
        src = workdir / name
        if src.exists():
            shutil.copy2(src, keep_dir / Path(name).name)
    shutil.rmtree(workdir.parent, ignore_errors=True)
    return rc, secs, guard


def _execute(cmd, workdir, timeout):
    argv = [a.replace("{workdir}", str(workdir)) for a in cmd]
    t0 = time.time()
    try:
        r = subprocess.run(argv, cwd=workdir, capture_output=True, text=True, encoding="utf-8",
                           errors="replace", timeout=timeout)
        rc, out, err = r.returncode, r.stdout, r.stderr
    except subprocess.TimeoutExpired as e:
        rc, out, err = "timeout", e.stdout or "", e.stderr or ""
    secs = time.time() - t0
    (workdir / "agent_stdout.log").write_text(str(out), encoding="utf-8")
    (workdir / "agent_stderr.log").write_text(str(err), encoding="utf-8")
    return rc, secs


def summarise(res, k):
    """Task-level pass rate and pass^k, family-level, twin-level and per-field accuracy."""
    lines = []
    by_task = res.groupby("task").agg(family=("family", "first"), seed=("seed", "first"),
                                      pass_rate=("pass", "mean"), pass_all_k=("pass", "all"))
    overall = res["pass"].mean()
    lines.append(f"Attempts: {len(res)} ({res.task.nunique()} tasks x k={k})")
    lines.append(f"Pass rate (pass@1, mean over attempts): {overall:.1%}")
    lines.append(f"pass^{k} (task passed on all {k} attempts): {by_task.pass_all_k.mean():.1%}")
    if "guards_pass" in res:
        lines.append(f"Guards passed (raw data unchanged, verdict consistent, numbers grounded): "
                     f"{res['guards_pass'].mean():.1%} of attempts")
    lines.append("")
    fam = by_task.groupby("family").agg(tasks=("pass_rate", "size"), pass_rate=("pass_rate", "mean"),
                                        pass_all_k=("pass_all_k", "mean"))
    lines.append("By family:")
    lines.append(fam.to_string(float_format=lambda x: f"{x:.0%}"))
    lines.append("")
    # right for the right reason: trap and its counterfactual twin both passed (same seed)
    bt = by_task.reset_index()
    bt["base"] = bt["family"].str.removesuffix("_cf")
    twins = []
    for (base, seed), g in bt.groupby(["base", "seed"]):
        if len(g) == 2:
            twins.append({"family": base, "seed": seed,
                          "both_passed": bool((g.pass_rate == 1).all())})
    if twins:
        tw = pd.DataFrame(twins).groupby("family")["both_passed"].mean()
        lines.append("Trap AND its counterfactual both passed on every attempt (right for the right reason):")
        lines.append(tw.to_string(float_format=lambda x: f"{x:.0%}"))
        lines.append("")
    acc = {f: res[f].dropna().astype(bool).mean() for f in FIELDS if res[f].notna().any()}
    lines.append("Per-field accuracy:")
    lines.append(pd.Series(acc).to_string(float_format=lambda x: f"{x:.0%}"))
    fails = res[~res["pass"]]
    if len(fails):
        lines.append("")
        lines.append("Failed attempts (task, run: wrong fields / error):")
        for _, r in fails.iterrows():
            lines.append(f"  {r.task} run{r.run}: {r.wrong or ''} {r.error or ''}".rstrip())
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--agent", default="reference", help=f"one of {sorted(AGENTS)}")
    ap.add_argument("--cmd", help="custom agent command; '{workdir}' is replaced by the attempt folder")
    ap.add_argument("--k", type=int, default=1, help="attempts per task")
    ap.add_argument("--tasks", default="*", help="glob on task ids")
    ap.add_argument("--timeout", type=int, default=1800, help="seconds per attempt")
    ap.add_argument("--root", default=str(HERE))
    ap.add_argument("--out")
    args = ap.parse_args(argv)
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    root = Path(args.root)
    cmd = shlex.split(args.cmd) if args.cmd else AGENTS[args.agent]
    name = "custom" if args.cmd else args.agent
    out = Path(args.out) if args.out else root / "results" / name
    tasks = sorted(d.name for d in (root / "tasks").iterdir()
                   if d.is_dir() and fnmatch.fnmatch(d.name, args.tasks))
    if not tasks:
        sys.exit("No tasks found. Run: python evals/make_tasks.py")
    rows = []
    for tid in tasks:
        truth = json.loads((root / "truth" / f"{tid}.json").read_text(encoding="utf-8"))
        for i in range(1, args.k + 1):
            keep = out / "runs" / tid / f"run{i}"
            rc, secs, guard = run_attempt(cmd, root / "tasks" / tid, keep, args.timeout)
            v, err = load_verdict(keep / "verdict.json")
            g = grade(v, truth, err)
            violations = "; ".join(p for k, ps in guard.items() if k != "pass" for p in ps)
            rows.append({"task": tid, "family": truth["family"], "seed": tid.split("__s")[-1], "run": i,
                         "exit": rc, "seconds": round(secs, 1), **{f: g[f] for f in FIELDS},
                         "pass": g["pass"], "wrong": ",".join(wrong_fields(g)), "error": g["error"],
                         "guards_pass": guard["pass"], "guard_violations": violations})
            mark = "PASS" if g["pass"] else "FAIL"
            gmark = "" if guard["pass"] else f"  GUARD: {violations}"
            print(f"{mark}  {tid:28s} run{i}  {secs:6.1f}s  {rows[-1]['wrong'] or ''} {err or ''}{gmark}".rstrip())
    res = pd.DataFrame(rows)
    out.mkdir(parents=True, exist_ok=True)
    res.to_csv(out / "results.csv", index=False)
    text = summarise(res, args.k)
    (out / "summary.txt").write_text(f"Agent: {name}\n{text}\n", encoding="utf-8")
    print(f"\nAgent: {name}\n{text}\n\nResults: {out / 'results.csv'}")
    return res


if __name__ == "__main__":
    main()
