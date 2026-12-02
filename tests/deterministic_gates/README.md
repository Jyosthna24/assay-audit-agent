# Deterministic gates

The agent (an LLM) makes judgement calls. Nothing it produces is trusted until it has passed plain-code gates. Every gate below is deterministic: the same input always gives the same result, with no LLM involved in checking. All of them run in CI on every push.

Run this folder's tests:
```
python tests/deterministic_gates/test_output_guards.py
```

## 1. Gates on every agent answer (no answer key needed, so they also run on real data)
Code: [`evals/guards.py`](../../evals/guards.py) · Tests: [`test_output_guards.py`](test_output_guards.py)

| Gate | Blocks |
|---|---|
| Raw data unchanged | Any raw file or the request edited, deleted or added (SHA-256 before vs after the run) |
| Verdict consistency | `true_n` outside 1 to the number of plate files; plates merged without the duplicated-plates flag, or flagged without being merged; "claim supported" without significance; cells, wells or fields used as replicates; suspect plates that do not exist; inverted controls with no plate named; more conditions than labels in the data |
| Numbers grounded | Any number in the agent's write-up that does not match, at the precision written, a value the code computed (made-up P values, Z′, effect sizes) |

Each test plants a violation and checks that the gate fires. It also checks that the honest reference agent passes every gate on every task, so the gates raise no false alarms.

## 2. Gate on the answer's format and correctness (benchmark tasks)
Code: [`evals/grade.py`](../../evals/grade.py) · Tests: [`../test_eval_harness.py`](../test_eval_harness.py)

| Gate | Blocks |
|---|---|
| Fixed schema | A missing or malformed `verdict.json`, wrong types, or flags outside the fixed vocabulary |
| All-fields grading, no LLM judge | Any wrong field fails the task; the free-text summary is never scored |
| Trap plus counterfactual twin | Passing by always or never flagging: the trap must be flagged **and** its clean twin left alone |
| Held-out seeds and pass^k | Results tuned to development data, or a lucky single run |

## 3. Gates inside the analysis itself
Code: [`assay_audit.py`](../../skill/assay-audit/scripts/assay_audit.py), [`drc_triage.py`](../../skill/assay-audit/scripts/drc_triage.py) · Tests: [`../test_planted_faults.py`](../test_planted_faults.py), [`../test_drc_benchmark.py`](../test_drc_benchmark.py)

| Gate | Blocks |
|---|---|
| Provenance | Copied, re-exported or split plates counted as independent replicates |
| Plate QC | Plates with an inverted or too-small control window (Z′, robust Z′, SSMD) |
| Drift and batch | Out-of-control plates (Westgard rules), edge, read-order and lot effects |
| Statistics at the true unit | Cells counted as n; results that depend on one plate (leave-one-plate-out) |
| Dose-response triage | EC50 outside the tested range, open CIs, implausible Hill slopes, bell-shaped curves, a failed reference run |
| Exclusions | Data never removed in place: exclusions run only as a sensitivity analysis next to the full result |
