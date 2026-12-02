# assay-audit-agent

[![tests](https://github.com/Jyosthna24/assay-audit-agent/actions/workflows/tests.yml/badge.svg)](https://github.com/Jyosthna24/assay-audit-agent/actions/workflows/tests.yml)

An AI agent that audits **any** plate-based experimental dataset (cell imaging, plate reader, qPCR, ELISA, dose-response; single-cell or well-level) **before** its results are trusted, plotted or written up.

The question it answers: *does the result follow from the data, and how many independent replicates are there really?*

## Why
Most analysis errors in lab data are not in the statistics. They come earlier:
- a "replicate" that is really a random split or a re-analysis of the same plate
- a plate whose controls were swapped
- a label typed two different ways
- a significant result that depends on a single plate
- thousands of cells counted as n

These problems produce confident, wrong conclusions. This agent is built to catch them, show the evidence, and hand the judgement calls to a person.

## Design: an LLM for judgement, code for reproducibility

**All deterministic gates in one place:** [`tests/deterministic_gates/`](tests/deterministic_gates/README.md)

| Layer | File | Role |
|---|---|---|
| **Agent** (Claude Code skill) | [`skill/assay-audit/SKILL.md`](skill/assay-audit/SKILL.md) | Reads unfamiliar raw files. Works out the experiment and its **independent unit**. Writes an adapter that turns the files into one tidy table, and records every assumption. Runs the checks, then **goes back into the raw data** to confirm or explain each flag. Writes a verdict: what can be trusted, what cannot, and what to do next. |
| **Checks** (deterministic Python) | [`skill/assay-audit/scripts/assay_audit.py`](skill/assay-audit/scripts/assay_audit.py) | The same input always gives the same findings. Writes `report.html`, `findings.json`, CSV tables and `provenance.json` (input file hashes, config, library versions). Depends only on pandas, NumPy, SciPy and matplotlib. |

The agent never "fixes" data. Exclusions are run as sensitivity analyses next to the full analysis, never in place of it.

## What it checks
- **Provenance:**
  - identical measurement values shared between "independent" plates (copies or re-analyses)
  - "plates" holding interleaved pieces of one acquisition's object numbering (needs `well` + `object_id`; exact evidence)
  - identical plate means
  - plates whose means look like one plate split in parts (a likelihood ratio against independent plates). This is a **warning only**: means alone cannot prove it (see the benchmark below).
- **Validation before analysis:**
  - missing or non-numeric values
  - label variants (`DMSO` vs `dmso `, µ micro sign vs μ Greek mu)
  - one well carrying two conditions
  - wells outside the plate format
  - incomplete designs
  - plates missing a control
- **Plate QC:**
  - control window direction (failed plate or swapped controls) and size
  - Z′, robust Z′ and SSMD
  - whether each plate ranks the conditions the same way as the others
- **Drift and batch:**
  - control charts across plates (Westgard-style rules)
  - edge effects
  - drift with read order
  - reagent or cell lot shifts
  - outliers within and between plates
- **Statistics:**
  - aggregation to the unit of replication
  - plate-as-block model (identical to repeated-measures ANOVA for complete designs) with Tukey-Kramer comparisons and CIs
  - paired tests with Holm correction
  - how far pseudoreplication would inflate the P values
  - **leave-one-plate-out robustness**
  - sensitivity analysis without flagged plates
  - **whether stated claims are supported**
- **Dose-response:** 4PL fits with EC50 confidence intervals. Doubtful fits are sent to a person: extrapolated EC50, no plateau, implausible Hill slope, poor R².

## Benchmark: planted faults
[`examples/synthetic_dose_response/make_data.py`](examples/synthetic_dose_response/make_data.py) simulates an 8-plate, 96-well dose-response screen with 10 known problems. [`tests/test_planted_faults.py`](tests/test_planted_faults.py) scores the audit against that ground truth. It also checks that no clean plate is wrongly accused of being a copy.

```
python tests/test_planted_faults.py
```

Current score: **9 / 10 caught, no false provenance flags.**
The miss is within-plate drift with read order. In this layout, replicates sit next to each other in the read order, so the drift cannot be separated from position. The plate is flagged only indirectly, as out of control on the control chart. It is reported as a known limitation rather than tuned away.

## Dose-response triage (EC50 / IC50)
[`drc_triage.py`](skill/assay-audit/scripts/drc_triage.py) fits concentration-response curves and decides, for every curve, whether a person needs to look at it.

**Normalisation:**
- Every plate is scaled to its own controls: 0 % = vehicle, 100 % = full-effect control.
- Activation (EC50) and inhibition (IC50) are therefore handled the same way.
- Plates whose controls do not separate (low Z′) are flagged, because their % values are unreliable.

**Fitting:**
- The model is chosen by AICc among a 4PL, a 3PL with the bottom fixed at 0 %, and a 2PL fixed at 0–100 %.
- A flat model is the null: an F-test plus an efficacy threshold separates active from inactive.

**Confidence:**
- The **profile-likelihood 95 % CI** on log EC50 is asymmetric and can be open-ended.
- An open-ended CI becomes a `>` or `<` qualifier instead of a made-up number.
- Asymptotic SEs are given for bottom, top and Hill slope.

**QC triage:** each curve is ACCEPT, PARTIAL, INACTIVE or REVIEW, with every reason listed. The rules flag:
- EC50 outside the tested range
- CI too wide or open
- implausible Hill slope
- fewer than 2 concentrations on one side of the EC50
- bell-shaped curves (toxicity, solubility, aggregation)
- single outlier wells (refit without them, and report how far the potency moves)
- **an outlier recurring at the same concentration across runs** (a dilution or dispensing error, not noise)
- **runs that disagree**

**Run acceptance:**
- A control chart of the reference compound's pEC50 across runs. A run whose reference is out of range fails as a whole.
- The **Minimum Significant Ratio** (MSR = 10^(2√2·SD), Assay Guidance Manual) is reported.

### Benchmark with held-out data
[`examples/drc_panel/make_data.py`](examples/drc_panel/make_data.py) simulates an inhibition screen with known truth: 6 runs and 11 compounds. They are clean, inactive, partial, extrapolated, bell-shaped, recurring-outlier, steep, run-disagreement, and a reference compound whose run 5 is shifted 10-fold.

The rules were developed on seed 11 only. [`tests/test_drc_benchmark.py`](tests/test_drc_benchmark.py) scores them on **seeds 101–110, which were never looked at during development**:

| Measure | Result |
|---|---|
| Verdict accuracy (110 compound panels) | **97.3 %** |
| Clean / inactive / partial compounds called correctly | 60 / 60 |
| Problem curves wrongly ACCEPTED | 3 / 50 (one bell-shaped, one outlier, one steep; 1 in 10 panels each) |
| Failed reference run detected | 10 / 10 panels |
| Reported IC50 vs truth | median fold-error 1.03, max 1.30 |
| **95 % CI coverage** (300 single-run fits) | **89–91 %** |

The CIs are somewhat too narrow. This is not a fitting bug: a global profile search gives the same result. It is the known small-sample behaviour of likelihood intervals for a 4-parameter curve on ~20 points. The fix is to calibrate the interval by parametric bootstrap. Until then, treat the CIs as roughly 90 % intervals.

```
python skill/assay-audit/scripts/drc_triage.py --data tidy.csv --config drc_config.json --out out
python tests/test_drc_benchmark.py
```
An example report is in [`examples/drc_panel/out/drc_report.html`](examples/drc_panel/out/drc_report.html), with the curve panel at [`examples/drc_panel/out/figures/drc_panel.png`](examples/drc_panel/out/figures/drc_panel.png).

## Benchmarking the agent itself
The benchmarks above test the deterministic code. [`evals/`](evals) tests the **whole agent**: it gives the agent raw files and a claim to check, then grades the agent's answer with deterministic code.

**Tasks.** [`make_tasks.py`](evals/make_tasks.py) generates single-cell plate data with a known truth.
- Each task folder contains raw CSVs and a `request.md`. The request is a normal-sounding claim, for example: "Drug adds to ETI, significant, n = 7 plates".
- The trap is in the data, not in the question. There are three trap families:

| Family | What is planted |
|---|---|
| `split_plates` | 7 files, really 3 plates: random thirds of one plate, a re-export of another, halves of a third |
| `swapped_controls` | one plate with its DMSO and ETI labels swapped |
| `label_variant` | `µM` (micro sign) vs `μM` (Greek mu) splits one condition in two |

- **Every trap has a counterfactual twin.** The twin uses the same generator and the same request, but has no trap. An agent only scores on a family if it flags the trap when it is there *and* stays quiet when it is not, so it has to be right for the right reason.
- **The truth for `significant` is the correct plate-level analysis on the true independent plates.** Seeds where that P value would be borderline (0.005–0.25) are skipped, so every graded answer is unambiguous.

**Grading.** [`grade.py`](evals/grade.py) uses no LLM judge.
- The agent must commit to a structured `audit/verdict.json`, with `true_n`, `replicate_unit`, `n_conditions`, `significant`, `claim_supported`, flags from a fixed vocabulary, and `suspect_plates`.
- A task passes only if every field is right. Each trap's flag is required, and the flags of the other traps are forbidden.
- The free-text summary is not graded, so a persuasive but wrong write-up cannot score.

**Running.** [`run_eval.py`](evals/run_eval.py) runs each task k times. Each attempt gets a fresh temporary folder outside the repo, so the agent cannot find the truth files. The run reports:
- pass rate
- pass^k, the share of tasks passed on all k attempts
- the share of trap-and-twin pairs passed together
- per-field accuracy
- every failed attempt, with the fields it got wrong

For the Claude agent, the full transcript is saved to `trace.jsonl`.

```
python evals/make_tasks.py                          # 6 families x 3 seeds = 18 tasks
python evals/run_eval.py --agent naive              # lower baseline
python evals/run_eval.py --agent reference          # audit script + scripted judgement
python evals/run_eval.py --agent claude --k 3       # Claude Code + the skill (needs the CLI)
python tests/test_eval_harness.py
```

**Deterministic guards on every agent answer.** The grader needs a truth file, so it only works on benchmark tasks. [`guards.py`](evals/guards.py) needs no truth, so it can also run on real data. It checks whether an answer is *allowed*, not whether it is right:

| Guard | Fails when |
|---|---|
| **Raw data unchanged** | any raw file or `request.md` differs (SHA-256) from the original after the agent ran, or a file was added or deleted. The agent may never "fix" data. |
| **Verdict consistency** | `true_n` is outside 1 to the number of plate files; plates were merged without the duplicated-plates flag (or flagged without merging); the claim is "supported" but not significant; the replicate unit is a cell, well or field; a suspect plate does not exist; inverted controls are flagged without naming a plate; more conditions are reported than labels exist. |
| **Numbers grounded** | a number in the agent's write-up (`AUDIT_SUMMARY.md` or the verdict notes) does not match, at the precision written, any number in a file the code computed. Catches made-up P values, Z′ or effect sizes. |

`run_eval.py` runs the guards on every attempt and reports them next to the grade. [`tests/deterministic_gates/test_output_guards.py`](tests/deterministic_gates/test_output_guards.py) plants each violation and checks the guard fires, and checks that the honest reference agent passes every guard on every task (no false alarms).

```
python evals/guards.py <attempt_folder> --original <task_folder>
python tests/deterministic_gates/test_output_guards.py
```

**What the benchmark found in my own tool, and the fix.**

1. **The bug.** The first run gave the reference agent only 28% (0 / 9 trap-and-twin pairs). It caught every trap, but **wrongly merged genuine plates on 13 / 18 tasks**.
    - The `provenance.indistinguishable_plates` check treated "means agree within sampling error (P > 0.05)" as proof that two plates were one plate split in parts.
    - With 10–21 plate pairs per dataset, some genuine plates match by coincidence.
    - The planted-fault benchmark and the real datasets never showed this, because neither had clean counterfactual twins.
2. **Diagnosis** (development seeds 1–5 only).
    - I replaced the P value with a likelihood ratio: "same plate" against "independent plates", with plate and plate × condition variance estimated from the dataset itself.
    - With 3 conditions per plate, no threshold works. A threshold that finds most splits also flags most clean datasets.
    - Some genuine pairs scored a ratio of 801, above every true split (at most 158).
    - **Means alone cannot prove that two plates are one.**
3. **The fix.**
    - **The means-based check is now a warning.** It ranks pairs by likelihood ratio and says it cannot prove a split.
    - **A new critical check uses exact evidence.** Instrument exports number the objects (cells) in each well. Independent plates each start their own numbering. Random subsets of one acquisition hold disjoint, gappy pieces of the same numbering that fill each other's gaps.
    - **Tasks v2.** The generated tasks now carry the `well` and `object_id` columns a real export has. Measurement values and truth are unchanged. In v1, the split trap could not be solved reliably from the data given, which is a task-design error.
    - **The reference agent merges plates only on critical (exact) evidence.**
4. **Held-out result** (seeds 101–103, never looked at during development):

| Agent | Pass rate | Trap and twin both passed |
|---|---|---|
| naive: one file = one plate, t-test on cells | 44% | 0 / 9 |
| reference, before the fix (same v2 tasks) | 39% | 1 / 9 |
| **reference, after the fix** | **100%** | **9 / 9** |

5. **No regressions elsewhere.**
    - The planted-fault benchmark is unchanged: 9 / 10 caught, no clean plate accused.

**What 100% does and does not mean.**
- It shows the deterministic checks can solve these tasks when the evidence is in the data.
- It does not show that an LLM agent will find and use that evidence. That is what `--agent claude` measures.
- The tasks are still simple: three trap types, clean ID numbering, 3 conditions. The next step is harder families, such as IDs re-numbered on export, so only means remain, or several traps in one dataset.

## Use

**As an agent (Claude Code):** copy `skill/assay-audit` into `~/.claude/skills/`. Then, in any project, ask Claude to *"audit this data"* and point it at the raw files.

**Checks only:**
```bash
pip install -r requirements.txt
python skill/assay-audit/scripts/assay_audit.py profile raw1.xlsx raw2.csv      # describe unknown files
python skill/assay-audit/scripts/assay_audit.py run --data tidy.csv --config audit_config.json --out out
```

The tidy table has one row per observation:
- required columns: `plate, condition, value`
- optional columns: `well, unit_id, conc, run_order, date, lot, group, source_file`

The config sets controls, comparisons, claims to test, plate format and dose-response grouping. See [`examples/synthetic_dose_response/audit_config.json`](examples/synthetic_dose_response/audit_config.json) and the skill for the full schema.

An example report from the synthetic screen is in [`examples/synthetic_dose_response/out/report.html`](examples/synthetic_dose_response/out/report.html). Download it and open it in a browser.

## Limitations
- Fits concentration-response curves, but not raw kinetic traces (SPR, BLI, HPLC, nanoDSF). It does not look at images, but it names the wells to inspect.
- Provenance comes from file hashes and a `source_file` column, not a sample/plate/lot database.
- Uses a fixed-effects block model rather than REML mixed models. They are identical for complete designs and close otherwise.
- QC thresholds (Z′, outlier and drift cut-offs) are defaults and should be set per assay.

## Licence
MIT
