# assay-audit-agent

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

| Layer | File | Role |
|---|---|---|
| **Agent** (Claude Code skill) | [`skill/assay-audit/SKILL.md`](skill/assay-audit/SKILL.md) | Reads unfamiliar raw files. Works out the experiment and its **independent unit**. Writes an adapter that turns the files into one tidy table, and records every assumption. Runs the checks, then **goes back into the raw data** to confirm or explain each flag. Writes a verdict: what can be trusted, what cannot, and what to do next. |
| **Checks** (deterministic Python) | [`skill/assay-audit/scripts/assay_audit.py`](skill/assay-audit/scripts/assay_audit.py) | The same input always gives the same findings. Writes `report.html`, `findings.json`, CSV tables and `provenance.json` (input file hashes, config, library versions). Depends only on pandas, NumPy, SciPy and matplotlib. |

The agent never "fixes" data. Exclusions are run as sensitivity analyses next to the full analysis, never in place of it.

## What it checks
- **Provenance:**
  - identical measurement values shared between "independent" plates (copies or re-analyses)
  - plates that agree within pure sampling error on every condition (random splits of one plate, or wells labelled as plates)
  - identical plate means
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
