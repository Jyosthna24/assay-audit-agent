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
- Audits values that have already been extracted. It does not fit raw traces (SPR, BLI, HPLC, nanoDSF) or look at images, but it names the wells to inspect.
- Provenance comes from file hashes and a `source_file` column, not a sample/plate/lot database.
- Uses a fixed-effects block model rather than REML mixed models. They are identical for complete designs and close otherwise.
- QC thresholds (Z′, outlier and drift cut-offs) are defaults and should be set per assay.

## Licence
MIT
