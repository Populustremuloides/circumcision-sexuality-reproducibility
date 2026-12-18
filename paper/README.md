# Reproducing the NHANES manuscript

One command rebuilds the analytic samples from public CDC files, fits the models, calculates uncertainty and generates the tables and figures. Run from this directory. No survey records are bundled.

## Setup and run

Use R 4.5 or newer, the R packages survey and foreign, and Python 3.10 or 3.11. The analysis was tested with R 4.5.3, survey 4.5 and foreign 0.8-92. Create a Python environment and install the pinned versions in [requirements.txt](requirements.txt). On macOS or Linux run

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
Rscript -e 'install.packages(c("survey","foreign"), repos="https://cloud.r-project.org")'
export NHANES_PYTHON="$(command -v python)"
Rscript --vanilla run.R
```

On Windows activate the environment with .venv\Scripts\Activate.ps1, use python for pip and set NHANES_PYTHON to the full path of the environment's python.exe. Run Rscript from the same shell.

The first run downloads 18 demographic and sexual behavior transport files. For offline use, place the files with the exact names in [sources.csv](sources.csv) under data/ or set NHANES_CACHE to an existing folder. Then run `Rscript --vanilla run.R --offline`. Every run checks the SHA-256 digests before reading the files. A mismatch stops the analysis. Reconcile any new CDC release before changing a digest.

## Where each result comes from

Read the [variable dictionary](variables.csv) together with the official cycle-specific codebooks linked in the source manifest. All outputs below are relative to results/. A successful run ends with validation.txt.

| Manuscript location | Outputs | Implementation |
| --- | --- | --- |
| S1–S2, eligibility, linkage, screening and identity | flow.csv, identity_codes.csv | [Source verification](R/sources.R), [harmonization](R/harmonize.R) |
| Table 1 and adjustment sequence | demographics.csv, sequence.csv, unadjusted.csv | [Descriptive analysis](R/descriptive.R) |
| Table 2 and S3–S4 | prevalence.csv, estimates.csv, sensitivity.csv | [Models, shared respondents and multiplicity](R/models.R) |
| Table 3 and S6 | probabilities.csv, joint_covariance.csv | [Standardization](R/scenarios.R), [linearization and uncertainty](R/uncertainty.R) |
| U.S.-born and income checks | sensitivity_checks.csv | [Restricted fits](R/uncertainty.R) |
| S3 independent checks | python_checks.csv | [Survey covariance](python/design.py), [Python fits and delete-one checks](python/secondary.py) |
| S5 practices and partner histories | practices.csv, partner_tests.csv, partner_fits.csv, routing_audit.csv | [Practice responses and paired jackknife contrasts](python/secondary.py) |
| Figure 1 and S6 | historical_illustration.csv, timing_checks.csv, timing_intervals.csv, figures/Timing.pdf | [Curve integration](R/curves.R), [intervals and procedure counts](R/uncertainty.R), [plots](python/figures.py) |
| Figure 2 and S6 | confounding.csv, probabilities.csv, figures/Confounding.pdf | [Binary characteristic](R/scenarios.R), [plots](python/figures.py) |

The [driver](run.R) runs the complete sequence. The [regression checks](R/checks.R) compare aggregate answers only after estimation. Python uses a temporary extract from R to check fitted models, so the two programs share the harmonization. The file is removed at the end of the R session. A separate audit compared the raw-file coding across independent readers.

## Interpreting the outputs

Prevalence in prevalence.csv is in percent. Standardized probabilities and differences in probabilities.csv are proportions. Multiply by 100 for percentages and percentage points. Each standardization targets the circumcised complete cases for that outcome. The identity-specific samples overlap. The paired identity comparison accounts for the shared heterosexual respondents.

Holm corrections in estimates.csv apply to four outcomes, three subgroup tests and all eight Table 2 comparisons as labeled. The first correction was retrospective. Practice comparisons constitute a separate family of eight. The five additional comparisons use separate corrections in each period. If a partner-history model or a required replicate fails, its slot is retained using 1 only in the correction and its inferential result is missing. The screening rule for female partners keeps valid counts when a preceding answer is missing.

The historical calculation uses 15,000 and 13,000 procedures in two broad age bands in [Owings and Kozak, Table 11](https://www.cdc.gov/nchs/data/series/sr_13/sr13_139.pdf). Divide 853,000 by the mean of the nine population contributions in historical_illustration.csv. Timing illustrates allocations before age 18 and in adulthood. NHANES did not measure age at surgery. The tables retain unconstrained probability limits exceeding 100% with a flag. Conditional scenario intervals vary the survey estimates while holding assumptions fixed.

The 2005–2016 analysis appears as a sensitivity check. These data describe reported experiences and identity at interview. They do not identify causal effects.
