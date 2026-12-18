# Circumcision status, sexual behavior and sexual identity in NHANES

The [current manuscript workflow](paper/README.md) starts from 18 public CDC files. It uses 1999–2016 for lifetime behavior and 2001–2016 for comparisons involving identity. The sample consists of men aged 20–59 years. The analyses are exploratory.

After [installing the dependencies](paper/README.md#setup-and-run), run

```sh
cd paper
Rscript --vanilla run.R
```

See the [result-to-code index](paper/README.md#where-each-result-comes-from), [questionnaire and source manifest](paper/sources.csv), [variable definitions](paper/variables.csv) and [validation checks](paper/R/checks.R). Results, figures and the run record are created locally. The paper directory is self-contained and also runs from an extracted archive.

## Interpretation

Lifetime experience and reported sexual identity are different outcomes. The combined gay or bisexual comparison is included alongside both component comparisons. The two behavioral associations persisted under Holm correction across eight comparisons. The gay versus heterosexual comparison was sensitive to which tests were included. The [model code](paper/R/models.R) reports nominal and adjusted values together. [Timing and confounding scenarios](paper/R/uncertainty.R) quantify assumptions that would reproduce the adjusted differences.

## Earlier analyses

The [earlier workflow](README_historical.md) and its supporting directories outside paper/ preserve the 2005–2016 identity analysis and other historical work. Its tables and single-outcome figures use earlier specifications. Use the paper/ directory for the current manuscript, including both three-outcome figures and their uncertainty calculations.
