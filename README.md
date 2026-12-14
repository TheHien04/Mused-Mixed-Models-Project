# MUSED Mixed-Models Project

Reproducible R analysis of the MUSED study using mixed-effects models. The project examines participant-level variation in pre–post change and the relationship between cortisol and momentary burden.

## Research questions

1. Does pre–post change in cortisol or burden vary across participants, and what can the study design support us in concluding about population-level effects?
2. Are cortisol and momentary burden statistically associated within a person over time, and do people with higher average burden also tend to have different cortisol levels?

The study compares treatment as usual (TAU) with group music therapy added to TAU. Because each participant was assigned to one treatment arm, their outcome under the other arm is not observed; the analysis therefore distinguishes variation in observed pre–post changes from variation in individual causal treatment effects.

## Analysis

The main report uses repeated measurements nested within study days and participants. It fits Gamma mixed models for positive, right-skewed cortisol and Gaussian mixed models for scaled burden. The models include participant and participant-day random effects; random pre–post slopes are used to represent variation in change between participants. The report also separates within-person and between-person cortisol–burden associations, checks convergence and boundary estimates, compares models fitted to the same outcome and observations, and uses parametric bootstrap inference for random-slope variance tests.

## Repository contents

| File | Purpose |
|---|---|
| `mused_modeling_20261213_v1_en.qmd` | Complete analysis source and reproducible report |
| `scripts/mused_helpers.R` | Shared model-fitting, diagnostics, and bootstrap functions |
| `mused_modeling_20261213_v1_en.pdf` | Rendered report corresponding to the analysis source |

## Data

The source data are **not included** in this repository. Download the three CSV files from the [MUSED dataset on heiDATA](https://doi.org/10.11588/DATA/L9TEVQ) and place them in a folder named `data/` at the repository root, keeping the original filenames:

```text
data/
├── MUSED_main_2024-11-03.csv
├── MUSED_cortisol_2024_11-03.csv
└── MUSED_momentary burden_2024-11-03.csv
```

The dataset record lists a [CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/). Please consult the record for its terms and cite the data creators when using the data. The `data/` folder is ignored by Git so downloaded participant data are not accidentally committed.

**Suggested dataset citation:** Gaebel, C., Jarczok, M. N., Aguilar-Raab, C., Rittner, S., Warth, M., Stoffel, M., & Ditzen, B. (2025). *Psychobiological stress regulation through group music therapy in depressive women: Results from the randomized-controlled music therapy for depression (MUSED) study* [Data set]. heiDATA. https://doi.org/10.11588/DATA/L9TEVQ

## Requirements and how to render

- R and [Quarto](https://quarto.org/) installed.
- A LaTeX installation with XeLaTeX available for PDF output.
- The R packages below:

```r
install.packages(c(
  "dplyr", "tidyr", "lme4", "glmmTMB", "ggplot2",
  "janitor", "knitr", "rstudioapi"
))
```

After downloading the data, open the repository in RStudio or run this command from the repository root:

```sh
quarto render mused_modeling_20261213_v1_en.qmd --to pdf
```

The report uses 999 parametric-bootstrap replicates for each of four random-slope tests. The first render can take some time. Bootstrap cache files are created beside the QMD and reused on later renders; they are excluded from Git. To regenerate the caches, set `rebuild_bootstrap: true` in the QMD parameters.

## Authors and teaching

- **Project authors:** Nguyen The Hien and Nguyễn Anh Khôi
- **Instructor:** S. Nghiêm Hoàng Linh, Senior Lecturer, School of Mathematics and Statistics, Faculty of Science, The University of Sydney, Australia

This is a course project and a secondary analysis of the MUSED study data. Its findings should be interpreted in light of the study design and the limitations described in the report.

## License

The dataset has its own license as described above. No separate license is specified here for the project code or report.
