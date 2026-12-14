# MUSED Study: A Reproducible Mixed-Effects Analysis

**Longitudinal cortisol and momentary burden**

Course project using linear and generalized linear mixed-effects models in R.

## Project overview

This project is a reproducible secondary analysis of the randomized-controlled Music Therapy for Depression (MUSED) study. The study compares treatment as usual (TAU) with group music therapy delivered in addition to TAU. Participants were measured repeatedly across study phases, days, and measurement occasions, producing a multilevel data structure:

\[
\text{measurement occasion} \;\subset\; \text{day} \;\subset\; \text{participant}.
\]

The final analysis focuses on two questions:

1. **Participant variation in change:** Does pre–post change in cortisol or momentary burden vary across participants, and what population-level conclusions are supported by the design?
2. **Cortisol–burden association:** Is cortisol associated with momentary burden within the same participant over time, and do participants with higher average burden also tend to have different cortisol levels?

The dataset concerns stress regulation among women with major depressive disorder. It does not contain a repeated pre–post anxiety symptom scale; the analysis therefore does not estimate a treatment effect on anxiety.

## Statistical approach

### Question 1: change and participant heterogeneity

Treatment arm, phase, and their interaction are fixed effects. The arm-by-phase interaction estimates the difference between groups in their mean pre–post change. Participant and participant-day random intercepts account for dependence among repeated observations. A participant-level random slope for phase represents variation in observed pre–post change across people.

For participant \(i\), study day \(j\), and measurement occasion \(k\), a schematic predictor is

$$
\eta_{ijk}=\beta_0+\beta_GG_i+\beta_PP_{ij}+\beta_{GP}G_iP_{ij}+\mathbf{x}_{ijk}^{\mathsf T}\boldsymbol\gamma+u_i+v_{ij}+b_iP_{ij}.
$$

Here \(G_i\) denotes treatment arm, \(P_{ij}\) denotes phase, and \(\beta_{GP}\) is the group-by-phase contrast. The participant intercept \(u_i\), participant-day intercept \(v_{ij}\), and participant phase slope \(b_i\) represent distinct sources of clustering and heterogeneity. The response family and link determine how \(\eta_{ijk}\) maps to the expected outcome.

Cortisol is positive and right-skewed, so the primary model uses a Gamma response with a log link and a smooth adjustment for time since waking. Burden is analysed with a Gaussian mixed model after scaling the score. Results for the scaled outcome are converted back to the original score scale when interpreted.

The random-slope variance is tested with a parametric bootstrap because the null value of zero lies on the boundary of the variance parameter space. Model convergence and boundary or singular fits are checked separately. Models with different fixed effects are fitted by maximum likelihood; information criteria are compared only for models using the same response and observations. A Jacobian adjustment is applied when comparing a likelihood for log-transformed cortisol with a likelihood on the original cortisol scale.

A participant-specific random slope describes heterogeneity in observed pre–post trajectories. Since each participant received only one treatment arm, the data do not reveal that person's counterfactual change under the other arm; individual causal treatment effects cannot be identified directly.

### Question 2: within-person and between-person association

The analysis separates two sources of association. A within-person term asks whether a participant's burden at a measurement occasion is associated with their cortisol relative to their own average. A between-person term asks whether participants with higher average burden tend to have different cortisol levels. This decomposition avoids treating repeated measurements from the same person as independent evidence and does not imply a causal relationship.

The decomposition is

$$
B_{ijk}=\bar B_i+(B_{ijk}-\bar B_i),
$$

where \(\bar B_i\) is participant \(i\)'s mean burden. The coefficient for \(B_{ijk}-\bar B_i\) describes the within-person association; the coefficient for \(\bar B_i\) describes the between-person association.

## Repository guide

| Path | Role |
|---|---|
| `mused_modeling_20261213_v1_en.qmd` | Final integrated analysis and report source for the two research questions |
| `mused_modeling_20261213_v1_en.pdf` | Rendered report for the final integrated analysis |
| `scripts/mused_helpers.R` | Shared model-fitting, diagnostics, effect summaries, and bootstrap functions |
| `MUSED-Study-Dataset/MUSED_01_Data_and_EDA.qmd` | Data cleaning checks, structure, missingness, and exploratory visualisation |
| `MUSED-Study-Dataset/MUSED_02_Mixed_Models_and_Validation.qmd` | Earlier model workflow, inference, and validation report |
| `MUSED-Study-Dataset/clean_MUSED_data.R` | Conservative cleaning and validation of raw CSV files |
| `MUSED-Study-Dataset/fit_MUSED_models.R` | Earlier mixed-model and prediction-validation workflow |
| `MUSED-Study-Dataset/fit_MUSED_missingness.R` | Missingness analysis called by the model workflow |
| `MUSED-Study-Dataset/render_MUSED_model_visuals.R` | Model visualisation and report generation helper |
| `MUSED-Study-Dataset/MUSED_analysis_plan.md` | Initial analysis rationale and course-method mapping |
| `previous-analyses/MUSED_two_questions_compact.qmd` | Earlier compact analysis of the two research questions |
| `previous-analyses/MUSED_cortisol_M1_M5.qmd` | Earlier five-model cortisol comparison |

The `derived/` folder in `MUSED-Study-Dataset` is generated locally by the analysis scripts. Generated tables, model objects, figures, downloaded data, and bootstrap caches are excluded from Git.

## Data access and citation

Raw data are not stored in this repository. Download the three CSV files from the [MUSED dataset in heiDATA](https://doi.org/10.11588/DATA/L9TEVQ) and place them in `MUSED-Study-Dataset/dataverse_files/`, retaining their original filenames:

```text
MUSED-Study-Dataset/dataverse_files/
├── MUSED_main_2024-11-03.csv
├── MUSED_cortisol_2024_11-03.csv
└── MUSED_momentary burden_2024-11-03.csv
```

The dataset record lists a [CC BY 4.0 licence](https://creativecommons.org/licenses/by/4.0/). Please follow the dataset record's terms and acknowledge the data creators in any reuse.

**Dataset citation**

Gaebel, C., Jarczok, M. N., Aguilar-Raab, C., Rittner, S., Warth, M., Stoffel, M., & Ditzen, B. (2025). *Psychobiological stress regulation through group music therapy in depressive women: Results from the randomized-controlled music therapy for depression (MUSED) study* [Data set]. heiDATA. https://doi.org/10.11588/DATA/L9TEVQ

**Study article**

Gaebel, C., et al. (2025). *Psychobiological stress regulation in depressive women achieved through group music therapy: Results from the randomised-controlled Music Therapy for Depression study*. **Stress and Health, 41**, e70026. https://doi.org/10.1002/smi.70026

## Reproducibility

Install R, [Quarto](https://quarto.org/), and the required R packages:

```r
install.packages(c(
  "dplyr", "tidyr", "ggplot2", "lme4", "glmmTMB",
  "janitor", "knitr", "reformulas", "purrr", "rstudioapi"
))
```

For the preliminary workflow, open `MUSED-Study-Dataset/MUSED-Study-Dataset.Rproj` in RStudio. The data and EDA QMD calls `clean_MUSED_data.R` before exploring the derived tables. The mixed-model QMD reads its model-fitting chunks from `fit_MUSED_models.R`; the script also calls the missingness and visualisation helpers. Alternatively, from that project folder, run `Rscript fit_MUSED_models.R` to rebuild the derived analysis outputs. Model fitting and validation may take several minutes.

To render the final integrated PDF from the repository root:

```sh
quarto render mused_modeling_20261213_v1_en.qmd --to pdf
```

PDF rendering requires XeLaTeX. The final report requests 999 parametric-bootstrap replicates for each of four random-slope tests. The first render can take a while; bootstrap CSV caches are saved beside the QMD and reused on later renders. Set `rebuild_bootstrap: true` in the QMD parameters to regenerate them.

## Authors and teaching

- **Project authors:** Nguyen The Hien and Nguyen Anh Khoi
- **Course instructor:** S. Nghiem Hoang Linh, Senior Lecturer, School of Mathematics and Statistics, Faculty of Science, The University of Sydney, Australia

## Code and data licensing

The data are governed by the separate licence in the heiDATA record. No separate licence is specified in this repository for the project code or report.
