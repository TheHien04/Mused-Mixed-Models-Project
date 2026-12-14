#!/usr/bin/env Rscript

# Fit the prespecified MUSED mixed models and write a reproducible report.
# Raw Dataverse files are never modified; the cleaning script creates derived copies.

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
sourced_path <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
if (!is.null(sourced_path) && nzchar(sourced_path)) {
  script_path <- normalizePath(sourced_path, mustWork = TRUE)
  project_dir <- dirname(script_path)
} else if (length(script_arg) == 1L) {
  script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
  project_dir <- dirname(script_path)
} else {
  candidates <- unique(c(getwd(), file.path(getwd(), "Project", "MUSED-Study-Dataset")))
  hits <- candidates[dir.exists(file.path(candidates, "dataverse_files"))]
  if (!length(hits)) {
    stop("Open the MUSED-Study-Dataset RStudio project or run this script with Rscript.")
  }
  project_dir <- normalizePath(hits[1], mustWork = TRUE)
}
## ---- analysis-setup ----
out_dir <- file.path(project_dir, "derived")
figure_dir <- file.path(out_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

required_packages <- c("lme4", "ggplot2", "knitr")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install these R packages first: ", paste(missing_packages, collapse = ", "))
library(lme4)
library(ggplot2)

# Rebuild derived files from untouched raw CSVs so the full pipeline is reproducible.
source(file.path(project_dir, "clean_MUSED_data.R"), local = FALSE)

burden <- read.csv(file.path(out_dir, "MUSED_momentary_burden_clean.csv"),
                   na.strings = c("", "NA"), stringsAsFactors = FALSE)
cortisol <- read.csv(file.path(out_dir, "MUSED_cortisol_clean.csv"),
                     na.strings = c("", "NA"), stringsAsFactors = FALSE)
control_label <- "Đối chứng: TAU"
music_label <- "Trị liệu âm nhạc + TAU"

prepare_repeated <- function(d) {
  d$id <- factor(d$id)
  d$group_label <- factor(d$group_label, levels = c(control_label, music_label))
  d$phase <- factor(d$phase, levels = c("Pre", "Post"))
  d$time_moment <- factor(d$time_moment, levels = sort(unique(d$time_moment)))
  # Days 1/2 are the two repeated days within Pre; days 3/4 within Post.
  d$day_in_phase <- factor(ifelse(d$time_day %in% c(1, 3), "Day 1", "Day 2"),
                           levels = c("Day 1", "Day 2"))
  d$day_id <- interaction(d$id, d$time_day, drop = TRUE, lex.order = TRUE)
  d$post01 <- as.integer(d$phase == "Post")
  d
}
burden <- prepare_repeated(burden)
cortisol <- prepare_repeated(cortisol)
cortisol$rt_hours <- cortisol$relativetime / 60

## ---- model-fitting ----
burden_ri_formula <- burden ~ group_label * phase + time_moment + day_in_phase +
  (1 | id) + (1 | day_id)
burden_rs_formula <- burden ~ group_label * phase + time_moment + day_in_phase +
  (1 + post01 | id) + (1 | day_id)
cortisol_ri_formula <- cortisol ~ group_label * phase + splines::ns(rt_hours, df = 3) +
  day_in_phase + (1 | id) + (1 | day_id)
cortisol_rs_formula <- cortisol ~ group_label * phase + splines::ns(rt_hours, df = 3) +
  day_in_phase + (1 + post01 | id) + (1 | day_id)
logcortisol_ri_formula <- log(cortisol) ~ group_label * phase + splines::ns(rt_hours, df = 3) +
  day_in_phase + (1 | id) + (1 | day_id)
logcortisol_rs_formula <- log(cortisol) ~ group_label * phase + splines::ns(rt_hours, df = 3) +
  day_in_phase + (1 + post01 | id) + (1 | day_id)

lmer_control <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
glmer_control <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))

choose_random_structure <- function(ri, rs) {
  use_slope <- !isSingular(rs, tol = 1e-4) && AIC(rs) < AIC(ri)
  list(model = if (use_slope) rs else ri,
       name = if (use_slope) "Participant random intercept + Pre/Post slope" else "Random intercepts only",
       use_slope = use_slope,
       comparison = as.data.frame(anova(ri, rs)))
}

cat("Fitting burden LMM candidates...\n")
b_ri <- lmer(burden_ri_formula, data = burden, REML = FALSE,
             na.action = na.exclude, control = lmer_control)
b_rs <- lmer(burden_rs_formula, data = burden, REML = FALSE,
             na.action = na.exclude, control = lmer_control)
b_choice <- choose_random_structure(b_ri, b_rs)
b_full <- b_choice$model
b_reduced <- update(b_full, formula = update(formula(b_full), . ~ . - group_label:phase))
b_interaction_lrt <- as.data.frame(anova(b_reduced, b_full))

cat("Fitting cortisol Gamma GLMM and lognormal LMM candidates...\n")
c_obs <- cortisol[!is.na(cortisol$cortisol), , drop = FALSE]
c_g_ri <- glmer(cortisol_ri_formula, data = c_obs, family = Gamma(link = "log"),
                na.action = na.exclude, control = glmer_control)
c_g_rs <- glmer(cortisol_rs_formula, data = c_obs, family = Gamma(link = "log"),
                na.action = na.exclude, control = glmer_control)
c_g_choice <- choose_random_structure(c_g_ri, c_g_rs)
c_gamma <- c_g_choice$model
c_g_reduced <- update(c_gamma, formula = update(formula(c_gamma), . ~ . - group_label:phase))
c_g_interaction_lrt <- as.data.frame(anova(c_g_reduced, c_gamma))

c_l_ri <- lmer(logcortisol_ri_formula, data = c_obs, REML = FALSE,
               na.action = na.exclude, control = lmer_control)
c_l_rs <- lmer(logcortisol_rs_formula, data = c_obs, REML = FALSE,
               na.action = na.exclude, control = lmer_control)
c_l_choice <- choose_random_structure(c_l_ri, c_l_rs)
c_lognormal <- c_l_choice$model
c_l_reduced <- update(c_lognormal, formula = update(formula(c_lognormal), . ~ . - group_label:phase))
c_l_interaction_lrt <- as.data.frame(anova(c_l_reduced, c_lognormal))

interaction_name <- function(model) {
  nm <- grep(":phasePost$", names(fixef(model)), value = TRUE)
  if (length(nm) != 1L) stop("Could not uniquely identify group-by-phase coefficient.")
  nm
}
effect_row <- function(model, lrt, scale = "additive") {
  nm <- interaction_name(model)
  estimate <- unname(fixef(model)[nm])
  se <- sqrt(vcov(model)[nm, nm])
  ci <- estimate + qnorm(c(0.025, 0.975)) * se
  pcol <- grep("Pr\\(>Chisq\\)", names(lrt), value = TRUE)
  p <- if (length(pcol)) lrt[[pcol[1]]][2] else NA_real_
  if (scale == "ratio") {
    data.frame(Estimate = estimate, `95% CI low` = ci[1], `95% CI high` = ci[2],
               `Ratio of ratios` = exp(estimate), `Ratio CI low` = exp(ci[1]),
               `Ratio CI high` = exp(ci[2]), `LRT p` = p, check.names = FALSE)
  } else {
    data.frame(Estimate = estimate, `95% CI low` = ci[1], `95% CI high` = ci[2],
               `LRT p` = p, check.names = FALSE)
  }
}

burden_effect <- effect_row(b_full, b_interaction_lrt)
gamma_effect <- effect_row(c_gamma, c_g_interaction_lrt, scale = "ratio")
lognormal_effect <- effect_row(c_lognormal, c_l_interaction_lrt, scale = "ratio")

interaction_results <- data.frame(
  Outcome = c("Burden (score scale)", "Cortisol Gamma (log link)", "Cortisol lognormal (log scale)"),
  Estimate = c(burden_effect$Estimate, gamma_effect$Estimate, lognormal_effect$Estimate),
  CI_low = c(burden_effect$`95% CI low`, gamma_effect$`95% CI low`, lognormal_effect$`95% CI low`),
  CI_high = c(burden_effect$`95% CI high`, gamma_effect$`95% CI high`, lognormal_effect$`95% CI high`),
  Ratio_of_ratios = c(NA_real_, gamma_effect$`Ratio of ratios`, lognormal_effect$`Ratio of ratios`),
  Ratio_CI_low = c(NA_real_, gamma_effect$`Ratio CI low`, lognormal_effect$`Ratio CI low`),
  Ratio_CI_high = c(NA_real_, gamma_effect$`Ratio CI high`, lognormal_effect$`Ratio CI high`),
  LRT_p = c(burden_effect$`LRT p`, gamma_effect$`LRT p`, lognormal_effect$`LRT p`),
  check.names = FALSE
)

random_comparison_row <- function(label, choice) {
  tab <- choice$comparison
  pcol <- grep("Pr\\(>Chisq\\)", names(tab), value = TRUE)
  data.frame(Outcome = label,
             `AIC random intercept` = AIC(if (label == "Burden") b_ri else if (label == "Cortisol Gamma") c_g_ri else c_l_ri),
             `AIC random slope` = AIC(if (label == "Burden") b_rs else if (label == "Cortisol Gamma") c_g_rs else c_l_rs),
             `LRT p (approx.)` = if (length(pcol)) tab[[pcol[1]]][2] else NA_real_,
             `Selected structure` = choice$name, check.names = FALSE)
}
random_comparison <- rbind(random_comparison_row("Burden", b_choice),
                           random_comparison_row("Cortisol Gamma", c_g_choice),
                           random_comparison_row("Cortisol lognormal", c_l_choice))

## ---- validation-functions ----
make_id_folds <- function(d, k = 5L, seed = 8102L) {
  set.seed(seed)
  id_group <- unique(d[c("id", "group_label")])
  fold_map <- data.frame(id = character(), fold = integer(), stringsAsFactors = FALSE)
  for (g in levels(d$group_label)) {
    ids <- sample(as.character(id_group$id[id_group$group_label == g]))
    fold_map <- rbind(fold_map, data.frame(id = ids, fold = rep(seq_len(k), length.out = length(ids))))
  }
  fold_map
}

random_effect_variance <- function(model, newdata, group = "id") {
  vc <- VarCorr(model)
  G <- as.matrix(vc[[group]])
  if (ncol(G) > 1L && "post01" %in% colnames(G)) {
    z <- cbind(`(Intercept)` = 1, post01 = newdata$post01)
    z <- z[, colnames(G), drop = FALSE]
    rowSums((z %*% G) * z)
  } else {
    rep(as.numeric(G[1, 1]), nrow(newdata))
  }
}

fixed_design <- function(model, newdata) {
  X <- model.matrix(reformulas::nobars(formula(model)), newdata)
  X[, names(fixef(model)), drop = FALSE]
}

new_group_lmer_prediction <- function(model, newdata) {
  X <- fixed_design(model, newdata)
  beta <- fixef(model)
  mean_fixed <- as.vector(X %*% beta)
  fixed_var <- pmax(0, rowSums((X %*% as.matrix(vcov(model))) * X))
  v_id <- random_effect_variance(model, newdata, "id")
  v_day <- as.numeric(VarCorr(model)$day_id[1, 1])
  pred_var <- fixed_var + v_id + v_day + sigma(model)^2
  se <- sqrt(pmax(pred_var, 0))
  data.frame(prediction = mean_fixed, lower = mean_fixed - qnorm(.975) * se,
             upper = mean_fixed + qnorm(.975) * se)
}

conditional_lmer_prediction <- function(model, newdata) {
  if (ncol(as.matrix(VarCorr(model)$id)) > 1L) {
    re_formula <- ~(1 + post01 | id)
  } else {
    re_formula <- ~(1 | id)
  }
  pred <- as.numeric(predict(model, newdata = newdata, re.form = re_formula,
                             allow.new.levels = TRUE))
  X <- fixed_design(model, newdata)
  fixed_var <- pmax(0, rowSums((X %*% as.matrix(vcov(model))) * X))
  re_id <- ranef(model, condVar = TRUE)$id
  post_var <- attr(re_id, "postVar")
  id_cond_var <- numeric(nrow(newdata))
  for (i in seq_len(nrow(newdata))) {
    j <- match(as.character(newdata$id[i]), rownames(re_id))
    if (is.na(j)) next
    P <- post_var[, , j, drop = FALSE][, , 1]
    z <- if (nrow(P) == 2L) c(1, newdata$post01[i]) else 1
    id_cond_var[i] <- as.numeric(t(z) %*% P %*% z)
  }
  v_day <- as.numeric(VarCorr(model)$day_id[1, 1])
  se <- sqrt(pmax(fixed_var + id_cond_var + v_day + sigma(model)^2, 0))
  data.frame(prediction = pred, lower = pred - qnorm(.975) * se,
             upper = pred + qnorm(.975) * se)
}

score_predictions <- function(actual, pred, lower = NULL, upper = NULL) {
  keep <- is.finite(actual) & is.finite(pred)
  if (!any(keep)) return(data.frame(n = 0, RMSE = NA, MAE = NA, Coverage95 = NA, MeanPIWidth = NA))
  coverage <- width <- NA_real_
  if (!is.null(lower) && !is.null(upper)) {
    in_interval <- actual >= lower & actual <= upper
    coverage <- mean(in_interval[keep], na.rm = TRUE)
    width <- mean((upper - lower)[keep], na.rm = TRUE)
  }
  data.frame(n = sum(keep), RMSE = sqrt(mean((actual[keep] - pred[keep])^2)),
             MAE = mean(abs(actual[keep] - pred[keep])), Coverage95 = coverage,
             MeanPIWidth = width)
}

cv_new_participants <- function(d, model_formula, k = 5L, seed = 8102L) {
  fold_map <- make_id_folds(d, k, seed)
  d$cv_fold <- fold_map$fold[match(as.character(d$id), fold_map$id)]
  held <- list()
  for (f in seq_len(k)) {
    train <- d[d$cv_fold != f & !is.na(d$burden), , drop = FALSE]
    test <- d[d$cv_fold == f & !is.na(d$burden), , drop = FALSE]
    fit <- lmer(model_formula, data = train, REML = TRUE, na.action = na.exclude,
                control = lmer_control)
    pr <- new_group_lmer_prediction(fit, test)
    held[[f]] <- data.frame(actual = test$burden, pr)
    cat("  burden new-person fold", f, "complete\n")
  }
  do.call(rbind, held)
}

cv_existing_people_new_day <- function(d, model_formula, k = 4L, seed = 8103L) {
  days <- unique(d[c("id", "day_id")])
  counts <- table(days$id)
  eligible <- names(counts[counts >= 2L])
  days <- days[as.character(days$id) %in% eligible, , drop = FALSE]
  set.seed(seed)
  days$fold <- NA_integer_
  for (id_value in unique(as.character(days$id))) {
    idx <- which(as.character(days$id) == id_value)
    idx <- sample(idx)
    days$fold[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  d$cv_fold <- days$fold[match(as.character(d$day_id), as.character(days$day_id))]
  held <- list()
  for (f in seq_len(k)) {
    train <- d[d$cv_fold != f & !is.na(d$burden), , drop = FALSE]
    test <- d[d$cv_fold == f & as.character(d$id) %in% eligible & !is.na(d$burden), , drop = FALSE]
    if (!nrow(test)) next
    fit <- lmer(model_formula, data = train, REML = TRUE, na.action = na.exclude,
                control = lmer_control)
    pr <- conditional_lmer_prediction(fit, test)
    held[[length(held) + 1L]] <- data.frame(actual = test$burden, pr)
    cat("  burden existing-person day fold", f, "complete\n")
  }
  do.call(rbind, held)
}

marginal_mean_cortisol <- function(model, newdata, distribution = c("gamma", "lognormal")) {
  distribution <- match.arg(distribution)
  eta <- as.numeric(predict(model, newdata = newdata, re.form = NA, type = "link"))
  v_re <- random_effect_variance(model, newdata, "id") + as.numeric(VarCorr(model)$day_id[1, 1])
  if (distribution == "lognormal") v_re <- v_re + sigma(model)^2
  exp(eta + 0.5 * v_re)
}

## ---- run-validation ----
cat("Running grouped cross-validation for new participants...\n")
burden_new_cv <- cv_new_participants(burden, formula(b_full), k = 5L, seed = 8102L)
burden_new_score <- score_predictions(burden_new_cv$actual, burden_new_cv$prediction,
                                      burden_new_cv$lower, burden_new_cv$upper)
cat("Running day-held-out cross-validation for known participants...\n")
burden_existing_cv <- cv_existing_people_new_day(burden, formula(b_full), k = 4L, seed = 8103L)
burden_existing_score <- score_predictions(burden_existing_cv$actual, burden_existing_cv$prediction,
                                            burden_existing_cv$lower, burden_existing_cv$upper)

cat("Running grouped cross-validation to compare cortisol distributions...\n")
c_fold_map <- make_id_folds(c_obs, k = 5L, seed = 8104L)
c_obs$cv_fold <- c_fold_map$fold[match(as.character(c_obs$id), c_fold_map$id)]
c_cv <- list()
for (f in seq_len(5L)) {
  train <- c_obs[c_obs$cv_fold != f, , drop = FALSE]
  test <- c_obs[c_obs$cv_fold == f, , drop = FALSE]
  g_formula <- if (c_g_choice$use_slope) cortisol_rs_formula else cortisol_ri_formula
  l_formula <- if (c_l_choice$use_slope) logcortisol_rs_formula else logcortisol_ri_formula
  fit_g <- glmer(g_formula, data = train, family = Gamma(link = "log"),
                 na.action = na.exclude, control = glmer_control)
  fit_l <- lmer(l_formula, data = train, REML = TRUE,
                na.action = na.exclude, control = lmer_control)
  c_cv[[f]] <- data.frame(
    id = as.character(test$id), fold = f, actual = test$cortisol,
    Gamma = marginal_mean_cortisol(fit_g, test, "gamma"),
    Lognormal = marginal_mean_cortisol(fit_l, test, "lognormal")
  )
  cat("  cortisol participant fold", f, "complete\n")
}
c_cv <- do.call(rbind, c_cv)
c_gamma_score <- score_predictions(c_cv$actual, c_cv$Gamma)
c_lognormal_score <- score_predictions(c_cv$actual, c_cv$Lognormal)
c_cv_summary <- rbind(
  data.frame(Model = "Gamma GLMM (log link)", c_gamma_score, check.names = FALSE),
  data.frame(Model = "Lognormal LMM", c_lognormal_score, check.names = FALSE)
)

## ---- diagnostics-and-report ----
# Diagnostic plots are checks for the analyst to interpret, not automated pass/fail tests.
save_diagnostics <- function(model, outcome, filename, response_scale = "linear") {
  if (response_scale == "gamma") {
    fitted_value <- as.numeric(predict(model, re.form = NULL, type = "response"))
    residual_value <- as.numeric(residuals(model, type = "pearson"))
  } else {
    fitted_value <- as.numeric(fitted(model))
    residual_value <- as.numeric(residuals(model))
  }
  z <- data.frame(fitted = fitted_value, residual = residual_value)
  z <- z[is.finite(z$fitted) & is.finite(z$residual), , drop = FALSE]
  p1 <- ggplot(z, aes(x = fitted, y = residual)) + geom_point(alpha = 0.18, size = 0.8) +
    geom_hline(yintercept = 0, linetype = 2, colour = "#C66B2F") +
    geom_smooth(method = "loess", se = FALSE, linewidth = 0.6, colour = "#4C78A8") +
    labs(title = paste(outcome, "— residuals vs fitted"), x = "Fitted", y = "Residual") +
    theme_minimal(base_size = 11)
  q <- data.frame(theoretical = qqnorm(z$residual, plot.it = FALSE)$x,
                  sample = sort(z$residual))
  p2 <- ggplot(q, aes(x = theoretical, y = sample)) + geom_point(alpha = 0.45, size = 0.9) +
    geom_abline(slope = sd(z$residual), intercept = mean(z$residual),
                linetype = 2, colour = "#C66B2F") +
    labs(title = paste(outcome, "— residual Q-Q plot"), x = "Normal quantile", y = "Residual quantile") +
    theme_minimal(base_size = 11)
  base <- sub("\\.png$", "", filename)
  ggsave(file.path(figure_dir, paste0(base, "-residuals.png")), p1, width = 9, height = 5, dpi = 160)
  ggsave(file.path(figure_dir, paste0(base, "-qq.png")), p2, width = 7, height = 5, dpi = 160)
}
save_diagnostics(b_full, "Burden LMM", "model-diagnostics-burden.png")
save_diagnostics(c_gamma, "Cortisol Gamma GLMM", "model-diagnostics-cortisol-gamma.png", "gamma")
save_diagnostics(c_lognormal, "Cortisol lognormal LMM", "model-diagnostics-cortisol-lognormal.png")

fmt_num <- function(x, digits = 3L) ifelse(is.na(x), "—", formatC(x, format = "f", digits = digits))
fmt_p <- function(x) ifelse(is.na(x), "—", ifelse(x < 0.001, "< 0.001", formatC(x, format = "f", digits = 3)))
as_md <- function(x, digits = 3L) {
  for (j in seq_along(x)) {
    if (is.numeric(x[[j]]) && grepl("p$|p-value|LRT p", names(x)[j], ignore.case = TRUE)) {
      x[[j]] <- vapply(x[[j]], fmt_p, character(1))
    } else if (is.numeric(x[[j]]) && grepl("^(n|rows|missing|participants|days)$", names(x)[j], ignore.case = TRUE)) {
      x[[j]] <- vapply(x[[j]], fmt_num, character(1), digits = 0L)
    } else if (is.numeric(x[[j]])) {
      x[[j]] <- vapply(x[[j]], fmt_num, character(1), digits = digits)
    }
  }
  knitr::kable(x, format = "pipe", align = "l", row.names = FALSE)
}

missing_by_phase_group <- function(d, outcome) {
  keys <- expand.grid(group_label = levels(d$group_label), phase = levels(d$phase),
                      stringsAsFactors = FALSE)
  rows <- lapply(seq_len(nrow(keys)), function(i) {
    take <- d$group_label == keys$group_label[i] & d$phase == keys$phase[i]
    data.frame(Group = keys$group_label[i], Phase = keys$phase[i],
               Rows = sum(take), Missing = sum(is.na(d[[outcome]][take])),
               `Missing %` = 100 * mean(is.na(d[[outcome]][take])), check.names = FALSE)
  })
  do.call(rbind, rows)
}
missing_table <- rbind(
  transform(missing_by_phase_group(burden, "burden"), Outcome = "Burden"),
  transform(missing_by_phase_group(cortisol, "cortisol"), Outcome = "Cortisol")
)
missing_table <- missing_table[c("Outcome", "Group", "Phase", "Rows", "Missing", "Missing %")]

model_sample <- function(d, outcome) {
  keep <- !is.na(d[[outcome]])
  data.frame(Outcome = outcome, Rows = sum(keep), Participants = length(unique(d$id[keep])),
             Days = length(unique(d$day_id[keep])))
}
sample_table <- rbind(model_sample(burden, "burden"), model_sample(cortisol, "cortisol"))

burden_cv_table <- rbind(
  data.frame(Prediction = "New participant (5-fold by id)", burden_new_score, check.names = FALSE),
  data.frame(Prediction = "Known participant, held-out day (4-fold)", burden_existing_score, check.names = FALSE)
)

report_lines <- c(
  "# MUSED: mixed-effects analysis results",
  "",
  "This report is generated by `fit_MUSED_models.R` from derived copies of the public CSV files. Original files are not modified. Analyses use observed outcome rows; missing outcomes are not imputed.",
  "",
  "## Research questions",
  "",
  "1. **Primary:** Is the Pre–Post change in daily distress/burden different between music therapy + TAU and TAU?",
  "2. **Secondary:** Is the Pre–Post cortisol pattern different between groups, after accounting for time since waking?",
  "",
  "The accompanying MUSED paper describes a randomized study in women with MDD and daily stress/cortisol measurements. This project is a course reanalysis focused on mixed-effects structure and prediction, not a claim of a new treatment discovery. See [the study paper](SMI-41-e70026.pdf).",
  "",
  "## Analysis sample and missingness",
  "",
  as_md(sample_table, 0),
  "",
  "Counts of available rows and outcome missingness by arm and phase:",
  "",
  as_md(missing_table, 1),
  "",
  "Burden missingness is higher in Post, especially in the music arm. The models use available outcomes under a missing-at-random assumption conditional on included predictors; this assumption cannot be proven from these data. Interpret with the missingness table and conduct sensitivity analysis before a final causal claim.",
  "",
  "## Primary outcome: burden LMM",
  "",
  "Fixed effects are treatment arm, phase, `group × phase`, moment within day, and day within phase. The random effects allow participant-specific baseline/change and a separate intercept for each participant-day.",
  "",
  paste0("Selected random structure: **", b_choice$name, "**. The random-slope comparison uses AIC and an approximate LRT; variance-component tests are on a boundary, so the LRT is supporting evidence rather than a standalone decision."),
  "",
  "Random-structure comparison:", "", as_md(random_comparison[random_comparison$Outcome == "Burden", ], 3), "",
  "The interaction estimate is the difference in Pre–Post change (music arm minus control) on the burden scale. A negative value indicates a larger average decrease in the music arm.",
  "",
  as_md(burden_effect, 3), "",
  paste0("Interaction LRT p = ", fmt_p(burden_effect$`LRT p`), ". The estimate and interval describe uncertainty; do not interpret a non-significant result as proof of no effect."),
  "",
  "The accompanying paper reports a significant daily-distress interaction. This course model adds a participant-specific Pre–Post slope and explicit day/moment adjustments, so its estimate is not a like-for-like reproduction of that published model. Present the specification difference and avoid calling this a refutation of the paper.",
  "",
  "Residual checks for the selected model:", "",
  "![Burden LMM residuals](figures/model-diagnostics-burden-residuals.png)", "",
  "![Burden LMM Q-Q plot](figures/model-diagnostics-burden-qq.png)", "",
  "Inspect residual-vs-fitted for nonlinearity/funnel shape and Q-Q for major deviations. The random-slope fit should also be checked for convergence and singularity.",
  "",
  "## Secondary outcome: cortisol models",
  "",
  "Cortisol is positive and right-skewed. The Gamma model uses a log link and adjusts for actual time since awakening using a 3-df natural spline. The alternative lognormal model uses `log(cortisol)` as the LMM response. The Gamma interaction is shown as a ratio of ratios; values above 1 mean the relative Pre–Post change is higher in the music arm than in the control arm.",
  "",
  paste0("Selected Gamma random structure: **", c_g_choice$name, "**. Selected lognormal random structure: **", c_l_choice$name, "**."),
  "",
  "Gamma interaction on log scale and ratio scale:", "", as_md(gamma_effect, 3), "",
  "Lognormal interaction on log scale and ratio scale:", "", as_md(lognormal_effect, 3), "",
  "Random-structure comparisons:", "", as_md(random_comparison[random_comparison$Outcome != "Burden", ], 3), "",
  "Gamma Pearson residual diagnostic:", "",
  "![Cortisol Gamma Pearson residuals](figures/model-diagnostics-cortisol-gamma-residuals.png)", "",
  "![Cortisol Gamma Q-Q plot](figures/model-diagnostics-cortisol-gamma-qq.png)", "",
  "Lognormal LMM residual diagnostic:", "",
  "![Cortisol lognormal residuals](figures/model-diagnostics-cortisol-lognormal-residuals.png)", "",
  "![Cortisol lognormal Q-Q plot](figures/model-diagnostics-cortisol-lognormal-qq.png)", "",
  "Compare the cortisol distributions using grouped out-of-sample errors on the original cortisol scale below. AIC values from Gamma on the raw scale and Gaussian on the log scale are not directly compared.",
  "",
  "## Prediction and validation",
  "",
  "### Daily burden: new participants vs known participants",
  "",
  "New-participant validation holds every row for an `id` together and uses fixed-effect predictions for unseen people. Known-participant validation holds out a whole participant-day, estimates that participant's random effects from other days, and predicts the held-out day. Prediction intervals include fixed-effect uncertainty, applicable random-effect variation, the new-day variation, and residual variance; the known-person intervals also use the estimated conditional uncertainty in that person's random effects.",
  "",
  as_md(burden_cv_table, 3), "",
  "Coverage is the fraction of observed held-out outcomes inside the nominal 95% prediction intervals. It should be close to 0.95 for calibrated intervals; these intervals use a Gaussian approximation and coverage is an empirical check, not a guarantee.",
  "",
  "### Cortisol: grouped participant cross-validation",
  "",
  "All measurements for the same person stay in one fold. Predictions are marginal means for a new participant/day, including the estimated random-effect variance. Errors are computed on the original cortisol scale.",
  "",
  as_md(c_cv_summary, 3), "",
  "Choose between Gamma and lognormal using the cross-validated error pattern and residual checks together; small RMSE differences can be within fold-to-fold uncertainty.",
  "",
  "## Course concept map",
  "",
  "- `group`, `phase`, and their interaction are fixed effects; `group × phase` answers the treatment-change question.",
  "- Participant and participant-day intercepts are random effects for repeated/nested measurements.",
  "- `post01` varies within participant, so its random slope represents individual differences in Pre–Post change.",
  "- Burden uses an LMM; positive skewed cortisol is compared with a Gamma-log GLMM and a lognormal LMM.",
  "- Cross-validation separates new-person predictions from predictions for a new day of an already observed person.",
  "",
  "## Limits and next steps",
  "",
  "1. Confirm the formal burden scale and the values 100/101 from the data dictionary. The script preserves them; it does not remove or recode them.",
  "2. Cortisol file contains only `time_moment` codes 2–6. The model uses recorded `relativetime`; it does not invent a code-1 record.",
  "3. Missing outcomes may depend on unobserved distress. Report the higher Post missingness and add a planned sensitivity analysis.",
  "4. The random-slope and response-distribution decisions, coefficient intervals, diagnostics, and prediction scores should be explained in the presentation; do not present software output without interpretation.",
  "5. The ICD anxiety fields identify comorbid diagnoses, not repeated anxiety symptoms. Keep the scientific conclusion about daily distress/stress in women with MDD."
)
writeLines(report_lines, file.path(out_dir, "MUSED_model_results.md"), useBytes = TRUE)

write.csv(random_comparison, file.path(out_dir, "MUSED_random_structure_comparison.csv"), row.names = FALSE)
write.csv(interaction_results, file.path(out_dir, "MUSED_interaction_results.csv"), row.names = FALSE)
write.csv(burden_cv_table, file.path(out_dir, "MUSED_burden_validation.csv"), row.names = FALSE)
write.csv(c_cv_summary, file.path(out_dir, "MUSED_cortisol_cv_comparison.csv"), row.names = FALSE)
saveRDS(list(burden = b_full, cortisol_gamma = c_gamma, cortisol_lognormal = c_lognormal),
        file.path(out_dir, "MUSED_fitted_models.rds"))

# Diagnose whether planned burden measurements are missing differentially, then
# render the full report, dashboard, and interactive plots when sourced in RStudio.
source(file.path(project_dir, "fit_MUSED_missingness.R"), local = FALSE)

cat("\nAnalysis complete. Open derived/MUSED_model_results.md in Markdown Preview.\n")
cat("Primary interaction LRT p:", fmt_p(burden_effect$`LRT p`),
    "| Gamma interaction LRT p:", fmt_p(gamma_effect$`LRT p`), "\n")
