#!/usr/bin/env Rscript

# Auxiliary GLMM: model whether planned burden measurements are missing.
# This describes observed missingness patterns; it cannot establish MAR or MNAR.

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
sourced_path <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
if (!is.null(sourced_path) && nzchar(sourced_path)) {
  project_dir <- dirname(normalizePath(sourced_path, mustWork = TRUE))
} else if (length(script_arg) == 1L) {
  project_dir <- dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
} else {
  candidates <- unique(c(getwd(), file.path(getwd(), "Project", "MUSED-Study-Dataset")))
  hits <- candidates[dir.exists(file.path(candidates, "dataverse_files"))]
  if (!length(hits)) stop("Open the MUSED-Study-Dataset RStudio project or run this file with Rscript.")
  project_dir <- normalizePath(hits[1], mustWork = TRUE)
}

out_dir <- file.path(project_dir, "derived")
figure_dir <- file.path(out_dir, "figures")
report_path <- file.path(out_dir, "MUSED_model_results.md")
if (!requireNamespace("lme4", quietly = TRUE) || !requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Install lme4 and ggplot2 first.")
}
if (!file.exists(file.path(out_dir, "MUSED_momentary_burden_clean.csv"))) {
  source(file.path(project_dir, "clean_MUSED_data.R"), local = FALSE)
}
if (!file.exists(report_path)) stop("Run fit_MUSED_models.R before this diagnostic.")

burden <- read.csv(file.path(out_dir, "MUSED_momentary_burden_clean.csv"),
                   na.strings = c("", "NA"), stringsAsFactors = FALSE)
control_label <- "Đối chứng: TAU"
music_label <- "Trị liệu âm nhạc + TAU"
burden$id <- factor(burden$id)
burden$group_label <- factor(burden$group_label, levels = c(control_label, music_label))
burden$phase <- factor(burden$phase, levels = c("Pre", "Post"))
burden$time_moment <- factor(burden$time_moment, levels = sort(unique(burden$time_moment)))
burden$day_in_phase <- factor(ifelse(burden$time_day %in% c(1, 3), "Day 1", "Day 2"),
                              levels = c("Day 1", "Day 2"))
burden$day_id <- interaction(burden$id, burden$time_day, drop = TRUE, lex.order = TRUE)
burden$burden_missing <- as.integer(is.na(burden$burden))

fit <- lme4::glmer(
  burden_missing ~ group_label * phase + time_moment + day_in_phase +
    (1 | id) + (1 | day_id),
  data = burden, family = binomial(link = "logit"),
  control = lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
)
reduced <- update(fit, . ~ . - group_label:phase)
lrt <- as.data.frame(anova(reduced, fit, test = "Chisq"))
term <- grep(":phasePost$", names(lme4::fixef(fit)), value = TRUE)
if (length(term) != 1L) stop("Could not identify the missingness group-by-phase term.")
estimate <- unname(lme4::fixef(fit)[term])
se <- sqrt(vcov(fit)[term, term])
ci <- estimate + qnorm(c(.025, .975)) * se
p_col <- grep("Pr\\(>Chisq\\)", names(lrt), value = TRUE)
lrt_p <- if (length(p_col)) lrt[[p_col[1]]][2] else NA_real_
odds_ratio_ratio <- exp(estimate)

burden$planned <- 1L
person_phase <- stats::aggregate(
  cbind(missing = burden$burden_missing, planned = burden$planned),
  by = burden[c("id", "group_label", "phase")], FUN = sum
)
person_phase$id <- as.character(person_phase$id)
person_phase$group_label <- factor(person_phase$group_label,
                                  levels = c(control_label, music_label))
person_phase$phase <- factor(person_phase$phase, levels = c("Pre", "Post"))

# Cluster bootstrap by participant, stratified by group. This gives an honest
# descriptive plot of observed rates without pretending a zero-RE GLMM
# prediction represents the average participant.
set.seed(20261212L)
cells <- expand.grid(
  group_label = c(control_label, music_label), phase = c("Pre", "Post"),
  stringsAsFactors = FALSE
)
summary_rows <- lapply(seq_len(nrow(cells)), function(i) {
  keep <- as.character(person_phase$group_label) == cells$group_label[i] &
    as.character(person_phase$phase) == cells$phase[i]
  cell_data <- person_phase[keep, , drop = FALSE]
  observed_missing <- sum(cell_data$missing)
  observed_planned <- sum(cell_data$planned)
  ids <- unique(cell_data$id)
  bootstrap_rate <- replicate(2000L, {
    sampled <- sample(ids, length(ids), replace = TRUE)
    picked <- match(sampled, cell_data$id)
    sum(cell_data$missing[picked]) / sum(cell_data$planned[picked])
  })
  data.frame(
    group_label = cells$group_label[i], phase = cells$phase[i],
    missing = observed_missing, planned = observed_planned,
    estimate = observed_missing / observed_planned,
    lower = unname(stats::quantile(bootstrap_rate, .025, na.rm = TRUE)),
    upper = unname(stats::quantile(bootstrap_rate, .975, na.rm = TRUE))
  )
})
predicted <- do.call(rbind, summary_rows)
predicted$phase <- factor(predicted$phase, levels = c("Pre", "Post"))
predicted$group_label <- factor(predicted$group_label, levels = c(control_label, music_label))
max_y <- min(1, max(.5, ceiling(max(predicted$upper) * 10) / 10))
utils::write.csv(predicted,
                 file.path(out_dir, "MUSED_burden_missingness_rates.csv"), row.names = FALSE)
missing_plot <- ggplot2::ggplot(
  predicted,
  ggplot2::aes(x = phase, y = estimate, group = group_label,
               colour = group_label, linetype = group_label)
) +
  ggplot2::geom_line(linewidth = .8, position = ggplot2::position_dodge(width = .1)) +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = lower, ymax = upper), width = .08,
                         linewidth = .55, position = ggplot2::position_dodge(width = .1)) +
  ggplot2::geom_point(size = 2.8, position = ggplot2::position_dodge(width = .1)) +
  ggplot2::scale_colour_manual(values = c("#3B6FB6", "#C35A25")) +
  ggplot2::scale_linetype_manual(values = c("solid", "dashed")) +
  ggplot2::scale_y_continuous(limits = c(0, max_y), breaks = seq(0, max_y, by = .1),
                              labels = function(x) paste0(round(100 * x), "%")) +
  ggplot2::labs(
    title = "Tỷ lệ lần đo burden bị thiếu",
    subtitle = "Tỷ lệ quan sát; khoảng tin cậy bootstrap 95% lấy người tham gia làm cụm",
    x = "Giai đoạn", y = "Tỷ lệ lần đo bị thiếu", colour = "Nhóm", linetype = "Nhóm"
  ) +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave(file.path(figure_dir, "model-burden-missingness.png"), missing_plot,
                width = 8.5, height = 5.5, dpi = 180)
missing_effect <- data.frame(
  Interaction_log_odds = estimate, CI_low = ci[1], CI_high = ci[2],
  Ratio_of_odds_ratios = odds_ratio_ratio,
  OR_ratio_CI_low = exp(ci[1]), OR_ratio_CI_high = exp(ci[2]), LRT_p = lrt_p
)
utils::write.csv(missing_effect,
                 file.path(out_dir, "MUSED_burden_missingness_interaction.csv"), row.names = FALSE)
saveRDS(fit, file.path(out_dir, "MUSED_burden_missingness_model.rds"))

fmt <- function(x) formatC(x, format = "f", digits = 3L)
p_text <- if (is.na(lrt_p)) "not available" else if (lrt_p < .001) "< 0.001" else fmt(lrt_p)
section <- c(
  "## Missingness diagnostic model", "",
  "An auxiliary binomial GLMM models whether each planned burden row is missing (1 = missing, 0 = observed), with treatment, phase, their interaction, moment, day position, and participant/participant-day random intercepts. This describes missingness associated with recorded variables; it cannot determine whether missing outcomes are MAR or MNAR.",
  "",
  "![Observed burden missingness rates by group and phase](figures/model-burden-missingness.png)",
  "",
  "Points show the observed proportion of planned burden rows that are missing in each group and phase. Error bars are 95% percentile intervals from 2,000 participant-cluster bootstrap samples, resampled within treatment group. The interaction is the change in missingness log-odds from Pre to Post in the music arm relative to control.",
  "",
  "Observed rates (missing / planned rows):",
  paste0("| Group | Phase | Missing / planned | Rate | Cluster-bootstrap 95% interval |"),
  "|:--|:--|--:|--:|:--|",
  vapply(seq_len(nrow(predicted)), function(i) paste0(
    "| ", as.character(predicted$group_label[i]), " | ",
    as.character(predicted$phase[i]), " | ", predicted$missing[i], " / ",
    predicted$planned[i], " | ", fmt(100 * predicted$estimate[i]), "% | [",
    fmt(100 * predicted$lower[i]), "%, ", fmt(100 * predicted$upper[i]), "%] |"
  ), character(1)),
  "",
  "",
  paste0("Interaction log-odds = ", fmt(estimate), " (95% CI ", fmt(ci[1]), " to ", fmt(ci[2]), "); ratio of odds ratios = ", fmt(odds_ratio_ratio), " (95% CI ", fmt(exp(ci[1])), " to ", fmt(exp(ci[2])), "); LRT p = ", p_text, "; singular fit = ", lme4::isSingular(fit), "."),
  "",
  paste0("The fitted participant-day random-intercept SD is ",
         fmt(as.data.frame(lme4::VarCorr(fit))$sdcor[1]),
         "; together with the wide interaction interval, this signals weak information for precise adjusted comparisons. Treat the GLMM test as exploratory."),
  "",
  "This is a missingness diagnostic, not an outcome sensitivity analysis. A non-significant missingness test would not prove MAR."
)
report_lines <- readLines(report_path, warn = FALSE, encoding = "UTF-8")
marker <- "## Missingness diagnostic model"
at <- match(marker, report_lines)
if (!is.na(at)) {
  next_heading <- which(seq_along(report_lines) > at & grepl("^## ", report_lines))
  end <- if (length(next_heading)) next_heading[1] - 1L else length(report_lines)
  report_lines <- report_lines[-seq.int(at, end)]
}
insert_at <- match("## Primary outcome: burden LMM", report_lines)
if (is.na(insert_at)) stop("Could not find the primary outcome section in the model report.")
report_lines <- append(report_lines, section, after = insert_at - 1L)
writeLines(report_lines, report_path, useBytes = TRUE)

cat("Burden missingness GLMM complete. Missing rows:", sum(burden$burden_missing),
    "/", nrow(burden), "| interaction LRT p:", p_text,
    "| singular fit:", lme4::isSingular(fit), "\n")
if (interactive()) print(missing_plot)
source(file.path(project_dir, "render_MUSED_model_visuals.R"), local = FALSE)
