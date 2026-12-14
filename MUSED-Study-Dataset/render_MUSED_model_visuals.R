#!/usr/bin/env Rscript

# Create reader-friendly fixed-effect plots from the saved mixed-model fits.
# No refitting or edits to the source or derived outcome data are performed.

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
sourced_path <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
if (!is.null(sourced_path) && nzchar(sourced_path)) {
  script_path <- normalizePath(sourced_path, mustWork = TRUE)
  project_dir <- dirname(script_path)
} else if (length(script_arg) == 1L) {
  script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
  project_dir <- dirname(script_path)
} else if (!exists("project_dir", inherits = TRUE)) {
  candidates <- unique(c(getwd(), file.path(getwd(), "Project", "MUSED-Study-Dataset")))
  hits <- candidates[file.exists(file.path(candidates, "derived", "MUSED_fitted_models.rds"))]
  if (!length(hits)) {
    stop("Open the MUSED-Study-Dataset RStudio project, or run this file with Rscript.")
  }
  project_dir <- normalizePath(hits[1], mustWork = TRUE)
}

out_dir <- file.path(project_dir, "derived")
figure_dir <- file.path(out_dir, "figures")
model_path <- file.path(out_dir, "MUSED_fitted_models.rds")
report_path <- file.path(out_dir, "MUSED_model_results.md")
if (!file.exists(model_path) || !file.exists(report_path)) {
  stop("Run fit_MUSED_models.R first to create the fitted models and report.")
}
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 first.")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

fits <- readRDS(model_path)
burden_model <- fits$burden
gamma_model <- fits$cortisol_gamma
lognormal_model <- fits$cortisol_lognormal

fixed_effect_means <- function(model, grid, response = c("identity", "log")) {
  response <- match.arg(response)
  fixed_formula_terms <- delete.response(terms(model))
  X <- model.matrix(fixed_formula_terms, grid)
  beta <- lme4::fixef(model)
  X <- X[, names(beta), drop = FALSE]
  V <- as.matrix(vcov(model))

  cells <- unique(grid[c("group_label", "phase")])
  result <- lapply(seq_len(nrow(cells)), function(i) {
    keep <- as.character(grid$group_label) == as.character(cells$group_label[i]) &
      as.character(grid$phase) == as.character(cells$phase[i])
    x_bar <- colMeans(X[keep, , drop = FALSE])
    eta <- sum(x_bar * beta)
    se <- sqrt(max(0, as.numeric(t(x_bar) %*% V %*% x_bar)))
    interval <- eta + qnorm(c(0.025, 0.975)) * se
    transform_value <- if (response == "log") exp else identity
    data.frame(
      group_label = as.character(cells$group_label[i]),
      phase = as.character(cells$phase[i]),
      estimate = transform_value(eta),
      lower = transform_value(interval[1]),
      upper = transform_value(interval[2])
    )
  })
  do.call(rbind, result)
}

# Equal-weight average across moment and day levels for burden.
b_frame <- model.frame(burden_model)
b_grid <- expand.grid(
  group_label = levels(b_frame$group_label),
  phase = levels(b_frame$phase),
  time_moment = levels(b_frame$time_moment),
  day_in_phase = levels(b_frame$day_in_phase),
  KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
)
b_grid$group_label <- factor(b_grid$group_label, levels = levels(b_frame$group_label))
b_grid$phase <- factor(b_grid$phase, levels = levels(b_frame$phase))
b_grid$time_moment <- factor(b_grid$time_moment, levels = levels(b_frame$time_moment))
b_grid$day_in_phase <- factor(b_grid$day_in_phase, levels = levels(b_frame$day_in_phase))
b_means <- fixed_effect_means(burden_model, b_grid)

# Cortisol is evaluated at the median observed minutes after waking and averaged
# equally across the two day positions. The spline knots are retained from the fit.
c_clean <- read.csv(file.path(out_dir, "MUSED_cortisol_clean.csv"),
                    na.strings = c("", "NA"), stringsAsFactors = FALSE)
c_minutes <- c_clean$relativetime[!is.na(c_clean$cortisol) & !is.na(c_clean$relativetime)]
median_wake_minutes <- median(c_minutes)
c_frame <- model.frame(gamma_model)
c_grid <- expand.grid(
  group_label = levels(c_frame$group_label),
  phase = levels(c_frame$phase),
  day_in_phase = levels(c_frame$day_in_phase),
  rt_hours = median_wake_minutes / 60,
  KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
)
c_grid$group_label <- factor(c_grid$group_label, levels = levels(c_frame$group_label))
c_grid$phase <- factor(c_grid$phase, levels = levels(c_frame$phase))
c_grid$day_in_phase <- factor(c_grid$day_in_phase, levels = levels(c_frame$day_in_phase))
c_means <- fixed_effect_means(gamma_model, c_grid, response = "log")

means <- rbind(
  transform(b_means, outcome = "Burden (điểm theo file)"),
  transform(c_means,
            outcome = paste0("Cortisol (đơn vị file; tại ", round(median_wake_minutes), " phút sau thức dậy)"))
)
means$phase <- factor(means$phase, levels = c("Pre", "Post"))
means$group_label <- factor(means$group_label,
                            levels = c("Đối chứng: TAU", "Trị liệu âm nhạc + TAU"))
dodge <- ggplot2::position_dodge(width = 0.10)
trajectory_plot <- ggplot2::ggplot(
  means,
  ggplot2::aes(x = phase, y = estimate, colour = group_label,
               linetype = group_label, group = group_label)
) +
  ggplot2::geom_line(linewidth = 0.8, position = dodge) +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = lower, ymax = upper), width = 0.08,
                         linewidth = 0.55, position = dodge) +
  ggplot2::geom_point(size = 2.8, position = dodge) +
  ggplot2::facet_wrap(~ outcome, scales = "free_y", ncol = 1) +
  ggplot2::scale_colour_manual(values = c("#3B6FB6", "#C35A25")) +
  ggplot2::scale_linetype_manual(values = c("solid", "dashed")) +
  ggplot2::scale_x_discrete(labels = c(Pre = "Pre", Post = "Post")) +
  ggplot2::labs(
    title = "Mô hình ước lượng mức trung bình theo nhóm và giai đoạn",
    subtitle = paste0("Chấm/đường = dự đoán fixed effects; vạch = KTC Wald 95%.\n",
                      "Burden trung bình đều qua moment/ngày; cortisol tại ",
                      round(median_wake_minutes), " phút sau thức dậy; random effects = 0."),
    x = "Giai đoạn đo", y = "Giá trị dự đoán", colour = "Nhóm", linetype = "Nhóm",
    caption = NULL
  ) +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())

interaction_row <- function(model, label, outcome, scale = c("identity", "percent")) {
  scale <- match.arg(scale)
  term <- grep(":phasePost$", names(lme4::fixef(model)), value = TRUE)
  if (length(term) != 1L) stop("Could not find the group-by-phase coefficient for ", label)
  beta <- unname(lme4::fixef(model)[term])
  se <- sqrt(vcov(model)[term, term])
  ci <- beta + qnorm(c(0.025, 0.975)) * se
  if (scale == "percent") {
    estimate <- 100 * (exp(beta) - 1)
    ci <- 100 * (exp(ci) - 1)
  } else {
    estimate <- beta
  }
  data.frame(outcome = outcome, model = label, estimate = estimate,
             lower = ci[1], upper = ci[2], stringsAsFactors = FALSE)
}

effects <- rbind(
  interaction_row(burden_model, "Burden LMM", "Burden (điểm)", "identity"),
  interaction_row(gamma_model, "Gamma GLMM", "Cortisol (% thay đổi tương đối)", "percent"),
  interaction_row(lognormal_model, "Lognormal LMM", "Cortisol (% thay đổi tương đối)", "percent")
)
effects$outcome <- factor(effects$outcome,
                          levels = c("Burden (điểm)", "Cortisol (% thay đổi tương đối)"))
effects$model <- factor(effects$model,
                        levels = c("Burden LMM", "Gamma GLMM", "Lognormal LMM"))
interaction_plot <- ggplot2::ggplot(effects, ggplot2::aes(x = estimate, y = model)) +
  ggplot2::geom_vline(xintercept = 0, colour = "#777777", linetype = "dashed") +
  ggplot2::geom_segment(ggplot2::aes(x = lower, xend = upper, yend = model),
                        linewidth = 0.9, colour = "#3B6FB6") +
  ggplot2::geom_point(size = 3, shape = 21, fill = "#C35A25", colour = "#222222") +
  ggplot2::facet_wrap(~ outcome, scales = "free", ncol = 1) +
  ggplot2::labs(
    title = "Chênh lệch Pre–Post giữa hai nhóm",
    subtitle = "Điểm = ước lượng tương tác group × phase; đoạn = KTC Wald 95%; đường 0 = không chênh lệch",
    x = "Ước lượng (đơn vị được ghi ở từng panel)", y = NULL
  ) +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                 panel.grid.minor = ggplot2::element_blank(),
                 strip.text = ggplot2::element_text(face = "bold"))

trajectory_path <- file.path(figure_dir, "model-adjusted-trajectories.png")
interaction_path <- file.path(figure_dir, "model-interaction-effects.png")
ggplot2::ggsave(trajectory_path, trajectory_plot, width = 9, height = 8, dpi = 180)
ggplot2::ggsave(interaction_path, interaction_plot, width = 9, height = 6, dpi = 180)

report_lines <- readLines(report_path, warn = FALSE, encoding = "UTF-8")
marker <- "## Model-based visual summary"
marker_at <- match(marker, report_lines)
if (!is.na(marker_at)) report_lines <- report_lines[seq_len(marker_at - 1L)]
visual_lines <- c(
  "",
  marker,
  "",
  "![Model-adjusted Pre–Post trajectories by treatment group](figures/model-adjusted-trajectories.png)",
  "",
  paste0("Burden predictions average equally across time moments and days. Cortisol predictions are evaluated at the median observed time since waking (", round(median_wake_minutes), " minutes) and average equally across days. Both plots use fixed effects with random effects set to zero; error bars are Wald 95% confidence intervals for each estimated mean.", " Separate confidence intervals are descriptive; use the interaction plot and model contrast below to assess the between-group change difference."),
  "",
  "![Group by phase interaction estimates and 95% confidence intervals](figures/model-interaction-effects.png)",
  "",
  "The burden interaction is shown in burden points. Cortisol interactions are transformed to percent differences in the Pre–Post ratio of the music group relative to control. The scales differ by panel; the vertical zero line means no difference in either panel.",
  "",
  "Visualization design guidance: Kassis, T., Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026). *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. arXiv:2609.00065. https://doi.org/10.48550/arXiv.2609.00065."
)
writeLines(c(report_lines, visual_lines), report_path, useBytes = TRUE)

# A single browser-openable page gives a notebook-like visual entry point.
fmt_dashboard <- function(x) formatC(x, format = "f", digits = 1L)
metric_card <- function(title, estimate, interval, note) {
  paste0(
    "<article class='metric'><h3>", title, "</h3><strong>", estimate,
    "</strong><p>95% CI: ", interval, "</p><small>", note, "</small></article>"
  )
}
plot_figure <- function(title, filename, alt) {
  paste0(
    "<figure><img src='figures/", filename, "' alt='", alt,
    "'><figcaption>", title, "</figcaption></figure>"
  )
}
effect_card <- function(model_name, unit, i) {
  est <- effects$estimate[i]
  sign <- if (est > 0) "+" else ""
  metric_card(
    model_name,
    paste0(sign, fmt_dashboard(est), unit),
    paste0(fmt_dashboard(effects$lower[i]), unit, "; ", fmt_dashboard(effects$upper[i]), unit),
    "Ước lượng group × phase; khoảng tin cậy cắt qua 0 nghĩa là chưa thấy khác biệt rõ."
  )
}

dashboard_path <- file.path(out_dir, "MUSED_model_visualization.html")
eda_figures <- c(
  plot_figure("Tỷ lệ thiếu theo biến", "missingness-chart-1.png", "Biểu đồ dữ liệu thiếu theo biến"),
  plot_figure("Tỷ lệ thiếu theo nhóm và giai đoạn", "phase-missingness-1.png", "Biểu đồ dữ liệu thiếu theo nhóm và Pre/Post"),
  plot_figure("Phân bố burden", "burden-distribution-1.png", "Histogram các điểm burden"),
  plot_figure("Phân bố cortisol", "cortisol-distribution-1.png", "Histogram cortisol lệch phải"),
  plot_figure("Quỹ đạo từng người", "participant-trajectories-1.png", "Các quỹ đạo Pre/Post của người tham gia"),
  plot_figure("Cortisol theo mã thời điểm", "cortisol-time-moment-1.png", "Boxplot cortisol theo thời điểm lấy mẫu")
)
diagnostic_figures <- c(
  plot_figure("Burden LMM: residual theo fitted", "model-diagnostics-burden-residuals.png", "Residual so với fitted của burden LMM"),
  plot_figure("Burden LMM: Q–Q", "model-diagnostics-burden-qq.png", "Q-Q plot residual burden LMM"),
  plot_figure("Cortisol Gamma: residual theo fitted", "model-diagnostics-cortisol-gamma-residuals.png", "Pearson residual so với fitted của Gamma GLMM"),
  plot_figure("Cortisol Gamma: Q–Q", "model-diagnostics-cortisol-gamma-qq.png", "Q-Q plot Pearson residual của Gamma GLMM"),
  plot_figure("Cortisol lognormal: residual theo fitted", "model-diagnostics-cortisol-lognormal-residuals.png", "Residual so với fitted của lognormal LMM"),
  plot_figure("Cortisol lognormal: Q–Q", "model-diagnostics-cortisol-lognormal-qq.png", "Q-Q plot residual lognormal LMM")
)

dashboard_lines <- c(
  "<!doctype html>",
  "<html lang='vi'><head><meta charset='utf-8'>",
  "<meta name='viewport' content='width=device-width, initial-scale=1'>",
  "<title>MUSED — Kết quả mô hình</title>",
  "<style>",
  "*{box-sizing:border-box}body{margin:0;background:#f3f6fa;color:#243247;font:16px/1.55 -apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif}",
  "main{max-width:1180px;margin:0 auto;padding:30px 22px 56px}header{background:#18324f;color:#fff;padding:30px;border-radius:16px;margin-bottom:22px}",
  "h1{margin:0 0 8px;font-size:2rem}header p{margin:0;color:#dce7f3}section{background:#fff;border:1px solid #e1e8f0;border-radius:14px;padding:22px;margin:18px 0;box-shadow:0 5px 18px #203b5810}",
  "h2{margin:0 0 8px;font-size:1.35rem}h3{margin:0 0 8px;font-size:1rem}.muted{color:#607086;margin-top:0}",
  ".cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px;margin-top:16px}.metric{border:1px solid #dce5ee;background:#f9fbfd;border-radius:12px;padding:16px}.metric strong{display:block;font-size:1.65rem;color:#183f68}.metric p{margin:4px 0}.metric small{color:#607086}",
  "figure{margin:10px 0 20px}figure img{display:block;width:100%;height:auto;border:1px solid #e4e9ef;border-radius:9px;background:#fff}figcaption{font-weight:600;color:#43546a;margin-top:8px}",
  ".grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:18px}.grid figure{margin:0}details{margin:14px 0}summary{font-weight:700;cursor:pointer;padding:10px 0}footer{color:#65758a;font-size:.9rem;padding:16px 2px}",
  "@media(max-width:600px){main{padding:14px}header,section{padding:17px}h1{font-size:1.6rem}.grid{grid-template-columns:1fr}}",
  "</style></head><body><main>",
  "<header><h1>MUSED: kết quả LMM và GLMM</h1><p>Biểu đồ được tạo bằng R từ các mô hình đã fit. Mở trang này để xem xu hướng, tương tác group × phase và chẩn đoán mô hình.</p></header>",
  "<section><h2>Kết quả cần nhìn trước</h2><p class='muted'>Ước lượng âm ở burden nghiêng về mức giảm nhiều hơn ở nhóm trị liệu. Đường dọc số 0 trong biểu đồ tương tác là mức không khác biệt.</p><div class='cards'>",
  effect_card("Burden — LMM", " điểm", 1),
  effect_card("Cortisol — Gamma GLMM", "%", 2),
  effect_card("Cortisol — lognormal LMM", "%", 3),
  "</div></section>",
  "<section><h2>1. Nhìn xu hướng Pre–Post</h2><p class='muted'>Mỗi chấm là mức dự đoán của mô hình; các vạch là khoảng tin cậy 95%. Cortisol được điều chỉnh tại thời gian thức dậy trung vị. Đây là xu hướng ước lượng, không tự nó là phép kiểm định tương tác.</p>",
  plot_figure("Mức burden và cortisol dự đoán theo nhóm", "model-adjusted-trajectories.png", "Đường Pre/Post dự đoán cho burden và cortisol theo nhóm, kèm khoảng tin cậy 95%"),
  "</section>",
  "<section><h2>2. So sánh thay đổi giữa nhóm</h2><p class='muted'>Chấm là ước lượng group × phase; đoạn là KTC 95%. Burden được tính theo điểm. Cortisol được đổi sang phần trăm thay đổi tương đối. Mỗi panel có thang riêng; kiểm tra xem đoạn có cắt đường số 0 không.</p>",
  plot_figure("Ước lượng tương tác và khoảng tin cậy", "model-interaction-effects.png", "Ước lượng tương tác Pre/Post giữa nhóm trị liệu và đối chứng cho burden và cortisol"),
  "</section>",
  if (file.exists(file.path(figure_dir, "model-burden-missingness.png"))) c(
    "<section><h2>Kiểm tra dữ liệu burden bị thiếu</h2><p class='muted'>GLMM mô hình hóa xác suất một lần đo burden bị thiếu theo nhóm, Pre/Post, thời điểm và ngày. Kết quả này mô tả cơ chế thiếu theo biến quan sát được; nó không chứng minh dữ liệu thiếu theo MAR hay MNAR.</p>",
    plot_figure("Tỷ lệ burden bị thiếu theo nhóm/giai đoạn", "model-burden-missingness.png", "Tỷ lệ quan sát thiếu outcome burden theo nhóm và giai đoạn; khoảng tin cậy bootstrap theo người tham gia"),
    "</section>"
  ) else character(),
  "<section><details><summary>Khám phá dữ liệu (EDA)</summary><div class='grid'>", eda_figures,
  "</div></details></section>",
  "<section><details><summary>Chẩn đoán mô hình (residual và Q–Q)</summary><div class='grid'>", diagnostic_figures,
  "</div></details></section>",
  "<footer>Nguồn số liệu: các file MUSED công khai trong dataverse_files. Missing outcomes được giữ là NA; không được nội suy trong pipeline này. Xem thêm MUSED_model_results.md để đọc phương pháp, bảng và giới hạn.</footer>",
  "</main></body></html>"
)
writeLines(unlist(dashboard_lines, use.names = FALSE), dashboard_path, useBytes = TRUE)

cat("Created model-adjusted trajectories and group-by-phase effect plots in derived/figures/.\n")
cat("Updated derived/MUSED_model_results.md. Median cortisol time since waking:",
    round(median_wake_minutes), "minutes.\n")
cat("Created browser-ready visual dashboard: derived/MUSED_model_visualization.html\n")

# When sourced in RStudio or another interactive R session, show both plots
# in the active graphics pane just like notebook cell output.
if (interactive()) {
  message("Displaying the model plots in the active R graphics pane.")
  print(trajectory_plot)
  print(interaction_plot)
}
