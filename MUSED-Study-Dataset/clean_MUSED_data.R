#!/usr/bin/env Rscript

# Reproducible, conservative cleaning for the MUSED CSV files.
# Raw files are read-only. Missing measurements are retained as NA; this script
# does not impute outcomes, delete observations, or remove statistical outliers.

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
 # A sourced file should use its own path, not the parent Rscript's --file path.
sourced_path <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
if (!is.null(sourced_path) && nzchar(sourced_path)) {
  script_path <- normalizePath(sourced_path, mustWork = TRUE)
} else if (length(script_arg) == 1L) {
  script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
} else {
  candidate <- file.path(getwd(), "clean_MUSED_data.R")
  if (!file.exists(candidate)) stop("Run with Rscript or source this file from its project folder.")
  script_path <- normalizePath(candidate, mustWork = TRUE)
}
project_dir <- dirname(script_path)
raw_dir <- file.path(project_dir, "dataverse_files")
out_dir <- file.path(project_dir, "derived")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_raw <- function(filename) {
  path <- file.path(raw_dir, filename)
  if (!file.exists(path)) stop("Missing input file: ", filename)
  x <- read.csv(path, na.strings = c("", "NA"), check.names = FALSE,
                stringsAsFactors = FALSE)
  # Dataverse/R exports include a saved row index in the first blank column.
  # Drop it only when it is exactly the sequence 1..n.
  index_col <- which(names(x) %in% c("", "Unnamed: 0"))
  if (length(index_col) == 1L) {
    idx <- suppressWarnings(as.numeric(x[[index_col]]))
    if (!anyNA(idx) && identical(idx, as.numeric(seq_len(nrow(x))))) {
      x[[index_col]] <- NULL
    }
  }
  x
}

main_raw <- read_raw("MUSED_main_2024-11-03.csv")
burden <- read_raw("MUSED_momentary burden_2024-11-03.csv")
cortisol <- read_raw("MUSED_cortisol_2024_11-03.csv")
main <- main_raw

required <- list(main = c("id", "group"), burden = c("id", "group", "time_pre_post", "time_day", "time_moment", "burden"),
                 cortisol = c("id", "group", "time_pre_post", "time_day", "time_moment", "cortisol"))
for (nm in names(required)) {
  dat <- get(nm)
  absent <- setdiff(required[[nm]], names(dat))
  if (length(absent)) stop(nm, " is missing required columns: ", paste(absent, collapse = ", "))
}

# Verify one arm per participant in each repeated-measure file.
burden_group_map <- unique(burden[c("id", "group")])
burden_group_map <- burden_group_map[!is.na(burden_group_map$id) & !is.na(burden_group_map$group), ]
if (anyDuplicated(burden_group_map$id)) stop("A participant has conflicting group codes in burden.")
if (any(!burden_group_map$group %in% c(0, 1))) stop("Unexpected burden group code; check the data dictionary.")

cortisol_group_code <- ifelse(toupper(cortisol$group) == "KG", 0L,
                              ifelse(toupper(cortisol$group) == "IG", 1L, NA_integer_))
cortisol_group_map <- unique(data.frame(id = cortisol$id, group_code = cortisol_group_code))
cortisol_group_map <- cortisol_group_map[!is.na(cortisol_group_map$id), ]
if (anyDuplicated(cortisol_group_map$id)) stop("A participant has conflicting group codes in cortisol.")
if (anyNA(cortisol_group_map$group_code)) stop("Unexpected cortisol group label; check the data dictionary.")

shared_ids <- intersect(burden_group_map$id, cortisol_group_map$id)
group_disagreements <- sum(
  burden_group_map$group[match(shared_ids, burden_group_map$id)] !=
    cortisol_group_map$group_code[match(shared_ids, cortisol_group_map$id)]
)
if (group_disagreements > 0L) stop("Group codes disagree across repeated-measure files.")

# Recover main's entirely blank group field from burden; cortisol independently
# confirms the mapping for participants found in both repeated-measure files.
main$group_original <- main$group
main$group <- burden_group_map$group[match(main$id, burden_group_map$id)]
if (anyNA(main$group)) stop("Could not map group for every main participant.")

group_labels <- c("Đối chứng: TAU", "Trị liệu âm nhạc + TAU")
main$group_label <- factor(group_labels[as.integer(main$group) + 1L], levels = group_labels)
burden$group <- as.integer(burden$group)
burden$burden <- suppressWarnings(as.numeric(burden$burden))
burden$phase <- factor(ifelse(burden$time_pre_post == 0, "Pre",
                              ifelse(burden$time_pre_post == 1, "Post", NA_character_)),
                       levels = c("Pre", "Post"))
burden$group_label <- factor(group_labels[burden$group + 1L], levels = group_labels)

cortisol$group_code <- as.integer(cortisol_group_code)
cortisol$group_label <- factor(group_labels[cortisol$group_code + 1L], levels = group_labels)
cortisol$cortisol <- suppressWarnings(as.numeric(cortisol$cortisol))
cortisol$phase <- factor(ifelse(tolower(cortisol$time_pre_post) == "pre", "Pre",
                                 ifelse(tolower(cortisol$time_pre_post) == "post", "Post", NA_character_)),
                         levels = c("Pre", "Post"))

if (anyNA(burden$phase) || anyNA(cortisol$phase)) stop("Unexpected or missing phase code; inspect before modeling.")
if (any(!burden$time_day %in% 1:4) || any(!burden$time_moment %in% 1:6)) stop("Unexpected burden time code.")
if (any(!cortisol$time_day %in% 1:4) || any(!cortisol$time_moment %in% 1:6)) stop("Unexpected cortisol time code.")

measurement_key_duplicates <- function(x) {
  key <- c("id", "time_pre_post", "time_day", "time_moment")
  sum(duplicated(x[key]))
}
main_id_duplicates <- sum(duplicated(main$id))
burden_key_duplicates <- measurement_key_duplicates(burden)
cortisol_key_duplicates <- measurement_key_duplicates(cortisol)
if (main_id_duplicates || burden_key_duplicates || cortisol_key_duplicates) {
  stop("Duplicate participant/measurement keys detected; no rows were removed.")
}

phase_day_errors <- sum((burden$time_day %in% 1:2 & burden$time_pre_post != 0) |
                        (burden$time_day %in% 3:4 & burden$time_pre_post != 1))
if (phase_day_errors) stop("Burden phase/day codes disagree; inspect before modeling.")

missing_by_variable <- function(x, label) {
  n <- colSums(is.na(x))
  data.frame(file = label, variable = names(n), missing = as.integer(n),
             total = nrow(x), percent = round(100 * as.integer(n) / nrow(x), 1),
             stringsAsFactors = FALSE)
}
missing_all <- rbind(missing_by_variable(main_raw, "main"),
                     missing_by_variable(burden, "burden"),
                     missing_by_variable(cortisol, "cortisol"))
missing_all <- missing_all[missing_all$missing > 0, ]

missing_group_phase <- function(x, group_col, outcome_col) {
  g <- x[[group_col]]
  phase <- as.character(x$phase)
  y_missing <- is.na(x[[outcome_col]])
  keys <- unique(data.frame(group = g, phase = phase))
  keys <- keys[!is.na(keys$group) & !is.na(keys$phase), ]
  keys$missing <- 0L
  keys$n <- 0L
  for (i in seq_len(nrow(keys))) {
    take <- g == keys$group[i] & phase == keys$phase[i]
    keys$missing[i] <- sum(y_missing[take])
    keys$n[i] <- sum(take)
  }
  keys$percent <- round(100 * keys$missing / keys$n, 1)
  keys$group_label <- group_labels[as.integer(keys$group) + 1L]
  keys
}
burden_missing_phase <- missing_group_phase(burden, "group", "burden")
cortisol_missing_phase <- missing_group_phase(cortisol, "group_code", "cortisol")

# Count absent participant/day/moment keys only over the time_moment codes that
# actually occur in this export. This is a diagnostic, not an imputation target.
observed_moments <- sort(unique(cortisol$time_moment))
candidate_grid <- expand.grid(id = unique(cortisol$id),
                             time_day = sort(unique(cortisol$time_day)),
                             time_moment = observed_moments)
observed_keys <- unique(cortisol[c("id", "time_day", "time_moment")])
grid_absent <- nrow(candidate_grid) - nrow(observed_keys)

write.csv(main, file.path(out_dir, "MUSED_main_clean.csv"), row.names = FALSE, na = "")
write.csv(burden, file.path(out_dir, "MUSED_momentary_burden_clean.csv"), row.names = FALSE, na = "")
write.csv(cortisol, file.path(out_dir, "MUSED_cortisol_clean.csv"), row.names = FALSE, na = "")
write.csv(missing_all, file.path(out_dir, "MUSED_missingness_by_variable.csv"), row.names = FALSE)

fmt_table <- function(x, columns) {
  x <- x[, columns, drop = FALSE]
  header <- paste0("| ", paste(columns, collapse = " | "), " |")
  sep <- paste0("|", paste(rep("---", length(columns)), collapse = "|"), "|")
  rows <- apply(x, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  paste(c(header, sep, rows), collapse = "\n")
}
missing_lines <- paste0("- `", missing_all$file, ".", missing_all$variable, "`: ",
                        missing_all$missing, "/", missing_all$total, " (", missing_all$percent, "%)")
burden_table <- fmt_table(burden_missing_phase,
                          c("group_label", "phase", "missing", "n", "percent"))
cortisol_table <- fmt_table(cortisol_missing_phase,
                            c("group_label", "phase", "missing", "n", "percent"))

burden_min <- min(burden$burden, na.rm = TRUE)
burden_max <- max(burden$burden, na.rm = TRUE)
cortisol_min <- min(cortisol$cortisol, na.rm = TRUE)
cortisol_max <- max(cortisol$cortisol, na.rm = TRUE)
cortisol_missing_y <- sum(is.na(cortisol$cortisol))
burden_missing_y <- sum(is.na(burden$burden))
main_group_missing_before <- sum(is.na(main$group_original))
main_group_recovered <- sum(!is.na(main$group))
time_moment_codes <- paste(observed_moments, collapse = ", ")

report <- c(
  "# MUSED data quality and conservative cleaning",
  "",
  "This report was generated by `clean_MUSED_data.R`. The original CSVs in `dataverse_files/` were not modified.",
  "",
  "## What was corrected in derived copies",
  "",
  "- Removed the exported row-index column only when it exactly matched 1..n.",
  "- Filled the blank `main.group` in the derived copy using each participant's burden-file group; the cortisol file was used as an independent cross-check.",
  "- Added `group_label`, a harmonized `group_code` in cortisol, and a `phase` column (`Pre`/`Post`).",
  "- Kept outcome and covariate missing values as `NA`. No outcomes were imputed, no rows were dropped, and no outliers were deleted.",
  "",
  "## Checks",
  "",
  paste0("- Main rows / participants: ", nrow(main), " / ", length(unique(main$id)), "; duplicate participant IDs: ", main_id_duplicates, "."),
  paste0("- Burden rows / participants: ", nrow(burden), " / ", length(unique(burden$id)), "; duplicate measurement keys: ", burden_key_duplicates, "."),
  paste0("- Cortisol rows / participants: ", nrow(cortisol), " / ", length(unique(cortisol$id)), "; duplicate measurement keys: ", cortisol_key_duplicates, "."),
  paste0("- Group mismatches between burden and cortisol for shared participants: ", group_disagreements, "."),
  paste0("- `main.group` missing before recovery: ", main_group_missing_before, "/", nrow(main_raw), "; mapped in derived file: ", main_group_recovered, "/", nrow(main), "."),
  paste0("- Burden phase/day inconsistencies: ", phase_day_errors, "."),
  paste0("- Burden observed range: ", burden_min, " to ", burden_max, "; confirm the published scale coding before interpreting endpoints."),
  paste0("- Cortisol observed range: ", signif(cortisol_min, 5), " to ", signif(cortisol_max, 5), "; non-positive observed values: ", sum(cortisol$cortisol <= 0, na.rm = TRUE), ". No value was removed as an outlier."),
  paste0("- Cortisol `time_moment` codes present: ", time_moment_codes, "; code 1 is absent in this CSV export. Confirm whether this is intentional in the study documentation; this script did not create rows for it."),
  paste0("- Within the exported cortisol codes (", time_moment_codes, "), ", grid_absent, " participant/day/moment keys are absent from the candidate grid. This is a missing-record diagnostic, not proof that all such slots were scheduled."),
  "",
  "## Missing outcomes by group and phase",
  "",
  paste0("- Burden missing outcomes: ", burden_missing_y, "/", nrow(burden), " (", round(100 * burden_missing_y / nrow(burden), 1), "%)."),
  burden_table,
  "",
  paste0("- Cortisol missing outcomes among recorded rows: ", cortisol_missing_y, "/", nrow(cortisol), " (", round(100 * cortisol_missing_y / nrow(cortisol), 1), "%)."),
  cortisol_table,
  "",
  "## Missingness by variable",
  "",
  missing_lines,
  "",
  "## How to use these files",
  "",
  "Use the `*_clean.csv` files for analysis. Keep `id` as the participant grouping variable. Keep `NA` as missing; mixed models can use observed outcome rows under their missing-data assumptions, but rows with missing covariates may also be omitted by the chosen model. Report the model's actual analysis sample size and run a sensitivity analysis for the stronger post-phase burden missingness.",
  "",
  "Before modeling cortisol, confirm the meaning of `time_moment` and `relativetime` and account for time of day. Do not interpret the burden value 101 or the absent cortisol code 1 as an error until the data dictionary confirms their intended coding."
)
writeLines(report, file.path(out_dir, "MUSED_data_quality_report.md"), useBytes = TRUE)

cat("Created 3 derived analysis CSVs and an audit report in Project/MUSED-Study-Dataset/derived/.\n")
cat("Raw files were left unchanged. Burden NA:", burden_missing_y,
    "; cortisol NA among stored rows:", cortisol_missing_y,
    "; group mismatches:", group_disagreements, ".\n")
