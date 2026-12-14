# Shared functions for mused_modeling_20261213_v1_en.qmd.
# This file intentionally contains helpers only; it does not modify source data.

design <- function(data) {
  data$id <- factor(data$id)
  arm_chr <- as.character(data$arm)
  arm_chr[arm_chr == "0"] <- "KG"
  arm_chr[arm_chr == "1"] <- "IG"
  data$arm <- factor(arm_chr, levels = c("KG", "IG"))

  post_chr <- tolower(trimws(as.character(data$post)))
  data$post <- as.integer(post_chr %in% c("post", "true", "1"))
  data$time_day <- as.integer(data$time_day)
  data$time_moment <- as.integer(data$time_moment)
  data$day <- factor(ifelse(data$time_day %in% c(2L, 4L), "Day 2", "Day 1"),
                     levels = c("Day 1", "Day 2"))
  data$visit <- factor(data$time_moment)
  data$day_id <- interaction(data$id, data$time_day, drop = TRUE, lex.order = TRUE)
  data
}

with_slope <- function(formula) {
  formula_text <- paste(deparse(formula), collapse = "")
  old_term <- "\\(1\\s*\\|\\s*id\\)"
  if (!grepl(old_term, formula_text)) {
    stop("Công thức phải có random intercept (1 | id) trước khi thêm random slope.")
  }
  stats::as.formula(
    gsub(old_term, "(1 + post | id)", formula_text),
    env = environment(formula)
  )
}

gamma_fit <- function(formula, data) {
  glmmTMB::glmmTMB(
    formula, data = data,
    family = stats::Gamma(link = "log"),
    na.action = stats::na.fail
  )
}

normal_fit <- function(formula, data) {
  lme4::lmer(
    formula, data = data, REML = FALSE,
    control = lme4::lmerControl(
      optimizer = "bobyqa", optCtrl = list(maxfun = 200000)
    ),
    na.action = stats::na.fail
  )
}

get_random_variances <- function(model) {
  vc <- if (inherits(model, "merMod")) {
    lme4::VarCorr(model)
  } else {
    glmmTMB::VarCorr(model)$cond
  }
  vc
}

is_singular_model <- function(model, tol = 1e-4) {
  if (inherits(model, "merMod")) return(lme4::isSingular(model, tol = tol))
  vc <- get_random_variances(model)
  any(vapply(vc, function(m) {
    ev <- tryCatch(eigen(as.matrix(m), symmetric = TRUE, only.values = TRUE)$values,
                       error = function(e) NA_real_)
    any(!is.finite(ev)) || min(ev) <= tol^2
  }, logical(1)))
}

metrics <- function(...) {
  models <- list(...)
  if (!length(models)) stop("Cần truyền ít nhất một mô hình vào metrics().")
  if (is.null(names(models)) || any(!nzchar(names(models)))) {
    names(models) <- paste0("Model", seq_along(models))
  }
  rows <- lapply(names(models), function(nm) {
    model <- models[[nm]]
    data.frame(
      Model = nm,
      N = stats::nobs(model),
      logLik = as.numeric(stats::logLik(model)),
      AIC = stats::AIC(model),
      BIC = stats::BIC(model),
      Boundary = if (is_singular_model(model)) "Có" else "Không",
      check.names = FALSE
    )
  })
  do.call(rbind, rows)
}

lrt <- function(null_model, alternative_model) {
  if (stats::nobs(null_model) != stats::nobs(alternative_model)) {
    stop("Likelihood-ratio test cần hai mô hình fit trên cùng số dòng.")
  }
  loglik_value <- function(model) {
    value <- tryCatch(as.numeric(stats::logLik(model)), error = function(e) NA_real_)
    if (!is.finite(value) && inherits(model, "glmmTMB") &&
        is.finite(model$fit$objective)) {
      value <- -model$fit$objective
    }
    value
  }
  ll0 <- loglik_value(null_model)
  ll1 <- loglik_value(alternative_model)
  if (!is.finite(ll0) || !is.finite(ll1)) stop("Không lấy được log-likelihood hữu hạn cho LRT.")
  max(0, 2 * (ll1 - ll0))
}

wald <- function(model, terms, labels = terms, multiplier = 100) {
  beta <- if (inherits(model, "glmmTMB")) {
    glmmTMB::fixef(model)$cond
  } else {
    lme4::fixef(model)
  }
  covariance <- if (inherits(model, "glmmTMB")) {
    as.matrix(stats::vcov(model)$cond)
  } else {
    as.matrix(stats::vcov(model))
  }
  response <- all.vars(stats::formula(model)[[2]])[1]
  use_ratio <- identical(response, "cortisol")
  if (length(labels) != length(terms)) stop("labels và terms phải có cùng độ dài.")

  rows <- lapply(seq_along(terms), function(i) {
    term <- terms[[i]]
    if (!term %in% names(beta)) stop("Không tìm thấy hệ số trong mô hình: ", term)
    if (!term %in% rownames(covariance) || !term %in% colnames(covariance)) {
      stop("Không tìm thấy hệ số trong ma trận covariance: ", term)
    }
    estimate <- unname(beta[[term]])
    se <- sqrt(covariance[term, term])
    z <- estimate / se
    p <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
    lower <- estimate - stats::qnorm(.975) * se
    upper <- estimate + stats::qnorm(.975) * se

    if (use_ratio) {
      estimate <- exp(estimate)
      lower <- exp(lower)
      upper <- exp(upper)
    } else {
      estimate <- estimate * multiplier
      lower <- lower * multiplier
      upper <- upper * multiplier
    }
    data.frame(label = labels[[i]], Estimate = estimate, Low = lower,
               High = upper, Z = z, p = p, check.names = FALSE)
  })
  result <- do.call(rbind, rows)
  result$Holm <- stats::p.adjust(result$p, method = "holm")
  result
}

converged <- function(model) {
  if (inherits(model, "merMod")) {
    code <- model@optinfo$conv$opt
    messages <- unlist(model@optinfo$conv$lme4$messages, use.names = FALSE)
    # lme4 reports a singular boundary as a message even when optimization
    # converged; boundary status is checked separately by is_singular_model().
    messages <- messages[!grepl("boundary \\(singular\\) fit", messages,
                                ignore.case = TRUE)]
    optimizer_ok <- is.null(code) || all(is.finite(code) & code == 0)
    return(optimizer_ok && length(messages) == 0L)
  }
  isTRUE(model$fit$convergence == 0) && isTRUE(model$sdr$pdHess)
}

random <- function(model) {
  vc <- get_random_variances(model)
  if (!"id" %in% names(vc)) stop("Không tìm thấy participant random effects.")
  id_vc <- as.matrix(vc[["id"]])
  sd0 <- sqrt(id_vc[1, 1])
  sdpost <- if (nrow(id_vc) >= 2L) sqrt(id_vc[2, 2]) else NA_real_
  rho <- if (nrow(id_vc) >= 2L && sd0 > 0 && sdpost > 0) {
    id_vc[1, 2] / (sd0 * sdpost)
  } else {
    NA_real_
  }
  c(SD0 = sd0, SDpost = sdpost, rho = rho)
}

tab <- function(data, digits = 3, ...) {
  knitr::kable(data, digits = digits, ...)
}

facet_id <- function(data, x, y, xlab, ylab) {
  x_q <- rlang::new_quosure(substitute(x), env = parent.frame())
  y_q <- rlang::new_quosure(substitute(y), env = parent.frame())
  plot_data <- data
  plot_data$.phase <- factor(ifelse(plot_data$post == 1, "Post", "Pre"),
                             levels = c("Pre", "Post"))
  line_data <- plot_data |>
    dplyr::group_by(id, time_day, post) |>
    dplyr::filter(dplyr::n() >= 2L) |>
    dplyr::ungroup()

  ggplot2::ggplot(plot_data, ggplot2::aes(
    x = !!x_q, y = !!y_q, colour = .phase,
    group = interaction(id, time_day, post)
  )) +
    ggplot2::geom_line(data = line_data, alpha = .65, na.rm = TRUE) +
    ggplot2::geom_point(size = .55, alpha = .8, na.rm = TRUE) +
    ggplot2::facet_wrap(~id, scales = "free_x") +
    ggplot2::labs(x = xlab, y = ylab, colour = NULL) +
    ggplot2::theme_minimal(base_size = 8) +
    ggplot2::theme(legend.position = "top", strip.text = ggplot2::element_text(size = 6))
}

read_draws <- function(i) {
  file <- sources[[i]]
  path <- if (file.exists(file)) file else file.path(qmd_dir, file)
  if (!file.exists(path)) {
    stop(
      "Thiếu kết quả bootstrap: ", file,
      ". Các CSV bootstrap không nằm trong workspace hiện tại; cần khôi phục hoặc tạo lại trước khi render report."
    )
  }
  utils::read.csv(path, stringsAsFactors = FALSE)
}

fit_boot_model <- function(template, data, retry = FALSE) {
  model_formula <- stats::formula(template)
  if (inherits(template, "glmmTMB")) {
    control <- if (retry) {
      glmmTMB::glmmTMBControl(optCtrl = list(iter.max = 10000, eval.max = 10000))
    } else {
      glmmTMB::glmmTMBControl()
    }
    glmmTMB::glmmTMB(
      model_formula, data = data,
      family = stats::Gamma(link = "log"),
      control = control,
      na.action = stats::na.fail
    )
  } else {
    maxfun <- if (retry) 500000 else 200000
    lme4::lmer(
      model_formula, data = data, REML = FALSE,
      control = lme4::lmerControl(
        optimizer = "bobyqa", optCtrl = list(maxfun = maxfun)
      ),
      na.action = stats::na.fail
    )
  }
}

bootstrap_fit_usable <- function(model) {
  if (is.null(model)) return(FALSE)
  if (inherits(model, "glmmTMB")) {
    ll <- tryCatch(as.numeric(stats::logLik(model)), error = function(e) NA_real_)
    if (!is.finite(ll) && is.finite(model$fit$objective)) ll <- -model$fit$objective
    near_boundary <- is_singular_model(model, tol = 1e-3)
    optimizer_code <- model$fit$convergence
    optimizer_ok <- isTRUE(optimizer_code == 0) ||
      (isTRUE(optimizer_code == 1) && near_boundary)
    # A finite boundary solution can have a non-positive-definite Hessian.
    # Retain it only when the optimizer reports a boundary-type stop.
    return(optimizer_ok && is.finite(ll) &&
             (isTRUE(model$sdr$pdHess) || near_boundary))
  }
  converged(model)
}

bootstrap_boundary <- function(model) {
  if (inherits(model, "glmmTMB")) {
    is_singular_model(model, tol = 1e-3)
  } else {
    lme4::isSingular(model, tol = 1e-4)
  }
}

fit_boot_model_safely <- function(template, data) {
  first <- tryCatch(
    suppressWarnings(suppressMessages(fit_boot_model(template, data, retry = FALSE))),
    error = function(e) NULL
  )
  if (bootstrap_fit_usable(first)) {
    return(list(model = first, retry = 0L, ok = TRUE))
  }
  second <- tryCatch(
    suppressWarnings(suppressMessages(fit_boot_model(template, data, retry = TRUE))),
    error = function(e) NULL
  )
  chosen <- if (!is.null(second)) second else first
  list(model = chosen, retry = 1L,
       ok = bootstrap_fit_usable(chosen))
}

parametric_slope_bootstrap <- function(null_model, alternative_model, data,
                                       response, B = 999L, seed = 2718L,
                                       file, force = FALSE) {
  B <- as.integer(B)
  if (length(B) != 1L || is.na(B) || B < 1L) stop("B phải là số nguyên dương.")
  required <- c("T", "s0", "s2", "retry")
  if (file.exists(file) && !force) {
    cached <- tryCatch(utils::read.csv(file, stringsAsFactors = FALSE),
                       error = function(e) NULL)
    if (!is.null(cached) && all(required %in% names(cached)) && nrow(cached) >= B) {
      return(utils::head(cached, B))
    }
  }

  observed <- lrt(null_model, alternative_model)
  completed <- data.frame(
    replicate = integer(), T = numeric(), s0 = logical(), s2 = logical(),
    retry = integer(), ok = logical()
  )
  if (file.exists(file) && !force) {
    partial <- tryCatch(utils::read.csv(file, stringsAsFactors = FALSE),
                        error = function(e) NULL)
    if (!is.null(partial) && all(c("replicate", required) %in% names(partial))) {
      completed <- partial
      if (!"ok" %in% names(completed)) completed$ok <- is.finite(completed$T)
    }
  }
  done <- unique(completed$replicate)
  missing_replicates <- setdiff(seq_len(B), done)
  if (length(missing_replicates)) {
    message("Bootstrap ", basename(file), ": continuing ", length(missing_replicates),
            " of ", B, " replicates.")
  }

  for (b in missing_replicates) {
    set.seed(seed + b)
    simulated <- tryCatch({
      if (inherits(null_model, "merMod")) {
        stats::simulate(null_model, nsim = 1, use.u = FALSE)[[1]]
      } else {
        as.numeric(stats::simulate(null_model, nsim = 1)[[1]])
      }
    }, error = function(e) NULL)

    if (is.null(simulated) || length(simulated) != nrow(data)) {
      row <- data.frame(replicate = b, T = NA_real_, s0 = NA, s2 = NA,
                        retry = 0L, ok = FALSE)
    } else {
      simulated_data <- data
      simulated_data[[response]] <- as.numeric(simulated)
      null_fit <- fit_boot_model_safely(null_model, simulated_data)
      alt_fit <- fit_boot_model_safely(alternative_model, simulated_data)
      valid <- null_fit$ok && alt_fit$ok
      statistic <- if (valid) lrt(null_fit$model, alt_fit$model) else NA_real_
      row <- data.frame(
        replicate = b, T = statistic,
        s0 = if (valid) bootstrap_boundary(null_fit$model) else NA,
        s2 = if (valid) bootstrap_boundary(alt_fit$model) else NA,
        retry = null_fit$retry + alt_fit$retry,
        ok = valid
      )
    }
    completed <- rbind(completed, row)
    if (b %% 25L == 0L || b == B) {
      completed <- completed[order(completed$replicate), , drop = FALSE]
      utils::write.csv(completed, file, row.names = FALSE)
      message("Bootstrap ", basename(file), ": ", b, "/", B,
              " (", sum(completed$ok, na.rm = TRUE), " converged)")
    }
  }
  completed <- completed[order(completed$replicate), , drop = FALSE]
  utils::write.csv(completed, file, row.names = FALSE)
  completed
}

summarise_boot <- function(i) {
  draws_i <- draws[[i]]
  if (!"T" %in% names(draws_i)) stop("Bootstrap CSV cần có cột T: ", sources[[i]])
  base_col <- intersect(c("s0", "s1", "base_boundary"), names(draws_i))[1]
  slope_col <- intersect(c("s2", "slope_boundary"), names(draws_i))[1]
  model_pair <- models[[i]]
  observed <- lrt(model_pair[[1]], model_pair[[2]])
  valid <- is.finite(draws_i$T)
  if ("ok" %in% names(draws_i)) {
    valid <- valid & !is.na(draws_i$ok) & as.logical(draws_i$ok)
  }
  if (!any(valid)) stop("Không có bootstrap replicate hội tụ cho mô hình ", names(models)[[i]])
  p_boot <- (1 + sum(draws_i$T[valid] >= observed)) / (1 + sum(valid))
  data.frame(
    Model = names(models)[[i]], T = observed,
    Max = max(draws_i$T[valid], na.rm = TRUE),
    Base = if (!is.na(base_col)) sum(as.logical(draws_i[[base_col]]), na.rm = TRUE) else NA_integer_,
    Slope = if (!is.na(slope_col)) sum(as.logical(draws_i[[slope_col]]), na.rm = TRUE) else NA_integer_,
    Successful = sum(valid), Failed = sum(!valid), p = p_boot
  )
}
