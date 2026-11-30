#' Choose settings by validation loss
#'
#' Fits [bn_fit()] once for every row of a table of candidate settings (the
#' `grid`) and returns the fit with the lowest validation loss.
#'
#' **What "validation loss" means here.** [bn_fit()] sets aside a fraction of
#' the samples it is given (`validation` in [bn_control()], 20% by default),
#' trains on the rest, and measures the loss on the samples set aside.
#' `bn_tune()` uses the same set-aside samples for every row of the grid, so
#' the rows are compared like for like, and picks the row with the smallest
#' loss.
#'
#' **The validation loss is not a performance estimate.** It was used to
#' choose when to stop training and which row to keep, so it is too
#' optimistic. To say how well the chosen model predicts, use data that
#' `bn_tune()` never saw: a separate test set, or [bn_cv()], which repeats the
#' tuning inside each cross-validation fold.
#'
#' With few samples (or few events, for survival outcomes) the validation loss
#' is noisy and a long grid will mostly pick up noise. Keep the grid short: a
#' handful of rows that differ in ways you care about.
#'
#' @param x,... The data and graph, exactly as you would pass them to
#'   [bn_fit()]: either `bn_tune(outcome ~ covariates, data = , omics = ,
#'   graph = , grid = )` or `bn_tune(x, y, graph = , covariates = , grid = )`.
#'   `arch` and `control` give the settings that the grid does not vary.
#' @param grid A data frame with one row per candidate, for example from
#'   [base::expand.grid()]. Each column is a setting to vary:
#'   * any argument of [bn_arch()] (`preset`, `hidden_dim`, `weights`,
#'     `readout`, `activation`, `dropout`, `gene_layer`);
#'   * `lr`, `weight_decay`, `l1` or `missing` from [bn_control()];
#'   * `max_level`, the number of pathway levels kept from the knowledge graph
#'     (see [bn_prune()]; `Inf` keeps them all).
#' @param verbose Print the validation loss of each row as it is fitted.
#' @return The best `bn_model`, with an extra element `tuning`: the grid with
#'   the validation loss, the number of epochs trained and the seconds taken
#'   for each row, and a column `selected` marking the row that was kept.
#' @seealso [bn_cv()] for an honest estimate of predictive performance.
#' @examplesIf torch::torch_is_installed()
#' sim <- bn_simulate(n = 150, seed = 1)
#' fit <- bn_tune(sim$omics$rna, sim$clinical$score, graph = sim$graph,
#'                grid = expand.grid(hidden_dim = c(1, 2), dropout = c(0, 0.2)),
#'                control = bn_control(epochs = 20, seed = 1))
#' fit$tuning
#' @export
bn_tune <- function(x, ..., grid, verbose = FALSE) {
  args <- list(...)
  if (missing(grid)) cli::cli_abort("{.arg grid} is required.")
  if (!is.data.frame(grid) || nrow(grid) == 0) {
    cli::cli_abort("{.arg grid} must be a data frame with at least one row.")
  }
  if (is.null(args$graph)) cli::cli_abort("{.arg graph} must be supplied by name.")
  graph <- args$graph
  check_graph(graph)
  arch <- args$arch %||% bn_arch()
  control <- args$control %||% bn_control()
  check_settings(arch, control)
  arch_args <- c("preset", "hidden_dim", "weights", "readout", "activation", "dropout", "gene_layer")
  ctrl_args <- c("lr", "weight_decay", "l1", "missing")
  unknown <- setdiff(names(grid), c(arch_args, ctrl_args, "max_level"))
  if (length(unknown)) {
    cli::cli_abort("Unknown grid column{?s} {.val {unknown}}.")
  }
  if (control$validation <= 0) {
    cli::cli_abort(c(
      "{.fn bn_tune} compares settings by validation loss, so it needs a validation set.",
      i = "Use {.code bn_control(validation = 0.2)} or similar."
    ))
  }
  # One seed for every row, so that all rows are judged on the same held-out
  # samples and start from the same random numbers
  control$seed <- control$seed %||% sample.int(.Machine$integer.max, 1L)
  control$verbose <- FALSE
  # expand.grid() turns text into factors
  grid[] <- lapply(grid, function(col) if (is.factor(col)) as.character(col) else col)

  best <- NULL
  results <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    row <- lapply(as.list(grid[i, , drop = FALSE]), function(v) v[[1]])
    a <- unclass(arch)
    if (!is.null(row$preset)) a <- unclass(bn_arch(row$preset))
    a[intersect(names(row), arch_args)] <- row[intersect(names(row), arch_args)]
    a <- do.call(bn_arch, a[!vapply(a, is.null, logical(1))])
    ctrl <- control
    ctrl[intersect(names(row), ctrl_args)] <- row[intersect(names(row), ctrl_args)]
    ctrl <- do.call(bn_control, unclass(ctrl)[!vapply(unclass(ctrl), is.null, logical(1))])
    g <- if (!is.null(row$max_level) && is.finite(row$max_level)) {
      bn_prune(graph, max_level = row$max_level)
    } else {
      graph
    }
    t0 <- Sys.time()
    fit <- suppressMessages(call_bn_fit(x, utils::modifyList(args, list(graph = g, arch = a, control = ctrl))))
    results[[i]] <- tibble::tibble(
      validation_loss = fit$best_loss, epochs = nrow(fit$history),
      seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))
    )
    if (verbose) {
      cli::cli_inform("Row {i} of {nrow(grid)}: validation loss {signif(fit$best_loss, 4)}")
    }
    if (is.null(best) || isTRUE(fit$best_loss < best$best_loss)) {
      best <- fit
      best_row <- i
    }
  }
  tuning <- tibble::as_tibble(cbind(grid, do.call(rbind, results)))
  tuning$selected <- seq_len(nrow(tuning)) == best_row
  best$tuning <- tuning
  best$call <- sys.call()
  best
}

# Call bn_fit(x, <args>) without writing the data into the recorded call
call_bn_fit <- function(x, args) {
  vals <- c(list(x), args)
  syms <- paste0(".arg", seq_along(vals))
  env <- list2env(stats::setNames(vals, syms), parent = environment())
  nms <- names(vals) %||% rep("", length(vals))
  eval(as.call(c(list(quote(bn_fit)), stats::setNames(lapply(syms, as.name), nms))), env)
}

#' Cross-validated predictions and performance
#'
#' Answers "how well would this model predict for new patients?" using only
#' the data you have. The samples are split into `folds` groups. Each group
#' in turn is put aside as a test set, the model is fitted on the remaining
#' samples, and predictions are made for the group put aside. Every sample is
#' therefore predicted exactly once, by a model that never saw it.
#'
#' Everything that learns from data happens inside each fold, on the training
#' part only: scaling, the handling of missing values, early stopping and,
#' if you give a `grid`, the choice of settings by [bn_tune()]. That is what
#' makes the result an honest estimate (this arrangement is called *nested*
#' cross-validation when a grid is used).
#'
#' The performance measures are:
#' * survival outcomes: the concordance index (C-index), the probability that
#'   of two patients the one predicted to be at higher risk has the event
#'   first; 0.5 is chance and 1 is perfect;
#' * classification: accuracy, and for two classes the area under the ROC
#'   curve (AUC);
#' * numeric outcomes: root mean squared error and R squared.
#'
#' Printing the result shows the mean over folds with a 95% interval. Folds
#' share most of their training samples, so their results are not
#' independent; the interval uses the correction of Nadeau and Bengio (2003)
#' for this and should still be read as approximate.
#'
#' The formula method of [bn_fit()] is supported with a data frame as `data`
#' (not a `MultiAssayExperiment`; convert it with [mae_to_omics()] first).
#' Samples with a missing outcome or covariate are left out with a message.
#'
#' @param x,... The data and graph, exactly as you would pass them to
#'   [bn_fit()]: either `bn_cv(outcome ~ covariates, data = , omics = ,
#'   graph = )` or `bn_cv(x, y, graph = , covariates = )`. `arch` and
#'   `control` may be given too, and apply to every fit.
#' @param folds Number of groups to split the samples into (5 or 10 are
#'   usual). Groups are balanced by class, or by event status for survival
#'   outcomes.
#' @param grid Optional table of candidate settings. If given, [bn_tune()]
#'   chooses among them separately within each fold.
#' @param seed Seed for the split into folds and for the fits.
#' @param verbose Print progress.
#' @return An object of class `bn_cv`, a list with
#'   * `predictions`: one row per sample with its `row` number in the data,
#'     its `fold`, the observed outcome and the prediction made for it;
#'   * `metrics`: one row per fold;
#'   * `tuning`: the settings chosen in each fold (if `grid` was given);
#'   * `seed` and `folds`.
#' @references Nadeau, C. and Bengio, Y. (2003). Inference for the
#'   generalization error. *Machine Learning* 52, 239-281.
#' @examplesIf torch::torch_is_installed() && requireNamespace("survival", quietly = TRUE)
#' sim <- bn_simulate(n = 150, seed = 1)
#' cv <- bn_cv(survival::Surv(time, event) ~ age, data = sim$clinical,
#'             omics = sim$omics, graph = sim$graph, folds = 3, seed = 1,
#'             control = bn_control(epochs = 20))
#' cv
#' @export
bn_cv <- function(x, ..., folds = 5, grid = NULL, seed = NULL, verbose = FALSE) {
  args <- list(...)
  if (is.null(args$graph)) cli::cli_abort("{.arg graph} must be supplied by name.")
  is_formula <- inherits(x, "formula")
  take <- function(obj, i) {
    if (is.null(obj)) return(NULL)
    if (inherits(obj, "Surv")) return(obj[i])
    if (is.list(obj) && !is.data.frame(obj)) return(lapply(obj, function(m) m[i, , drop = FALSE]))
    if (is.matrix(obj) || is.data.frame(obj)) return(obj[i, , drop = FALSE])
    obj[i]
  }
  if (is_formula) {
    if (inherits(args$data, "MultiAssayExperiment")) {
      cli::cli_abort("Convert the {.cls MultiAssayExperiment} with {.fn mae_to_omics} first.")
    }
    if (is.null(args$data) || is.null(args$omics)) {
      cli::cli_abort("{.arg data} and {.arg omics} must be supplied by name.")
    }
    args$data <- as.data.frame(args$data)
    mf <- stats::model.frame(x, data = args$data, na.action = stats::na.pass)
    ok <- stats::complete.cases(mf[, -1, drop = FALSE]) & !is_na_outcome(stats::model.response(mf))
    if (!all(ok)) {
      cli::cli_inform("Leaving out {sum(!ok)} sample{?s} with a missing outcome or covariate.")
    }
    keep <- which(ok)
    truth <- stats::model.response(mf)[keep]
    row_args <- c("data", "omics")
  } else {
    if (is.null(names(args))) names(args) <- rep("", length(args))
    if (!"y" %in% names(args) && length(args) && names(args)[1] == "") names(args)[1] <- "y"
    if (is.null(args$y)) cli::cli_abort("The outcome {.arg y} is missing.")
    truth <- args$y
    keep <- seq_len(NROW(truth))
    row_args <- c("y", "covariates")
  }
  n <- length(keep)
  if (!is.numeric(folds) || folds < 2 || folds > n) {
    cli::cli_abort("{.arg folds} must be a number between 2 and the number of samples.")
  }
  seed <- seed %||% sample.int(.Machine$integer.max %/% 2L, 1L)
  strata <- if (inherits(truth, "Surv")) {
    as.matrix(truth)[, "status"]
  } else if (is.numeric(truth)) {
    rep(1L, n)
  } else {
    as.character(truth)
  }
  fold_id <- withr::with_seed(seed, {
    id <- integer(n)
    for (s in split(seq_len(n), strata)) id[s] <- sample(rep_len(seq_len(folds), length(s)))
    id
  })
  control <- args$control %||% bn_control()

  preds <- vector("list", folds)
  tuning <- vector("list", folds)
  for (f in seq_len(folds)) {
    tr <- keep[fold_id != f]
    te <- keep[fold_id == f]
    a <- args
    a[row_args] <- lapply(args[row_args], take, i = tr)
    control$seed <- seed + f
    a$control <- control
    fit <- suppressMessages(
      if (is.null(grid)) call_bn_fit(if (is_formula) x else take(x, tr), a)
      else do.call(bn_tune, c(list(if (is_formula) x else take(x, tr)), a, list(grid = grid)))
    )
    if (!is.null(fit$tuning)) tuning[[f]] <- cbind(fold = f, fit$tuning[fit$tuning$selected, ])
    new_omics <- take(if (is_formula) args$omics else x, te)
    new_cov <- take(if (is_formula) args$data else args$covariates, te)
    type <- switch(fit$family, cox = "linear_pred", classification = "prob", regression = "numeric")
    p <- stats::predict(fit, new_omics, covariates = if (fit$n_cov > 0) new_cov, type = type)
    if (fit$family == "classification") {
      p$.pred_class <- factor(fit$outcome$levels[max.col(as.matrix(p), ties.method = "first")],
                              levels = fit$outcome$levels)
    }
    preds[[f]] <- cbind(tibble::tibble(row = te, fold = f), p)
    if (verbose) cli::cli_inform("Fold {f} of {folds} done.")
  }
  predictions <- do.call(rbind, preds)
  predictions <- predictions[order(predictions$row), ]
  obs <- truth[match(predictions$row, keep)]
  if (inherits(obs, "Surv")) {
    predictions$time <- as.matrix(obs)[, "time"]
    predictions$event <- as.matrix(obs)[, "status"]
  } else {
    predictions$truth <- obs
  }
  predictions <- tibble::as_tibble(predictions)
  metrics <- do.call(rbind, lapply(seq_len(folds), function(f) {
    cbind(fold = f, n = sum(predictions$fold == f), fold_metrics(predictions[predictions$fold == f, ]))
  }))
  structure(list(
    predictions = predictions,
    metrics = tibble::as_tibble(metrics),
    tuning = if (!is.null(grid)) tibble::as_tibble(do.call(rbind, tuning)),
    seed = seed, folds = folds, n = n
  ), class = "bn_cv")
}

# Performance of one fold's predictions
fold_metrics <- function(p) {
  if ("time" %in% names(p)) {
    rlang::check_installed("survival")
    cc <- survival::concordance(survival::Surv(p$time, p$event) ~ p$.pred_linear_pred, reverse = TRUE)
    return(data.frame(c_index = unname(cc$concordance)))
  }
  if (is.numeric(p$truth)) {
    err <- p$truth - p$.pred
    return(data.frame(rmse = sqrt(mean(err^2)),
                      r_squared = 1 - sum(err^2) / sum((p$truth - mean(p$truth))^2)))
  }
  truth <- factor(p$truth, levels = levels(p$.pred_class))
  out <- data.frame(accuracy = mean(p$.pred_class == truth))
  if (nlevels(truth) == 2L) {
    # AUC as the probability that a case of the second class scores higher
    score <- p[[paste0(".pred_", levels(truth)[2])]]
    pos <- truth == levels(truth)[2]
    r <- rank(score)
    out$auc <- (sum(r[pos]) - sum(pos) * (sum(pos) + 1) / 2) / (sum(pos) * sum(!pos))
  }
  out
}

#' @export
summary.bn_cv <- function(object, ...) {
  m <- object$metrics
  k <- nrow(m)
  # Nadeau and Bengio's correction: folds overlap in their training samples
  inflate <- 1 / k + 1 / (k - 1)
  cols <- setdiff(names(m), c("fold", "n"))
  half <- vapply(cols, function(cn) stats::qt(0.975, k - 1) * sqrt(inflate * stats::var(m[[cn]])), numeric(1))
  centre <- vapply(cols, function(cn) mean(m[[cn]]), numeric(1))
  # proportions cannot leave [0, 1]; an error cannot be negative
  bounded <- cols %in% c("c_index", "accuracy", "auc")
  tibble::tibble(
    metric = cols,
    mean = unname(centre),
    lower = unname(ifelse(bounded | cols == "rmse", pmax(centre - half, 0), centre - half)),
    upper = unname(ifelse(bounded | cols == "r_squared", pmin(centre + half, 1), centre + half))
  )
}

#' @export
print.bn_cv <- function(x, ...) {
  cat_line("<bn_cv> {x$folds}-fold cross-validation of {x$n} sample{?s} (seed {x$seed})")
  s <- summary(x)
  for (i in seq_len(nrow(s))) {
    cat_line("* {s$metric[i]}: {signif(s$mean[i], 3)} (95% interval {signif(s$lower[i], 3)} to {signif(s$upper[i], 3)}, approximate)")
  }
  if (!is.null(x$tuning)) cat_line("* settings were chosen within each fold; see {.code $tuning}")
  invisible(x)
}
