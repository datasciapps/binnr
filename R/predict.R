#' Predict for new samples
#'
#' Makes predictions from a fitted model for any samples whose omics data
#' (and covariates, if the model has them) you supply. The data are prepared
#' exactly as they were for fitting: scaled with the stored means and
#' standard deviations, and with missing values treated by the method the
#' model was fitted with (see `missing` in [bn_control()]).
#'
#' Predictions for the samples the model was fitted to look better than
#' predictions for new patients will be. To judge a model, predict for
#' samples it has not seen, or use [bn_cv()].
#'
#' @section Survival predictions:
#' A Cox model predicts each patient's risk *relative to other patients*,
#' not when the event will happen.
#' * `"linear_pred"` is the risk score (the log relative hazard). Higher
#'   means higher risk; only differences between patients mean anything. It
#'   is what a concordance index (C-index) is computed from:
#'   `survival::concordance(Surv(time, event) ~ score, reverse = TRUE)`, where
#'   `reverse = TRUE` says that a higher score should go with a shorter time.
#' * `"risk"` is `exp()` of the risk score: the hazard relative to a patient
#'   whose score is 0.
#' * `"survival"` is the predicted probability of being event-free at each
#'   time in `eval_time`. It combines the risk score with the baseline hazard
#'   estimated from the training samples (Breslow's estimator).
#'
#' @param object A fitted model from [bn_fit()], [bn_tune()].
#' @param new_data Omics data for the samples to predict, in the same form as
#'   used for fitting: a matrix, or a named list of matrices with the same
#'   layer names, and columns for the same genes. It is required, because
#'   models do not store the data they were fitted to. Missing values (`NA`)
#'   are allowed if the model was fitted with a `missing` method other than
#'   `"fail"`.
#' @param covariates For models with clinical covariates: a data frame
#'   containing them, one row per sample in the same order as `new_data`.
#' @param type What to predict:
#'   * classification: `"class"` (default; the most probable class) or
#'     `"prob"` (the probability of each class);
#'   * regression: `"numeric"` (on the original scale of the outcome);
#'   * survival: `"linear_pred"` (default), `"risk"` or `"survival"`; see
#'     "Survival predictions".
#' @param eval_time For `type = "survival"`: the times at which to give
#'   survival probabilities, in the units of the follow-up time.
#' @param ... Must be empty.
#' @return A tibble with one row per sample, in the order of `new_data`. Its
#'   columns follow the tidymodels naming: `.pred_class`; `.pred_<class>` for
#'   probabilities; `.pred`; `.pred_linear_pred`; `.pred_risk`; and for
#'   `type = "survival"` a list-column `.pred` holding, per sample, a tibble
#'   of `.eval_time` and `.pred_survival`.
#' @examplesIf torch::torch_is_installed() && requireNamespace("survival", quietly = TRUE)
#' sim <- bn_simulate(n = 200, seed = 1)
#' train <- 1:150
#' test <- 151:200
#' rows <- function(omics, i) lapply(omics, function(m) m[i, ])
#' fit <- bn_fit(survival::Surv(time, event) ~ age, data = sim$clinical[train, ],
#'               omics = rows(sim$omics, train), graph = sim$graph,
#'               control = bn_control(epochs = 30, seed = 1))
#' # risk scores for patients the model has not seen
#' p <- predict(fit, rows(sim$omics, test), covariates = sim$clinical[test, ])
#' head(p)
#' # how well do they order the patients? (0.5 = chance, 1 = perfect)
#' survival::concordance(survival::Surv(time, event) ~ p$.pred_linear_pred,
#'                       data = sim$clinical[test, ], reverse = TRUE)$concordance
#' # probability of being event-free at 2 and 5 years, first patient
#' predict(fit, rows(sim$omics, test), covariates = sim$clinical[test, ],
#'         type = "survival", eval_time = c(2, 5))$.pred[[1]]
#' @examplesIf binnr::tcga_cached("BRCA") && torch::torch_is_installed()
#' brca <- tcga_cohort("BRCA")
#' g <- pathway_graph(reactome_tcga$gene_sets, reactome_tcga$hierarchy)
#' ok <- which(!is.na(brca$clinical$stage))
#' train <- ok[1:600]
#' test <- ok[-(1:600)]
#' fit <- bn_fit(brca$omics$rna[train, ], brca$clinical$stage[train], graph = g,
#'               control = bn_control(epochs = 5, seed = 1))
#' predict(fit, brca$omics$rna[test, ])
#' predict(fit, brca$omics$rna[test, ], type = "prob")
#' @export
predict.bn_model <- function(object, new_data, covariates = NULL, type = NULL,
                             eval_time = NULL, ...) {
  rlang::check_dots_empty()
  if (missing(new_data)) {
    cli::cli_abort("{.arg new_data} is required; binnr models do not store training data.")
  }
  type <- type %||% switch(object$family,
    classification = "class", regression = "numeric", cox = "linear_pred")
  allowed <- switch(object$family,
    classification = c("class", "prob"),
    regression = "numeric",
    cox = c("linear_pred", "risk", "survival")
  )
  type <- rlang::arg_match0(type, allowed)
  out <- predict_raw(object, new_data, covariates)
  switch(type,
    class = {
      lv <- object$outcome$levels
      tibble::tibble(.pred_class = factor(lv[max.col(out, ties.method = "first")], levels = lv))
    },
    prob = {
      p <- exp(out - apply(out, 1, max))
      p <- p / rowSums(p)
      colnames(p) <- paste0(".pred_", object$outcome$levels)
      tibble::as_tibble(as.data.frame(p, check.names = FALSE))
    },
    numeric = tibble::tibble(.pred = out[, 1] * object$outcome$scale + object$outcome$center),
    linear_pred = tibble::tibble(.pred_linear_pred = out[, 1]),
    risk = tibble::tibble(.pred_risk = exp(out[, 1])),
    survival = {
      if (is.null(eval_time)) cli::cli_abort("{.arg eval_time} is required for {.code type = \"survival\"}.")
      bl <- object$baseline
      H0 <- stats::stepfun(bl$time, c(0, bl$cumhaz))(eval_time)
      rr <- exp(out[, 1] - bl$shift)
      tibble::tibble(.pred = lapply(rr, function(r) {
        tibble::tibble(.eval_time = eval_time, .pred_survival = exp(-H0 * r))
      }))
    }
  )
}

predict_raw <- function(object, new_data, covariates = NULL, module = NULL) {
  omics <- as_model_omics(new_data, object$network)
  inp <- input_matrix(omics, object$network, scaler = object$scaler,
                      missing = missing_method(object))
  X <- inp$x
  C <- new_covariates(object, covariates, nrow(X))
  if (any(inp$empty)) {
    cli::cli_warn(c(
      "{sum(inp$empty)} sample{?s} ha{?s/ve} no observed omics values.",
      i = "Their predictions do not rest on any omics measurement."
    ))
  }
  module <- module %||% rebuild_module(object)
  flt <- function(m) if (is.null(m)) NULL else torch::torch_tensor(m, dtype = torch::torch_float())
  torch::with_no_grad({
    out <- torch::as_array(module(flt(X), flt(C), flt(inp$obs)))
  })
  if (is.null(dim(out))) out <- matrix(out, ncol = 1)
  out
}

new_covariates <- function(object, covariates, n) {
  spec <- object$covariates
  if (is.null(spec) || is.null(spec$blueprint)) {
    if (!is.null(covariates)) {
      cli::cli_warn("This model has no covariates; {.arg covariates} is ignored.")
    }
    return(NULL)
  }
  if (is.null(covariates)) {
    cli::cli_abort("This model uses covariates ({.val {covariate_names(spec)}}); supply them via {.arg covariates}.",
                   call = rlang::caller_env(2))
  }
  C <- prepare_covariates(covariates, spec = spec)$x
  if (nrow(C) != n) {
    cli::cli_abort("{.arg covariates} has {nrow(C)} row{?s} but {.arg new_data} has {n}.",
                   call = rlang::caller_env(2))
  }
  C
}
