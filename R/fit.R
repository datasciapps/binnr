#' Fit a biologically informed neural network
#'
#' Fits a model that predicts an outcome (a class, a number or a survival
#' time) from omics measurements, using a pathway graph to decide which
#' measurements are combined with which.
#'
#' @section What the model is:
#' An ordinary neural network connects every input to every hidden unit, so
#' its hidden units have no meaning. A biologically informed neural network
#' (BINN) has one unit per gene and per pathway and only the connections that
#' the pathway graph allows: a measurement feeds its gene, a gene feeds the
#' pathways it belongs to, and a pathway feeds the larger pathways that
#' contain it. The prediction is a weighted sum of the top-level pathways,
#' plus any clinical covariates. Every unit can therefore be named, and
#' [node_importance()] can say which genes and pathways a prediction leans
#' on. [bn_arch()] explains the computation and the settings that vary it.
#'
#' @section What you need:
#' * **Omics data**: one numeric matrix per omics layer, with one row per
#'   sample and one column per gene, the columns named by gene identifier.
#'   Give a single matrix, or a named list such as
#'   `list(rna = rna_matrix, protein = protein_matrix)`. All matrices must
#'   have the same samples in the same order. Missing values are allowed (see
#'   below).
#' * **A pathway graph** (a [bn_graph]) using the same gene identifiers as
#'   the column names: [reactome_graph()] downloads Reactome, and
#'   [pathway_graph()] builds one from any gene sets. Features whose gene is
#'   not in the graph cannot be used and are dropped, with a message saying
#'   how many were kept.
#' * **An outcome**, which decides the kind of model:
#'   - a factor (or text, or `TRUE`/`FALSE`): classification;
#'   - a number: regression;
#'   - a [survival::Surv()] object (follow-up time and event indicator): a
#'     Cox proportional hazards model for right-censored survival times.
#' * Optionally, **clinical covariates** such as age or sex. They do not pass
#'   through the pathway graph: they are added to the final weighted sum
#'   alongside the pathways (sometimes called late fusion).
#'
#' @section Two ways to call it:
#' The **formula method** is the usual one. Write the outcome on the left of
#' `~` and the clinical covariates on the right (`~ 1` for none); `data` is a
#' data frame holding those variables and `omics` the omics matrices:
#'
#' ```
#' bn_fit(Surv(time, event) ~ age + sex, data = clinical, omics = omics, graph = g)
#' ```
#'
#' Rows of `data` and of the omics matrices are matched **by position**, so
#' they must list the same samples in the same order; if both have row names,
#' these are checked. Samples with a missing outcome or covariate are dropped
#' with a message. `data` may also be a `MultiAssayExperiment`, from which the
#' omics layers and clinical data are taken (see [mae_to_omics()]).
#'
#' The **default method** takes the pieces separately:
#' `bn_fit(x = omics, y = outcome, graph = g, covariates = clinical[c("age", "sex")])`.
#'
#' @section Missing omics values:
#' `NA`s in the omics matrices are allowed, including a sample that lacks a
#' whole layer (a row of `NA`). By default no value is estimated for them;
#' `missing` in [bn_control()] explains what is done and the alternatives.
#' Two cases cannot be used: a feature with no observed value is dropped with
#' a message, and a sample with no observed omics value at all is dropped by
#' the formula method and is an error in the default method.
#'
#' @section After fitting:
#' Print the model for a summary and `plot()` it to see how training went.
#' [predict()][predict.bn_model()] makes predictions for new samples,
#' [node_importance()] ranks genes and pathways, and [node_activations()]
#' returns a score per pathway and sample. A fit on all your samples cannot
#' tell you how well the model predicts; use [bn_cv()] for that, and
#' [bn_tune()] to choose between settings. `vignette("survival-workflow")`
#' walks through a complete analysis.
#'
#' @param x A formula (formula method), or the omics data (default method):
#'   a numeric matrix or data frame with samples in rows and genes in columns,
#'   or a named list of such matrices, one per omics layer.
#' @param y The outcome (default method): a factor, a numeric vector or a
#'   `Surv` object.
#' @param graph The pathway graph, a [bn_graph]. Genes that were not measured
#'   are removed from it automatically.
#' @param covariates Optional data frame of clinical covariates (default
#'   method), one row per sample.
#' @param data A data frame (or `MultiAssayExperiment`) holding the outcome
#'   and covariates named in the formula.
#' @param omics The omics data (formula method), in the same form as `x`.
#' @param assays When `data` is a `MultiAssayExperiment`: which of its
#'   experiments to use.
#' @param arch The shape of the network; see [bn_arch()].
#' @param control How it is trained, and what happens to missing values; see
#'   [bn_control()].
#' @param ... Must be empty.
#'
#' @return A fitted model of class `bn_model`. Useful elements include
#'   `history` (the loss after every epoch), `seed` (the seed used),
#'   `validation_rows` (which samples were held out for early stopping),
#'   `prop_missing` (the share of missing values per omics layer) and
#'   `graph_source` (where the graph came from, if known). The model does not
#'   store your data, and can be saved with [saveRDS()].
#' @seealso [bn_arch()], [bn_control()], [predict.bn_model()], [bn_tune()],
#'   [bn_cv()], [node_importance()]
#' @examplesIf torch::torch_is_installed() && requireNamespace("survival", quietly = TRUE)
#' # A made-up cohort: two omics layers (one with missing values), clinical
#' # data and a small pathway graph
#' sim <- bn_simulate(n = 150, seed = 1)
#'
#' # Survival from both layers, adjusting for age and sex
#' fit <- bn_fit(survival::Surv(time, event) ~ age + sex, data = sim$clinical,
#'               omics = sim$omics, graph = sim$graph,
#'               control = bn_control(epochs = 30, seed = 1))
#' fit
#' head(predict(fit, sim$omics, covariates = sim$clinical))
#'
#' # The same pieces given separately, for a two-class outcome
#' fit2 <- bn_fit(sim$omics$rna, sim$clinical$group, graph = sim$graph,
#'                control = bn_control(epochs = 30, seed = 1))
#'
#' @examplesIf binnr::tcga_cached("BRCA") && torch::torch_is_installed()
#' # Real data: TCGA breast cancer (downloaded once by tcga_cohort())
#' brca <- tcga_cohort("BRCA")
#' g <- pathway_graph(reactome_tcga$gene_sets, reactome_tcga$hierarchy,
#'                    labels = reactome_tcga$pathways)
#'
#' # PAM50 subtype from RNA-seq and copy number, adjusting for age
#' # (a few epochs on a subset, to keep the example fast)
#' i <- 1:300
#' fit <- bn_fit(pam50 ~ age, data = brca$clinical[i, ],
#'               omics = lapply(brca$omics[c("rna", "cnv")], function(m) m[i, ]),
#'               graph = g, control = bn_control(epochs = 5, seed = 1))
#' fit
#' \donttest{
#' # Overall survival, relaxed GNN architecture, on the full cohort
#' library(survival)
#' fit_os <- bn_fit(Surv(os_time, os_event) ~ age + stage, data = brca$clinical,
#'                  omics = brca$omics, graph = g, arch = bn_arch("gnn"),
#'                  control = bn_control(epochs = 20, seed = 1))
#' fit_os
#' }
#' @export
bn_fit <- function(x, ...) {
  UseMethod("bn_fit")
}

#' @rdname bn_fit
#' @export
bn_fit.default <- function(x, y, graph, covariates = NULL,
                           arch = bn_arch(), control = bn_control(), ...) {
  rlang::check_dots_empty()
  if (inherits(x, "MultiAssayExperiment")) {
    cli::cli_abort("For a {.cls MultiAssayExperiment}, use the formula interface: {.code bn_fit(outcome ~ covariates, data = mae, graph = g)}.")
  }
  check_graph(graph)
  check_settings(arch, control)
  omics <- as_omics(x)
  n <- nrow(omics[[1]])
  yi <- prepare_outcome(y)
  n_y <- if (yi$family == "cox") length(yi$time) else length(yi$y)
  if (n_y != n) cli::cli_abort("{.arg y} has {n_y} value{?s} but the omics data have {n} row{?s}.")
  cov <- prepare_covariates(covariates)
  if (!is.null(cov$x) && nrow(cov$x) != n) {
    cli::cli_abort("{.arg covariates} has {nrow(cov$x)} row{?s} but the omics data have {n}.")
  }
  fit_bn_impl(omics, yi, cov, graph, arch, control, call = generic_call(match.call()))
}

#' @rdname bn_fit
#' @export
bn_fit.formula <- function(x, data, omics = NULL, graph, assays = NULL,
                           arch = bn_arch(), control = bn_control(), ...) {
  rlang::check_dots_empty()
  formula <- x
  check_settings(arch, control)
  control$missing <- control$missing %||% "fail"
  if (inherits(data, "MultiAssayExperiment")) {
    d <- mae_to_omics(data, assays = assays,
                      patients = if (control$missing == "fail") "complete" else "any")
    if (is.null(omics)) omics <- d$omics
    data <- d$clinical
  }
  if (is.null(omics)) cli::cli_abort("{.arg omics} must be supplied.")
  omics <- as_omics(omics)
  data <- as.data.frame(data)
  if (nrow(data) != nrow(omics[[1]])) {
    cli::cli_abort("{.arg data} has {nrow(data)} row{?s} but {.arg omics} has {nrow(omics[[1]])}; rows must correspond to the same samples.")
  }
  check_same_samples(data, omics)
  check_formula(formula)
  mf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
  y <- stats::model.response(mf)
  tt <- stats::delete.response(stats::terms(mf))
  rhs <- mf[, -1, drop = FALSE]
  check_graph(graph)
  graph_genes <- bn_nodes(graph)$name[bn_nodes(graph)$type == "gene"]
  # Samples need an outcome and covariates. Unless `missing = "fail"`, they
  # need only one observed omics value among the features the graph uses.
  mapped <- lapply(omics, function(m) m[, colnames(m) %in% graph_genes, drop = FALSE])
  omics_ok <- if (control$missing == "fail") {
    Reduce(`&`, lapply(mapped, stats::complete.cases))
  } else {
    Reduce(`|`, lapply(mapped, function(m) rowSums(!is.na(m)) > 0))
  }
  ok <- stats::complete.cases(rhs) & !is_na_outcome(y) & omics_ok
  if (sum(ok) < 10L) {
    cli::cli_abort("Only {sum(ok)} sample{?s} ha{?s/ve} usable data; at least 10 are needed.")
  }
  if (!all(ok)) {
    why <- if (control$missing == "fail") {
      "any missing value"
    } else {
      "a missing outcome or covariate, or no omics values"
    }
    cli::cli_inform("Dropping {sum(!ok)} sample{?s} with {why}, leaving {sum(ok)}.")
    omics <- lapply(omics, function(m) m[ok, , drop = FALSE])
    y <- y[ok]
    data <- data[ok, , drop = FALSE]
  }
  yi <- prepare_outcome(y)
  cov <- if (length(attr(tt, "term.labels")) > 0) {
    mold_covariates(stats::formula(tt), data)
  } else {
    list(x = NULL, spec = NULL)
  }
  fit_bn_impl(omics, yi, cov, graph, arch, control, call = generic_call(match.call()),
              formula = formula)
}

# Record calls as `bn_fit(...)` so that update() works on exported names
generic_call <- function(call) {
  call[[1]] <- quote(bn_fit)
  call
}

is_na_outcome <- function(y) {
  if (inherits(y, "Surv")) return(rowSums(is.na(as.matrix(y))) > 0)
  is.na(y)
}

check_settings <- function(arch, control, call = rlang::caller_env()) {
  if (!inherits(arch, "bn_arch")) {
    cli::cli_abort("{.arg arch} must be created by {.fn bn_arch}.", call = call)
  }
  if (!inherits(control, "bn_control")) {
    cli::cli_abort("{.arg control} must be created by {.fn bn_control}.", call = call)
  }
}

# `data` and `omics` are matched by row position. If both carry sample names,
# check that they agree, so that a reordered table cannot go unnoticed.
check_same_samples <- function(data, omics, call = rlang::caller_env()) {
  ids <- rownames(omics[[1]])
  if (is.null(ids) || .row_names_info(data) <= 0L) return(invisible())
  if (!identical(ids, rownames(data))) {
    same_set <- setequal(ids, rownames(data))
    cli::cli_abort(c(
      "The row names of {.arg data} and {.arg omics} do not match.",
      i = "Rows are matched by position, so both must list the same samples in the same order.",
      i = if (same_set) "They hold the same samples in a different order: reorder one, e.g. {.code data[rownames(omics[[1]]), ]}."
    ), call = call)
  }
  invisible()
}

# Terms that mean something special to survival::coxph() would be treated here
# as ordinary covariates, which is not what the user asked for.
check_formula <- function(formula, call = rlang::caller_env()) {
  used <- intersect(all.names(formula[[length(formula)]]),
                    c("strata", "cluster", "frailty", "tt", "offset"))
  if (length(used)) {
    cli::cli_abort(c(
      "{.fn {used}} term{?s} {?is/are} not supported in a {.fn bn_fit} formula.",
      i = "The right-hand side may only list covariates that enter the prediction as ordinary terms."
    ), call = call)
  }
  invisible()
}

# Core implementation -----------------------------------------------------------

fit_bn_impl <- function(omics, yi, cov, graph, arch, control, call, formula = NULL) {
  rlang::check_installed("torch")
  if (!torch::torch_is_installed()) {
    cli::cli_abort(c("The torch backend (libtorch) is not installed.",
                     i = "Run {.run torch::install_torch()} once."))
  }
  # a control object saved before `missing` existed refused missing values
  control$missing <- control$missing %||% "fail"
  if (control$l1 > 0 && arch$weights != "edge") {
    cli::cli_warn("{.arg l1} penalises edge weights and has no effect with {.code weights = \"shared\"}.")
  }
  # Without a seed the fit could not be repeated, so draw one and record it
  seed <- control$seed %||% sample.int(.Machine$integer.max, 1L)
  withr::local_seed(seed)
  local_torch_seed(seed)

  n_layers <- length(omics)
  gene_layer <- arch$gene_layer %||% (n_layers > 1)
  layer_scale <- scale_by_layer(control$scale, names(omics))
  if (control$missing != "fail") omics <- drop_unobserved(omics, graph)
  indicators <- character()
  if (control$missing == "indicator") {
    ind <- missing_indicators(omics, graph)
    indicators <- names(ind)
    omics <- c(omics, ind)
    layer_scale <- c(layer_scale, stats::setNames(rep(FALSE, length(ind)), indicators))
  }
  net <- compile_network(graph, lapply(omics, colnames), gene_layer)
  net$indicators <- indicators
  n_used <- lengths(net$keep)[seq_len(n_layers)]
  n_all <- vapply(omics[seq_len(n_layers)], ncol, integer(1))
  if (sum(n_used) == 0) {
    cli::cli_abort("None of the omics features match genes in {.arg graph}.")
  }
  if (control$verbose || any(n_used < n_all)) {
    msg <- c("i" = "Using {sum(n_used)} of {sum(n_all)} omics feature{?s} that map to the knowledge graph.")
    if (n_layers > 1) {
      msg <- c(msg, " " = paste(names(n_used), n_used, sep = ": ", collapse = ", "))
    }
    cli::cli_inform(msg)
  }
  n <- nrow(omics[[1]])

  # Hold out the validation samples first, so that nothing else (scaling,
  # imputation means) is computed from them
  val_idx <- integer()
  if (control$validation > 0) {
    strata <- if (yi$family == "classification") yi$y else if (yi$family == "cox") yi$status else rep(1L, n)
    val_idx <- unlist(lapply(split(seq_len(n), strata), function(i) {
      k <- round(length(i) * control$validation)
      i[sample.int(length(i), k)]
    }), use.names = FALSE)
    if (length(val_idx) < 2L) {
      cli::cli_abort(c(
        "The validation set would have fewer than 2 samples.",
        i = "Increase {.arg validation} in {.fn bn_control}, or set it to 0 to train for a fixed number of epochs."
      ))
    }
  }
  train_idx <- setdiff(seq_len(n), val_idx)

  inp <- input_matrix(omics, net, scale = layer_scale, missing = control$missing,
                      rows = train_idx)
  X <- inp$x
  cov <- scale_covariates(cov, train_idx, scale = !isFALSE(control$scale))
  C <- cov$x
  yi <- standardise_outcome(yi, train_idx)
  if (any(inp$prop_missing > 0)) {
    if (any(inp$empty)) {
      cli::cli_abort(c(
        "{sum(inp$empty)} sample{?s} ha{?s/ve} no observed omics values.",
        i = "Remove them, or use the formula method, which drops them."
      ))
    }
    how <- switch(control$missing,
      indicator = "flagged by a missing-value indicator (no imputation)",
      mask = "left out of the network (masked, no imputation)",
      impute = "replaced by feature means"
    )
    pm <- inp$prop_missing[inp$prop_missing > 0]
    cli::cli_inform(c(
      "i" = "Missing omics values are {how}; see {.arg missing} in {.fn bn_control}.",
      " " = paste0(names(pm), ": ", format_percent(pm), " missing", collapse = ", ")
    ))
  }

  device <- torch::torch_device(control$device)
  flt <- function(m) torch::torch_tensor(m, dtype = torch::torch_float(), device = device)
  Xt <- flt(X)
  Ct <- if (is.null(C)) NULL else flt(C)
  Ot <- if (is.null(inp$obs)) NULL else flt(inp$obs)
  rows <- function(t, i) if (is.null(t)) NULL else t[i, , drop = FALSE]
  target <- make_target(yi, device)

  module <- bn_module(net, arch, n_out = yi$n_out, n_cov = ncol(C) %||% 0L,
                      out_bias = yi$family != "cox")
  module$to(device = device)
  # Weight decay shrinks weights towards zero; intercepts are left alone
  is_bias <- grepl("bias$", names(module$parameters))
  groups <- list(list(params = unname(module$parameters[!is_bias]), weight_decay = control$weight_decay),
                 list(params = unname(module$parameters[is_bias]), weight_decay = 0))
  opt <- torch::optim_adamw(groups, lr = control$lr)

  batch_size <- control$batch_size %||% if (yi$family == "cox") length(train_idx) else 64L
  batch_size <- min(batch_size, length(train_idx))
  loss_fn <- loss_function(yi$family)

  eval_loss <- function(idx) {
    module$eval()
    torch::with_no_grad({
      out <- module(rows(Xt, idx), rows(Ct, idx), rows(Ot, idx))
      loss_fn(out, target, idx)$item()
    })
  }

  # With a validation set, training stops when the validation loss has not
  # improved for `patience` epochs and the best weights are restored. Without
  # one there is nothing honest to monitor: train for all epochs and keep the
  # final weights.
  monitored <- length(val_idx) > 0
  history <- vector("list", control$epochs)
  best <- list(loss = NA_real_, epoch = 0L, state = NULL)
  wait <- 0L
  t0 <- Sys.time()
  for (epoch in seq_len(control$epochs)) {
    module$train()
    perm <- train_idx[sample.int(length(train_idx))]
    batches <- split(perm, ceiling(seq_along(perm) / batch_size))
    nb <- length(batches)
    if (nb > 1L && length(batches[[nb]]) < 2L) {
      batches[[nb - 1L]] <- c(batches[[nb - 1L]], batches[[nb]])
      batches[[nb]] <- NULL
    }
    tr_loss <- 0
    for (b in batches) {
      if (length(b) < 2L) next
      opt$zero_grad()
      out <- module(rows(Xt, b), rows(Ct, b), rows(Ot, b))
      loss <- loss_fn(out, target, b)
      total <- loss
      if (control$l1 > 0 && arch$weights == "edge") {
        total <- total + control$l1 * module$edge_weight$abs()$sum()
      }
      total$backward()
      opt$step()
      tr_loss <- tr_loss + loss$item() * length(b)
    }
    tr_loss <- tr_loss / length(perm)
    # R's garbage collector does not see torch's memory; free tensors promptly
    gc(verbose = FALSE, full = FALSE)
    va_loss <- if (monitored) eval_loss(val_idx) else NA_real_
    history[[epoch]] <- c(epoch = epoch, train = tr_loss, validation = va_loss)
    if (control$verbose && (epoch %% 10 == 0 || epoch == 1)) {
      cli::cli_inform("Epoch {epoch}: train {signif(tr_loss, 4)}, validation {signif(va_loss, 4)}")
    }
    if (!is.finite(tr_loss)) {
      cli::cli_warn("Training diverged at epoch {epoch}; try a smaller learning rate.")
      break
    }
    if (monitored) {
      if (is.finite(va_loss) && (is.na(best$loss) || va_loss < best$loss - 1e-6)) {
        best <- list(loss = va_loss, epoch = epoch, state = get_params(module))
        wait <- 0L
      } else {
        wait <- wait + 1L
      }
      if (wait >= control$patience) break
    } else {
      best$epoch <- epoch
    }
  }
  history <- do.call(rbind, history[!vapply(history, is.null, logical(1))])
  history <- tibble::as_tibble(as.data.frame(history))
  if (is.null(best$state)) best$state <- get_params(module)
  set_params(module, best$state)

  object <- structure(list(
    call = call,
    formula = formula,
    family = yi$family,
    outcome = yi[setdiff(names(yi), c("y", "time", "status"))],
    arch = arch,
    control = control,
    seed = seed,
    network = net,
    graph_source = attr(graph, "source"),
    params = best$state,
    scaler = inp$scaler,
    prop_missing = inp$prop_missing,
    covariates = cov$spec,
    n_cov = ncol(C) %||% 0L,
    history = history,
    best_epoch = best$epoch,
    best_loss = best$loss,
    n = n,
    n_train = length(train_idx),
    validation_rows = val_idx,
    elapsed = as.numeric(difftime(Sys.time(), t0, units = "secs")),
    n_params = sum(vapply(best$state, length, integer(1)))
  ), class = "bn_model")

  if (yi$family == "cox") {
    module$eval()
    lp <- torch::with_no_grad(as.numeric(torch::as_array(module(Xt, Ct, Ot)$cpu())))
    object$baseline <- breslow(lp, yi$time, yi$status)
  }
  object
}

# `scale` in bn_control() is TRUE, FALSE, or a named logical vector with one
# entry per omics layer
scale_by_layer <- function(scale, layers, call = rlang::caller_env(2)) {
  if (is.logical(scale) && length(scale) == 1L && is.null(names(scale))) {
    return(stats::setNames(rep(scale, length(layers)), layers))
  }
  if (!is.logical(scale) || !setequal(names(scale), layers)) {
    cli::cli_abort(c(
      "{.arg scale} must be {.code TRUE}, {.code FALSE}, or a logical vector named by omics layer.",
      i = "Layers: {.val {layers}}."
    ), call = call)
  }
  scale[layers]
}

# One 0/1 layer per omics layer that has missing values: is the value of this
# feature missing for this sample? Only features that are missing somewhere
# get an indicator. The layers are named "<layer>.missing".
missing_indicators <- function(omics, graph) {
  graph_genes <- bn_nodes(graph)$name[bn_nodes(graph)$type == "gene"]
  ind <- lapply(omics, function(m) {
    m <- m[, colnames(m) %in% graph_genes, drop = FALSE]
    na <- is.na(m)
    na[, colSums(na) > 0, drop = FALSE] * 1
  })
  ind <- ind[vapply(ind, ncol, integer(1)) > 0]
  if (length(ind)) names(ind) <- paste0(names(ind), ".missing")
  ind
}

# Drop features of the graph that have no observed value in any sample
drop_unobserved <- function(omics, graph) {
  graph_genes <- bn_nodes(graph)$name[bn_nodes(graph)$type == "gene"]
  empty <- lapply(omics, function(m) colSums(!is.na(m)) == 0)
  n_drop <- vapply(names(omics), function(nm) {
    sum(empty[[nm]] & colnames(omics[[nm]]) %in% graph_genes)
  }, integer(1))
  if (any(n_drop > 0)) {
    cli::cli_inform(c(
      "i" = "Dropping {sum(n_drop)} feature{?s} with no observed values.",
      " " = paste(names(n_drop), n_drop, sep = ": ", collapse = ", ")
    ))
  }
  Map(function(m, e) m[, !e, drop = FALSE], omics, empty)
}

format_percent <- function(p) paste0(format(round(100 * p, 1), nsmall = 1, trim = TRUE), "%")

make_target <- function(yi, device) {
  switch(yi$family,
    classification = list(y = torch::torch_tensor(yi$y, dtype = torch::torch_long(), device = device)),
    regression = list(y = torch::torch_tensor(yi$y, dtype = torch::torch_float(), device = device)),
    cox = list(time = yi$time,
               status = torch::torch_tensor(yi$status, dtype = torch::torch_float(), device = device))
  )
}

loss_function <- function(family) {
  switch(family,
    classification = function(out, target, idx) {
      torch::nnf_cross_entropy(out, target$y[idx])
    },
    regression = function(out, target, idx) {
      torch::nnf_mse_loss(out$squeeze(2), target$y[idx])
    },
    cox = function(out, target, idx) {
      cox_partial_loss(out$squeeze(2), target$time[idx], target$status[idx])
    }
  )
}

# Negative Cox partial log-likelihood (Breslow approximation for ties)
cox_partial_loss <- function(eta, time, status) {
  ord <- order(time, decreasing = TRUE)
  ts <- time[ord]
  # With times sorted in decreasing order, the risk set of a subject is
  # everyone up to the *last* subject tied with it.
  last <- stats::ave(seq_along(ts), ts, FUN = max)
  dev <- eta$device
  ord_t <- torch::torch_tensor(ord, dtype = torch::torch_long(), device = dev)
  eta <- eta$index_select(1, ord_t)
  status <- status$index_select(1, ord_t)
  log_risk <- torch::torch_logcumsumexp(eta, dim = 1)$index_select(
    1, torch::torch_tensor(last, dtype = torch::torch_long(), device = dev)
  )
  n_events <- torch::torch_clamp(status$sum(), min = 1)
  -((eta - log_risk) * status)$sum() / n_events
}

# Breslow baseline cumulative hazard for a subject with linear predictor 0: at
# each event time, (number of events) / (sum of exp(lp) over those still at
# risk), accumulated over time.
breslow <- function(lp, time, status) {
  event_times <- sort(unique(time[status == 1]))
  risk <- exp(lp)
  jump <- vapply(event_times, function(u) {
    sum(status == 1 & time == u) / sum(risk[time >= u])
  }, numeric(1))
  list(time = event_times, cumhaz = cumsum(jump), shift = 0)
}

get_params <- function(module) {
  p <- module$parameters
  lapply(p, function(t) {
    a <- torch::as_array(t$detach()$cpu())
    if (is.null(dim(a))) a <- array(a, dim = length(a))
    a
  })
}

set_params <- function(module, params) {
  p <- module$parameters
  torch::with_no_grad({
    for (nm in names(params)) {
      p[[nm]]$copy_(torch::torch_tensor(params[[nm]], dtype = p[[nm]]$dtype))
    }
  })
  invisible(module)
}

# Set torch's RNG seed for the calling frame, restoring the previous state
local_torch_seed <- function(seed = NULL, .local_envir = parent.frame()) {
  state <- torch::torch_get_rng_state()
  withr::defer(torch::torch_set_rng_state(state), envir = .local_envir)
  if (!is.null(seed)) torch::torch_manual_seed(seed)
  invisible(state)
}

# Rebuild a torch module from a fitted model (without disturbing either RNG)
rebuild_module <- function(object, device = "cpu") {
  local_torch_seed()
  module <- withr::with_preserve_seed(
    bn_module(object$network, object$arch, n_out = object$outcome$n_out,
              n_cov = object$n_cov, out_bias = object$family != "cox")
  )
  set_params(module, object$params)
  module$to(device = device)
  module$eval()
  module
}
