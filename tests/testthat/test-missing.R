# Missing omics values: masked message passing (the default), mean imputation
# and refusal. The masked network is checked against a computation written
# out by hand from its definition.

# Hand computation of the masked forward pass for scalar nodes: a node adds up
# the messages of its observed inputs, scales the sum by (inputs / observed
# inputs), and is missing when none of its inputs is observed; the head does
# the same over the readout nodes.
masked_forward_by_hand <- function(fit, omics) {
  p <- fit$params
  net <- fit$network
  nodes <- net$nodes
  shared <- fit$arch$weights == "shared"
  inp <- binnr:::input_matrix(binnr:::as_model_omics(omics, net), net,
                              scaler = fit$scaler, missing = "mask")
  n <- nrow(inp$x)
  H <- matrix(0, n, nrow(nodes), dimnames = list(NULL, nodes$name))
  O <- matrix(FALSE, n, nrow(nodes), dimnames = list(NULL, nodes$name))
  H[, seq_len(net$n_input)] <- inp$x
  O[, seq_len(net$n_input)] <- if (is.null(inp$obs)) TRUE else inp$obs == 1
  hidden <- which(nodes$level > 0)
  for (v in hidden[order(nodes$level[hidden])]) {
    e <- which(net$dst == v)
    w <- if (shared) rep(p$level_weight[nodes$level[v], 1, 1] / length(e), length(e)) else p$edge_weight[e]
    for (i in seq_len(n)) {
      seen <- O[i, net$src[e]]
      if (!any(seen)) next
      z <- sum(w[seen] * H[i, net$src[e][seen]]) * length(e) / sum(seen)
      H[i, v] <- tanh(z + p$bias[v - net$n_input, 1])
      O[i, v] <- TRUE
    }
  }
  roots <- sort(net$roots)
  out <- vapply(seq_len(n), function(i) {
    seen <- O[i, roots]
    z <- if (any(seen)) sum(p$head.weight[1, seen] * H[i, roots[seen]]) * length(roots) / sum(seen) else 0
    z + p$head.bias[1]
  }, numeric(1))
  list(out = out, H = H, O = O)
}

# Knock out a share of the values at random, leaving every sample at least one
with_holes <- function(x, prop = 0.3, seed = 1) {
  full <- x
  withr::with_seed(seed, x[sample(length(x), round(prop * length(x)))] <- NA)
  empty <- rowSums(!is.na(x)) == 0
  x[empty, 1] <- full[empty, 1]
  x
}

test_that("the default is a missing-value indicator; masking says what it does", {
  expect_equal(bn_control()$missing, "indicator")
  expect_error(bn_control(missing = "zero"), "must be one of")
  skip_if_no_torch()
  d <- toy_data()
  x <- with_holes(d$x)
  expect_message(
    bn_fit(x, d$y, graph = toy_ragged(), control = bn_control(epochs = 2, seed = 1)),
    "indicator \\(no imputation\\)"
  )
  expect_message(
    fit <- bn_fit(x, d$y, graph = toy_ragged(),
                  control = bn_control(epochs = 2, seed = 1, missing = "mask")),
    "masked, no imputation"
  )
  expect_equal(unname(fit$prop_missing), mean(is.na(x)))
  expect_output(print(fit), "Missing omics values: x .*% \\(masked\\)")
})

test_that("complete data give exactly the same fit whatever `missing` is", {
  skip_if_no_torch()
  d <- toy_data()
  fits <- lapply(c("mask", "impute", "fail", "indicator"), function(m) {
    quiet_fit(d$x, d$y, graph = toy_ragged(),
              control = bn_control(epochs = 5, seed = 1, missing = m))
  })
  expect_identical(fits[[1]]$params, fits[[3]]$params)
  expect_identical(fits[[2]]$params, fits[[3]]$params)
  expect_identical(fits[[4]]$params, fits[[3]]$params)
  expect_identical(fits[[1]]$history, fits[[3]]$history)
  expect_equal(fits[[4]]$network$modalities, "x")
})

test_that("a mask with nothing missing changes nothing", {
  skip_if_no_torch()
  d <- toy_data()
  fit <- quiet_fit(d$x, d$y, graph = toy_ragged(), arch = bn_arch(hidden_dim = 3),
                   control = bn_control(epochs = 2, seed = 1))
  module <- binnr:::rebuild_module(fit)
  xt <- torch::torch_tensor(scale(d$x, fit$scaler$center, fit$scaler$scale),
                            dtype = torch::torch_float())
  all_seen <- torch::torch_ones_like(xt)
  expect_equal(torch::as_array(module(xt, NULL, all_seen)),
               torch::as_array(module(xt)), tolerance = 1e-7)
})

test_that("masked message passing matches the computation by hand", {
  skip_if_no_torch()
  d <- toy_data(n = 60)
  x <- with_holes(d$x, prop = 0.35)
  x[1, c("G1", "G2")] <- NA    # P1 has no observed input for sample 1
  x[1, "G4"] <- 0.3
  x[2, c("G1", "G2", "G3")] <- NA  # P1, P2 and so P3 are missing; only P4 (from G4) is left
  x[2, "G4"] <- 0.5
  for (w in c("edge", "shared")) {
    fit <- quiet_fit(x, d$y, graph = toy_ragged(),
                     arch = bn_arch("binn", weights = w, dropout = 0),
                     control = bn_control(epochs = 4, validation = 0, seed = 2, missing = "mask"))
    ref <- masked_forward_by_hand(fit, x)
    expect_equal(binnr:::predict_raw(fit, x)[, 1], ref$out, tolerance = 1e-5)
    act <- node_activations(fit, x, type = "pathway")
    expect_true(is.na(act[1, "P1"]))
    expect_true(all(is.na(act[2, c("P1", "P2", "P3")])))
    expect_false(is.na(act[2, "P4"]))
    expect_equal(is.na(unclass(act)[, c("P1", "P2", "P3", "P4")]),
                 !ref$O[, c("P1", "P2", "P3", "P4")], ignore_attr = TRUE)
    seen <- ref$O[, colnames(act)]
    expect_equal(as.numeric(act)[seen], ref$H[, colnames(act)][seen], tolerance = 1e-5)
  }
})

test_that("with shared weights a node is the mean of its observed inputs", {
  skip_if_no_torch()
  d <- toy_data()
  x <- d$x
  x[1, "G3"] <- NA
  fit <- quiet_fit(x, d$y, graph = toy_layered(),
                   arch = bn_arch("binn", weights = "shared", dropout = 0),
                   control = bn_control(epochs = 2, validation = 0, seed = 3, missing = "mask"))
  xs <- scale(x, center = fit$scaler$center, scale = fit$scaler$scale)
  p <- fit$params
  P2 <- tanh(p$level_weight[1, 1, 1] * mean(xs[1, c("G2", "G4")]) + p$bias[2, 1])
  expect_equal(unname(node_activations(fit, x, type = "pathway")[1, "P2"]), unname(P2),
               tolerance = 1e-5)
})

test_that("a sample lacking a whole omics layer is fitted and predicted from the rest", {
  skip_if_no_torch()
  d <- toy_data(n = 60)
  rna <- d$x
  prot <- d$x + withr::with_seed(2, matrix(rnorm(length(d$x), sd = 0.2), nrow(d$x)))
  prot[1:20, ] <- NA
  omics <- list(rna = rna, prot = prot)
  expect_message(
    fit <- bn_fit(omics, d$y, graph = toy_layered(),
                  arch = bn_arch(dropout = 0),
                  control = bn_control(epochs = 30, seed = 1, missing = "mask")),
    "prot: 33.3% missing"
  )
  expect_equal(fit$n, 60)
  pred <- predict(fit, omics)$.pred
  expect_false(anyNA(pred))
  # For those samples the protein values cannot matter
  omics2 <- omics
  omics2$prot[21:60, ] <- omics2$prot[21:60, ] + 1
  expect_equal(predict(fit, omics2)$.pred[1:20], pred[1:20])
  # A gene with one of two layers observed is twice the message of that layer
  a <- node_activations(fit, omics, type = "gene")
  xs <- (rna[1, "G1"] - fit$scaler$center[1]) / fit$scaler$scale[1]
  e <- which(fit$network$edges$from == "G1|rna")
  expect_equal(unname(a[1, "G1"]),
               unname(tanh(2 * fit$params$edge_weight[e] * xs +
                             fit$params$bias[match("G1", fit$network$nodes$name) - fit$network$n_input, 1])),
               tolerance = 1e-5)
})

test_that("scaling uses the observed values of the training samples only", {
  skip_if_no_torch()
  d <- toy_data()
  x <- with_holes(d$x)
  fit <- quiet_fit(x, d$y, graph = toy_layered(),
                   control = bn_control(epochs = 1, seed = 1, missing = "mask"))
  expect_length(fit$validation_rows, 8)
  train <- x[-fit$validation_rows, ]
  expect_equal(fit$scaler$center, colMeans(train, na.rm = TRUE))
  expect_equal(fit$scaler$scale, apply(train, 2, sd, na.rm = TRUE))
})

test_that("mean imputation is the same as filling in the training means", {
  skip_if_no_torch()
  d <- toy_data()
  x <- with_holes(d$x)
  ctrl <- bn_control(epochs = 5, seed = 1, missing = "impute", scale = FALSE, validation = 0)
  expect_message(fit <- bn_fit(x, d$y, graph = toy_layered(), control = ctrl), "feature means")
  filled <- x
  for (j in seq_len(ncol(x))) filled[is.na(x[, j]), j] <- mean(x[, j], na.rm = TRUE)
  fit2 <- quiet_fit(filled, d$y, graph = toy_layered(), control = ctrl)
  expect_equal(fit$params, fit2$params, tolerance = 1e-6)
  new <- d$x[1:5, ]
  new[1, 2] <- NA
  new_filled <- new
  new_filled[1, 2] <- mean(x[, 2], na.rm = TRUE)
  expect_equal(predict(fit, new), predict(fit, new_filled), tolerance = 1e-6)
})

test_that("samples and features with nothing observed are handled explicitly", {
  skip_if_no_torch()
  d <- toy_data()
  x <- d$x
  x[3, ] <- NA
  for (m in c("indicator", "mask", "impute")) {
    expect_error(suppressMessages(bn_fit(x, d$y, graph = toy_layered(), control = bn_control(missing = m))),
                 "no observed omics values")
  }
  expect_message(
    fit <- bn_fit(y ~ 1, data = data.frame(y = d$y), omics = x, graph = toy_layered(),
                  control = bn_control(epochs = 1, missing = "mask")),
    "Dropping 1 sample"
  )
  expect_equal(fit$n, 39)
  expect_warning(p <- predict(fit, x), "no observed omics values")
  expect_equal(p$.pred[3], unname(fit$params$head.bias[1] * fit$outcome$scale + fit$outcome$center))

  x <- d$x
  x[, "G4"] <- NA
  expect_message(
    fit <- bn_fit(x, d$y, graph = toy_layered(), control = bn_control(epochs = 1)),
    "Dropping 1 feature"
  )
  expect_equal(fit$network$n_input, 3)
})

test_that("`missing = \"fail\"` refuses missing values at fit and at prediction", {
  skip_if_no_torch()
  d <- toy_data()
  x <- with_holes(d$x)
  ctrl <- bn_control(epochs = 1, missing = "fail")
  expect_error(bn_fit(x, d$y, graph = toy_layered(), control = ctrl), "missing values")
  fit <- quiet_fit(d$x, d$y, graph = toy_layered(), control = ctrl)
  expect_error(predict(fit, x), "missing values")
  # the formula method then keeps complete cases only, as before
  expect_message(
    f <- bn_fit(y ~ 1, data = data.frame(y = d$y), omics = x, graph = toy_layered(), control = ctrl),
    "any missing value"
  )
  expect_equal(f$n, sum(complete.cases(x)))
})

test_that("importance, tuning and Cox models run with masked values", {
  skip_if_no_torch()
  skip_if_not_installed("survival")
  d <- toy_data(n = 80)
  x <- with_holes(d$x, prop = 0.2)
  fit <- quiet_fit(x, d$y, graph = toy_layered(), control = bn_control(epochs = 20, seed = 1))
  imp <- node_importance(fit, x)
  expect_false(anyNA(imp$importance))
  tuned <- suppressMessages(bn_tune(x, d$y, graph = toy_layered(),
                                    grid = data.frame(hidden_dim = c(1, 2)),
                                    control = bn_control(epochs = 3, seed = 1)))
  expect_equal(tuned$control$missing, "indicator")
  time <- exp(-d$y) + 0.1
  status <- rep(c(1, 1, 0, 1), 20)
  cox <- quiet_fit(x, survival::Surv(time, status), graph = toy_layered(),
                   control = bn_control(epochs = 10, seed = 1))
  expect_false(anyNA(predict(cox, x)$.pred_linear_pred))
  s <- predict(cox, x[1:3, ], type = "survival", eval_time = c(0.5, 1))
  expect_true(all(unlist(lapply(s$.pred, `[[`, ".pred_survival")) <= 1))
})

test_that("the indicator method is a fit on the data plus one 0/1 layer of flags", {
  skip_if_no_torch()
  d <- toy_data(n = 60)
  x <- with_holes(d$x[, c("G1", "G2", "G3", "G4")])
  x[, "G4"] <- d$x[, "G4"]   # never missing: gets no indicator
  # (unscaled, so that the two do not differ in how the standard deviation of
  # a feature with filled-in values is computed)
  ctrl <- bn_control(epochs = 5, seed = 1, validation = 0, scale = FALSE)
  fit <- quiet_fit(x, d$y, graph = toy_layered(), arch = bn_arch(dropout = 0), control = ctrl)
  inputs <- fit$network$nodes[fit$network$nodes$type == "input", ]
  expect_equal(inputs$name, c("G1|x", "G2|x", "G3|x", "G4|x", "G1|x.missing", "G2|x.missing", "G3|x.missing"))
  expect_equal(names(fit$prop_missing), "x")
  # The same thing done by hand: fill in the feature means, add the flags
  filled <- x
  for (j in 1:3) filled[is.na(x[, j]), j] <- mean(x[, j], na.rm = TRUE)
  flags <- is.na(x[, 1:3]) * 1
  by_hand <- quiet_fit(list(x = filled, x.missing = flags), d$y, graph = toy_layered(),
                       arch = bn_arch(dropout = 0, gene_layer = FALSE),
                       control = bn_control(epochs = 5, seed = 1, validation = 0, missing = "fail",
                                            scale = FALSE))
  expect_equal(fit$params, by_hand$params, tolerance = 1e-6)
  expect_equal(predict(fit, x)$.pred, predict(by_hand, list(x = filled, x.missing = flags))$.pred,
               tolerance = 1e-6)
  # a value missing at prediction in a feature that was complete in training
  # has no flag and is filled with the training mean
  new <- x[1:5, ]
  new[2, "G4"] <- NA
  new_filled <- new
  new_filled[2, "G4"] <- mean(x[, "G4"])
  expect_equal(predict(fit, new)$.pred[2], predict(fit, new_filled)$.pred[2], tolerance = 1e-6)
  imp <- node_importance(fit, x)
  expect_true("x.missing" %in% imp$modality)
})

test_that("the method for missing values can be tuned", {
  skip_if_no_torch()
  d <- toy_data(n = 80)
  x <- with_holes(d$x, prop = 0.2)
  tuned <- bn_tune(x, d$y, graph = toy_layered(),
                   grid = expand.grid(missing = c("indicator", "mask", "impute")),
                   control = bn_control(epochs = 5, seed = 1))
  expect_equal(nrow(tuned$tuning), 3)
  expect_equal(tuned$control$missing, as.character(tuned$tuning$missing[tuned$tuning$selected]))
})
