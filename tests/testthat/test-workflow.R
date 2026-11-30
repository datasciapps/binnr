# Tuning, cross-validation, reproducibility and the checks on what goes in

test_that("bn_simulate returns aligned data with both kinds of missing value", {
  sim <- bn_simulate(n = 80, seed = 1)
  expect_s3_class(sim$graph, "bn_graph")
  expect_equal(rownames(sim$omics$rna), rownames(sim$clinical))
  expect_equal(rownames(sim$omics$protein), rownames(sim$clinical))
  expect_false(anyNA(sim$omics$rna))
  expect_equal(sum(rowSums(!is.na(sim$omics$protein)) == 0), 12)
  expect_identical(bn_simulate(n = 80, seed = 1)[c("omics", "clinical")], sim[c("omics", "clinical")])
})

test_that("without a validation set training runs to the end and reports no loss", {
  skip_if_no_torch()
  d <- toy_data()
  fit <- quiet_fit(d$x, d$y, graph = toy_layered(),
                   control = bn_control(epochs = 30, validation = 0, patience = 2, seed = 1))
  expect_equal(nrow(fit$history), 30)
  expect_equal(fit$best_epoch, 30)
  expect_true(is.na(fit$best_loss))
  expect_equal(fit$n_train, fit$n)
  expect_output(print(fit), "no validation set")
  expect_error(bn_tune(d$x, d$y, graph = toy_layered(), grid = data.frame(hidden_dim = 1:2),
                       control = bn_control(validation = 0)), "needs a validation set")
  expect_error(quiet_fit(d$x[1:12, ], d$y[1:12], graph = toy_layered(),
                         control = bn_control(validation = 0.1)), "fewer than 2")
})

test_that("the seed is recorded and reproduces the fit", {
  skip_if_no_torch()
  d <- toy_data()
  fit <- quiet_fit(d$x, d$y, graph = toy_layered(), control = bn_control(epochs = 5))
  expect_true(is.numeric(fit$seed))
  again <- quiet_fit(d$x, d$y, graph = toy_layered(), control = bn_control(epochs = 5, seed = fit$seed))
  expect_identical(again$params, fit$params)
  expect_identical(again$validation_rows, fit$validation_rows)
  expect_output(print(fit), paste("Seed:", fit$seed))
})

test_that("bn_tune judges every row on the same held-out samples and reads text columns", {
  skip_if_no_torch()
  d <- toy_data(n = 80)
  grid <- expand.grid(activation = c("relu", "tanh"), hidden_dim = c(1, 2))
  expect_s3_class(grid$activation, "factor")
  fit <- bn_tune(d$x, d$y, graph = toy_ragged(), grid = grid, control = bn_control(epochs = 5))
  expect_equal(fit$arch$activation, as.character(fit$tuning$activation[fit$tuning$selected]))
  expect_equal(fit$arch$hidden_dim, fit$tuning$hidden_dim[fit$tuning$selected])
  # each row is the same as fitting it alone with the recorded seed
  alone <- quiet_fit(d$x, d$y, graph = toy_ragged(), arch = bn_arch(activation = "relu", hidden_dim = 1),
                     control = bn_control(epochs = 5, seed = fit$seed))
  expect_equal(alone$best_loss, fit$tuning$validation_loss[1])
  expect_identical(alone$validation_rows, fit$validation_rows)
  expect_output(print(fit), "Chosen by bn_tune\\(\\) from 4")
  expect_error(bn_tune(d$x, d$y, graph = toy_ragged(), grid = data.frame(activation = "nope")), "must be one of")
})

test_that("bn_tune works through the formula interface", {
  skip_if_no_torch()
  sim <- bn_simulate(n = 120, seed = 2)
  fit <- suppressMessages(bn_tune(score ~ age + sex, data = sim$clinical, omics = sim$omics,
                                  graph = sim$graph, grid = data.frame(dropout = c(0, 0.2)),
                                  control = bn_control(epochs = 5, seed = 1)))
  expect_equal(fit$n_cov, 2)
  expect_equal(nrow(fit$tuning), 2)
  expect_false(anyNA(predict(fit, sim$omics, covariates = sim$clinical)$.pred))
})

test_that("bn_cv predicts every sample once from a model that did not see it", {
  skip_if_no_torch()
  skip_if_not_installed("survival")
  sim <- bn_simulate(n = 150, seed = 3)
  ctrl <- bn_control(epochs = 40)
  cv <- bn_cv(survival::Surv(time, event) ~ age, data = sim$clinical, omics = sim$omics,
              graph = sim$graph, folds = 3, seed = 1, control = ctrl)
  expect_s3_class(cv, "bn_cv")
  expect_equal(sort(cv$predictions$row), 1:150)
  expect_equal(cv$predictions$time, sim$clinical$time)
  expect_equal(nrow(cv$metrics), 3)
  expect_true(all(cv$metrics$c_index > 0.5))
  expect_output(print(cv), "c_index")
  # same seed, same answer
  cv2 <- bn_cv(survival::Surv(time, event) ~ age, data = sim$clinical, omics = sim$omics,
               graph = sim$graph, folds = 3, seed = 1, control = ctrl)
  expect_equal(cv2$predictions, cv$predictions)
  # a fold's predictions are those of a model fitted to the other folds
  f <- cv$predictions$fold == 2
  fit <- quiet_fit(survival::Surv(time, event) ~ age, data = sim$clinical[!f, ],
                   omics = lapply(sim$omics, function(m) m[!f, ]), graph = sim$graph,
                   control = bn_control(epochs = 40, seed = 1 + 2))
  p <- predict(fit, lapply(sim$omics, function(m) m[f, ]), covariates = sim$clinical[f, ])
  expect_equal(cv$predictions$.pred_linear_pred[f], p$.pred_linear_pred, tolerance = 1e-6)
})

test_that("bn_cv handles classification, regression, tuning and missing outcomes", {
  skip_if_no_torch()
  sim <- bn_simulate(n = 120, seed = 4)
  ctrl <- bn_control(epochs = 20)
  cls <- bn_cv(sim$omics$rna, sim$clinical$group, graph = sim$graph, folds = 3, seed = 1, control = ctrl)
  expect_named(cls$metrics, c("fold", "n", "accuracy", "auc"))
  expect_true(all(cls$metrics$auc >= 0 & cls$metrics$auc <= 1))
  expect_true(all(summary(cls)$lower >= 0 & summary(cls)$upper <= 1))
  reg <- bn_cv(sim$omics, y = sim$clinical$score, covariates = sim$clinical["age"], graph = sim$graph,
               folds = 3, seed = 1, control = ctrl, grid = data.frame(dropout = c(0, 0.2)))
  expect_named(reg$metrics, c("fold", "n", "rmse", "r_squared"))
  expect_equal(nrow(reg$tuning), 3)
  expect_equal(reg$predictions$truth, sim$clinical$score)
  dat <- sim$clinical
  dat$score[1:5] <- NA
  expect_message(
    cv <- bn_cv(score ~ age, data = dat, omics = sim$omics, graph = sim$graph, folds = 3, seed = 1,
                control = ctrl),
    "Leaving out 5 samples"
  )
  expect_equal(sort(cv$predictions$row), 6:120)
  expect_equal(summary(cv)$metric, c("rmse", "r_squared"))
})

test_that("inputs that would silently give the wrong model are refused", {
  skip_if_no_torch()
  skip_if_not_installed("survival")
  sim <- bn_simulate(n = 60, seed = 5)
  g <- sim$graph
  # two columns for one gene
  x <- cbind(sim$omics$rna, GENE01 = 1)
  expect_error(bn_fit(x, sim$clinical$score, graph = g), "more than once")
  # the clinical table in a different order from the omics
  shuffled <- sim$clinical[60:1, ]
  expect_error(bn_fit(score ~ age, data = shuffled, omics = sim$omics, graph = g), "different order")
  # terms that mean something special in a Cox model
  expect_error(bn_fit(survival::Surv(time, event) ~ age + strata(sex), data = sim$clinical,
                      omics = sim$omics, graph = g), "not supported")
  # a 0/1 outcome left numeric
  expect_warning(quiet_fit(sim$omics$rna, sim$clinical$event, graph = g, control = bn_control(epochs = 1)),
                 "two distinct values")
  # an L1 penalty that would do nothing
  expect_warning(quiet_fit(sim$omics$rna, sim$clinical$score, graph = g, arch = bn_arch(weights = "shared"),
                           control = bn_control(epochs = 1, l1 = 0.1)), "no effect")
})

test_that("scaling can be switched off layer by layer and never uses the validation samples", {
  skip_if_no_torch()
  sim <- bn_simulate(n = 100, seed = 6, missing_layer = 0, missing_values = 0)
  mut <- (sim$omics$protein > 1) * 1
  fit <- quiet_fit(score ~ age, data = sim$clinical, omics = list(rna = sim$omics$rna, mut = mut),
                   graph = sim$graph, control = bn_control(epochs = 2, seed = 1, scale = c(rna = TRUE, mut = FALSE)))
  is_mut <- fit$network$modalities[fit$network$input_modality] == "mut"
  expect_true(all(fit$scaler$center[is_mut] == 0 & fit$scaler$scale[is_mut] == 1))
  train <- setdiff(1:100, fit$validation_rows)
  expect_equal(unname(fit$scaler$center[!is_mut]), unname(colMeans(sim$omics$rna[train, ])))
  expect_equal(unname(fit$covariates$center), mean(sim$clinical$age[train]))
  expect_equal(fit$outcome$center, mean(sim$clinical$score[train]))
  expect_error(quiet_fit(sim$omics, sim$clinical$score, graph = sim$graph,
                         control = bn_control(scale = c(rna = TRUE))), "named by omics layer")
})

test_that("where a graph came from follows it into derived graphs and the model", {
  g <- toy_layered()
  src <- list(database = "Reactome", release = "97", downloaded = "2026-11-30", species = "HSA",
              identifiers = "symbol", md5 = c(a = "x"))
  attr(g, "source") <- src
  expect_output(print(g), "Source: Reactome release 97 \\(HSA, symbol; downloaded 2026-11-30\\)")
  expect_equal(attr(bn_prune(g, genes = c("G1", "G2", "G3")), "source"), src)
  expect_equal(attr(bn_rewire(g, seed = 1), "source"), src)
  expect_equal(attr(bn_pad(g), "source"), src)
  expect_equal(attr(bn_drop_edges(g, prop = 0.2, seed = 1), "source"), src)
  skip_if_no_torch()
  d <- toy_data()
  fit <- quiet_fit(d$x, d$y, graph = g, control = bn_control(epochs = 1))
  expect_equal(fit$graph_source, src)
  expect_output(print(fit), "Graph source: Reactome release 97")
})
