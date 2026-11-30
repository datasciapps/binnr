# Simulation behind the advice on missing values in ?bn_control.
# Run with: Rscript missing-values-simulation.R   (about 15 minutes on 16 cores)
#
# A planted pathway signal in 200 genes and 20 pathways, 400 training and 200
# test samples, five replicates. Test R squared for each way of handling
# missing values, under three patterns of missingness; then, for a second
# omics layer that some patients lack, against the two things one would do
# without missing-value support: keep complete cases only, or drop the layer.
#
# Results with binnr 0.1.0.9000 (mean test R squared over five replicates):
#
#                                  indicator   mask  impute
#   scattered, at random (30%)        0.338   0.399   0.434
#   scattered, low values missing     0.372   0.225   0.234
#   layer absent, at random (30%)     0.481   0.463   0.467
#
# No method is best throughout: the indicator wins clearly when values are
# missing for a reason and loses when many features have values missing purely
# by chance. With scattered missing values no sample is complete, so a
# complete-case analysis is impossible; with a layer absent for 60% of
# patients, complete cases reached 0.24 against 0.42 to 0.43 for masking or
# imputing (on complete test patients, binnr before the indicator was added).

library(binnr)

# Part 1: three methods under three patterns of missingness -------------------

set.seed(1)
G <- 200; P <- 20; n <- 600
genes <- paste0("G", 1:G); pw <- paste0("P", 1:P)
edges <- rbind(data.frame(from = genes, to = rep(pw, each = 10)),
               data.frame(from = genes[seq(1, G, 7)], to = sample(pw, length(seq(1, G, 7)), TRUE)),
               data.frame(from = pw, to = rep(c("R1", "R2"), each = 10)))
g <- bn_graph(unique(edges))
r2 <- function(y, p) 1 - mean((y - p)^2) / var(y)
res <- list()
for (rep in 1:5) for (sc in c("scattered, at random", "scattered, low values missing", "layer absent, at random")) {
  set.seed(100 + rep)
  f <- matrix(rnorm(n * P), n)
  x <- f[, rep(1:P, each = 10)] * 0.7 + matrix(rnorm(n * G), n) * 0.7
  y <- as.numeric(f[, 1] - f[, 2] + 0.5 * f[, 3] * f[, 4] + rnorm(n, sd = 0.5))
  colnames(x) <- genes
  if (sc == "scattered, at random") {
    a <- x; a[sample(length(a), 0.3 * length(a))] <- NA; om <- list(a = a)
  } else if (sc == "scattered, low values missing") {
    a <- x; a[x < qnorm(0.3)] <- NA; om <- list(a = a)   # below a detection limit: lowest 30%
  } else {
    a <- x + matrix(rnorm(n * G, sd = 0.3), n); b <- x + matrix(rnorm(n * G, sd = 0.3), n)
    colnames(a) <- colnames(b) <- genes
    b[sample(n, 0.3 * n), ] <- NA; om <- list(a = a, b = b)
  }
  tr <- 1:400; te <- 401:600
  sub <- function(o, i) lapply(o, function(m) m[i, , drop = FALSE])
  for (m in c("indicator", "mask", "impute")) {
    fit <- suppressMessages(bn_fit(sub(om, tr), y[tr], graph = g,
             control = bn_control(epochs = 150, seed = rep, missing = m)))
    res[[length(res) + 1]] <- data.frame(rep, scenario = sc, method = m, r2 = r2(y[te], predict(fit, sub(om, te))$.pred))
  }
}
res <- do.call(rbind, res)
print(xtabs(r2 ~ scenario + method, aggregate(r2 ~ scenario + method, res, function(v) round(mean(v), 3))))
print(xtabs(r2 ~ scenario + method, aggregate(r2 ~ scenario + method, res, function(v) round(sd(v), 3))))

# Part 2: a layer some patients lack, against complete cases and dropping it ---

set.seed(1)
G <- 200; P <- 20; n <- 600
genes <- paste0("G", 1:G); pw <- paste0("P", 1:P)
edges <- rbind(data.frame(from = genes, to = rep(pw, each = 10)),
               data.frame(from = genes[seq(1, G, 7)], to = sample(pw, length(seq(1, G, 7)), TRUE)),
               data.frame(from = pw, to = rep(c("R1", "R2"), each = 10)))
g <- bn_graph(unique(edges))
r2 <- function(y, p) 1 - mean((y - p)^2) / var(y)
res <- list()
cat("complete rows of 600 with scattered missingness over 200 genes:",
    sapply(c(.1, .3, .6), function(p) { set.seed(1); m <- matrix(runif(600 * 200) < p, 600); sum(rowSums(m) == 0) }), "\n")
for (rep in 1:5) for (prop in c(0.1, 0.3, 0.6)) {
  set.seed(100 + rep)
  f <- matrix(rnorm(n * P), n)
  x <- f[, rep(1:P, each = 10)] * 0.7 + matrix(rnorm(n * G), n) * 0.7
  y <- as.numeric(f[, 1] - f[, 2] + 0.5 * f[, 3] * f[, 4] + rnorm(n, sd = 0.5))
  b <- x + matrix(rnorm(n * G, sd = 0.3), n); a <- x + matrix(rnorm(n * G, sd = 0.3), n)
  colnames(a) <- colnames(b) <- genes
  full <- list(a = a, b = b)
  gone <- sample(n, prop * n); b[gone, ] <- NA
  om <- list(a = a, b = b)
  has_b <- !seq_len(n) %in% gone
  tr <- 1:400; te <- 401:600
  sub <- function(o, i) lapply(o, function(m) m[i, , drop = FALSE])
  fitp <- function(train, i, test, m = "mask") {
    fit <- suppressMessages(bn_fit(sub(train, i), y[i], graph = g,
             control = bn_control(epochs = 150, seed = rep, missing = m)))
    function(j) predict(fit, sub(test, j))$.pred
  }
  preds <- list(
    `mask` = fitp(om, tr, om, "mask"),
    `mean imputation` = fitp(om, tr, om, "impute"),
    `complete cases` = fitp(om, tr[has_b[tr]], om, "fail"),
    `drop layer b` = fitp(om["a"], tr, om["a"], "fail"),
    `no missing (oracle)` = fitp(full, tr, full, "fail")
  )
  te_c <- te[has_b[te]]; te_i <- te[!has_b[te]]
  for (nm in names(preds)) {
    res[[length(res) + 1]] <- data.frame(rep, prop, method = nm, n_train = if (nm == "complete cases") sum(has_b[tr]) else 400,
      complete = r2(y[te_c], preds[[nm]](te_c)),
      incomplete = if (nm == "complete cases") NA else r2(y[te_i], preds[[nm]](te_i)),
      all = if (nm == "complete cases") NA else r2(y[te], preds[[nm]](te)))
  }
}
res <- do.call(rbind, res)
agg <- aggregate(cbind(n_train, complete, incomplete, all) ~ method + prop, res, mean, na.action = na.pass)
agg[, 4:6] <- round(agg[, 4:6], 3); print(agg[order(agg$prop), ], row.names = FALSE)
w <- merge(res[res$method == "mask", c("rep", "prop", "complete")], res[res$method == "complete cases", c("rep", "prop", "complete")], by = c("rep", "prop"))
w$d <- w$complete.x - w$complete.y
cat("\nmask minus complete cases, on complete test patients (mean, min, max over 5 reps)\n")
print(aggregate(d ~ prop, w, function(v) round(c(mean(v), min(v), max(v)), 3)))
