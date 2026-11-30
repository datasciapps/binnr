#' Simulate a small multi-omics cohort with a known answer
#'
#' Makes up a cohort of patients, together with a small pathway graph, in
#' which the outcome truly depends on two pathways and on age. It needs no
#' downloads and runs in a moment, so it is used in the examples and in
#' `vignette("survival-workflow")`, and is a convenient way to try the
#' package or to check that an analysis pipeline can find a signal that is
#' known to be there.
#'
#' The graph has 60 genes (`GENE01` to `GENE60`) in 12 pathways of five genes
#' (`PW01` to `PW12`), which belong to four larger pathways (`GROUP1` to
#' `GROUP4`). Each pathway has a hidden activity level per patient, and the
#' measured value of a gene is its pathway's activity plus noise. Risk
#' increases with the activity of `PW01`, decreases with that of `PW02`, and
#' increases with age.
#'
#' Two omics layers are returned. `rna` measures all 60 genes for everyone.
#' `protein` measures the first 40 genes, less precisely, and has missing
#' values of the two kinds seen in practice: some patients have no protein
#' measurements at all, and the rest have scattered single values missing.
#'
#' @param n Number of patients.
#' @param missing_layer Proportion of patients with no protein measurements.
#' @param missing_values Proportion of the remaining protein values that are
#'   missing.
#' @param seed Optional random seed (the global RNG state is restored).
#' @return A list with
#'   * `graph`: the pathway graph, a [bn_graph];
#'   * `omics`: a named list of two matrices, `rna` and `protein`, with one
#'     row per patient and one column per gene;
#'   * `clinical`: a data frame with one row per patient: `age`, `sex`,
#'     follow-up `time` (years) and `event` (1 = event observed, 0 =
#'     censored), a numeric `score` and a two-level factor `group` (both
#'     driven by the same risk, for trying regression and classification).
#'
#'   Rows of all three are in the same order and are named by patient.
#' @examples
#' sim <- bn_simulate(n = 100, seed = 1)
#' sim$graph
#' str(sim$omics)
#' head(sim$clinical)
#' mean(is.na(sim$omics$protein))
#' @export
bn_simulate <- function(n = 300, missing_layer = 0.15, missing_values = 0.05, seed = NULL) {
  if (!is.null(seed)) withr::local_seed(seed)
  genes <- sprintf("GENE%02d", 1:60)
  pathways <- sprintf("PW%02d", 1:12)
  groups <- paste0("GROUP", 1:4)
  edges <- rbind(
    data.frame(from = genes, to = rep(pathways, each = 5)),
    data.frame(from = pathways, to = rep(groups, each = 3))
  )
  labels <- c(stats::setNames(paste("Pathway", 1:12), pathways),
              stats::setNames(paste("Pathway group", 1:4), groups))
  graph <- bn_graph(edges, genes = genes, labels = labels)

  ids <- sprintf("patient%03d", seq_len(n))
  activity <- matrix(stats::rnorm(n * 12), n)
  signal <- activity[, rep(1:12, each = 5)]
  rna <- signal + matrix(stats::rnorm(n * 60, sd = 0.8), n)
  protein <- (signal + matrix(stats::rnorm(n * 60, sd = 1.2), n))[, 1:40]
  dimnames(rna) <- list(ids, genes)
  dimnames(protein) <- list(ids, genes[1:40])
  no_protein <- sample(n, round(missing_layer * n))
  protein[sample(length(protein), round(missing_values * length(protein)))] <- NA
  protein[no_protein, ] <- NA

  age <- round(stats::rnorm(n, 62, 10))
  sex <- factor(sample(c("female", "male"), n, replace = TRUE))
  risk <- activity[, 1] - activity[, 2] + 0.4 * (age - 62) / 10
  event_time <- stats::rexp(n, rate = 0.1 * exp(risk))
  censor_time <- stats::runif(n, 2, 15)
  clinical <- data.frame(
    age = age, sex = sex,
    time = round(pmin(event_time, censor_time), 2) + 0.01,
    event = as.integer(event_time <= censor_time),
    score = round(risk + stats::rnorm(n, sd = 0.5), 3),
    group = factor(ifelse(risk + stats::rnorm(n, sd = 0.5) > 0, "high", "low"), levels = c("low", "high")),
    row.names = ids
  )
  list(graph = graph, omics = list(rna = rna, protein = protein), clinical = clinical)
}
