#' Choose the shape of the network
#'
#' `bn_arch()` collects the settings that decide how a prediction is computed
#' from the pathway graph. The defaults give the classic biologically informed
#' neural network (BINN) and are a sensible place to start; pass the result to
#' [bn_fit()] as `arch`.
#'
#' @section How a prediction is computed:
#' The network has one node for every measured feature, every gene and every
#' pathway in the graph, and it works upwards. Each pathway takes the values
#' of the genes (and smaller pathways) that belong to it, combines them into
#' a value of its own, and passes that on to the larger pathways it belongs
#' to. The prediction is then a weighted sum of the values of the pathways at
#' the top, plus any clinical covariates. Computing each node from the nodes
#' that feed it is what the graph neural network literature calls *message
#' passing*.
#'
#' The settings below change one step of this each:
#'
#' * **How a pathway combines its members** (`weights`). With `"edge"`, every
#'   gene-pathway link has its own learned weight, so a pathway is a weighted
#'   sum of its members, as in the published BINNs (P-NET, BINN). With
#'   `"shared"`, a pathway takes the plain average of its members and only a
#'   handful of weights per level are learned: far fewer parameters, at the
#'   price of treating all members of a pathway alike.
#' * **How much a node can hold** (`hidden_dim`). With 1, each gene and
#'   pathway is summarised by a single number, which can be read as an
#'   "activity score" and is the easiest to interpret. Larger values give each
#'   node several numbers, which is more flexible and harder to interpret.
#' * **Which pathways the prediction is read from** (`readout`). `"roots"`
#'   uses only the top-level pathways, so all information has to travel up the
#'   whole hierarchy. `"pathways"` lets every pathway contribute directly.
#' * **The squashing function** (`activation`) applied to each node's value.
#'   `"tanh"` keeps values between -1 and 1 and is the default.
#' * **Dropout** (`dropout`), a guard against overfitting: during training
#'   each node is switched off at random with this probability, so the model
#'   cannot come to rely on any single one. `0` turns it off.
#' * **A gene layer** (`gene_layer`). With several omics layers (say RNA and
#'   protein), the measurements of one gene are first combined into a gene
#'   node, which then feeds the pathways. With one layer this step is skipped.
#'
#' @section Which settings to choose:
#' Start with `bn_arch()`. With a few hundred samples, simpler is safer:
#' keep `hidden_dim = 1`. If you want to compare alternatives, let
#' [bn_tune()] choose among a few and [bn_cv()] tell you whether it helped.
#'
#' @section For readers who know the literature:
#' Each node is updated once, after all the nodes that feed it, as
#' \deqn{h_v = \sigma\left(\sum_{u \to v} w_{uv}\, h_u W_{\ell(v)} + b_v\right),}
#' where `hidden_dim` is the dimension of \eqn{h_v}; `weights = "edge"`
#' learns a scalar \eqn{w_{uv}} per edge and `weights = "shared"` fixes
#' \eqn{w_{uv} = 1/\mathrm{indeg}(v)} (mean aggregation, as in a graph
#' convolutional network); and \eqn{W_\ell} is a `hidden_dim` x `hidden_dim`
#' matrix shared by the nodes of level \eqn{\ell} (left out when
#' `hidden_dim = 1` and `weights = "edge"`, which is exactly a masked sparse
#' linear layer). Because updates follow the graph, links that skip levels
#' need no padding nodes. To reproduce the layer-by-layer schedule of
#' feedforward BINNs, fit a graph prepared with [bn_pad()].
#'
#' @param preset A starting point: `"binn"` (the defaults described below) or
#'   `"gnn"` (`hidden_dim = 4` and `weights = "shared"`). Any other argument
#'   you give overrides the preset.
#' @param hidden_dim How many numbers represent each gene and pathway. Default
#'   1.
#' @param weights `"edge"` (default; one learned weight per link) or
#'   `"shared"` (plain averages).
#' @param readout `"roots"` (default; predict from the top-level pathways) or
#'   `"pathways"` (predict from all pathways).
#' @param activation `"tanh"` (default), `"relu"`, `"gelu"`, `"sigmoid"` or
#'   `"identity"` (none).
#' @param dropout Probability, between 0 and 1, of switching a node off
#'   during training. Default 0.1.
#' @param gene_layer `TRUE` or `FALSE`; `NULL` (default) means `TRUE` when
#'   there is more than one omics layer.
#' @return An object of class `bn_arch`, to pass to [bn_fit()].
#' @seealso [bn_control()] for the settings that govern training.
#' @examples
#' bn_arch()                      # classic BINN
#' bn_arch(readout = "pathways")  # ... predicting from every pathway
#' bn_arch("gnn")                 # averages instead of per-link weights
#' @export
bn_arch <- function(preset = c("binn", "gnn"),
                    hidden_dim = NULL,
                    weights = NULL,
                    readout = NULL,
                    activation = NULL,
                    dropout = NULL,
                    gene_layer = NULL) {
  preset <- rlang::arg_match(preset)
  defaults <- switch(preset,
    binn = list(hidden_dim = 1L, weights = "edge", readout = "roots",
                activation = "tanh", dropout = 0.1),
    gnn = list(hidden_dim = 4L, weights = "shared", readout = "roots",
               activation = "tanh", dropout = 0.1)
  )
  out <- list(
    preset = preset,
    hidden_dim = as.integer(hidden_dim %||% defaults$hidden_dim),
    weights = rlang::arg_match0(weights %||% defaults$weights, c("edge", "shared")),
    readout = rlang::arg_match0(readout %||% defaults$readout, c("roots", "pathways")),
    activation = rlang::arg_match0(activation %||% defaults$activation,
                                   c("tanh", "relu", "gelu", "sigmoid", "identity")),
    dropout = dropout %||% defaults$dropout,
    gene_layer = gene_layer
  )
  if (length(out$hidden_dim) != 1 || is.na(out$hidden_dim) || out$hidden_dim < 1) {
    cli::cli_abort("{.arg hidden_dim} must be a positive integer.")
  }
  if (!is.numeric(out$dropout) || out$dropout < 0 || out$dropout >= 1) {
    cli::cli_abort("{.arg dropout} must be in [0, 1).")
  }
  structure(out, class = "bn_arch")
}

#' @export
print.bn_arch <- function(x, ...) {
  cat_line("<bn_arch>")
  cat_bullets(c(
    "numbers per node (hidden_dim): {x$hidden_dim}",
    "weights: {x$weights} ({if (x$weights == 'edge') 'one per link' else 'pathways average their members'})",
    "readout: {x$readout} ({if (x$readout == 'roots') 'predict from the top-level pathways' else 'predict from all pathways'})",
    "activation: {x$activation}; dropout: {x$dropout}",
    "gene layer: {if (is.null(x$gene_layer)) 'auto' else x$gene_layer}"
  ))
  invisible(x)
}

#' Choose how the network is trained
#'
#' `bn_control()` collects the settings that govern training: how long, how
#' strongly the model is held back from overfitting, how the data are
#' prepared, and what happens to missing values. The defaults are a
#' reasonable start; pass the result to [bn_fit()] as `control`.
#'
#' @section How training works:
#' Training adjusts the weights of the network step by step to reduce a
#' *loss*, a number that measures how badly the current predictions fit the
#' outcome (cross-entropy for classes, squared error for numbers, the
#' negative partial likelihood for survival times). One pass through the
#' training samples is called an *epoch*.
#'
#' A network trained for long enough fits its training samples better and
#' better, and at some point starts fitting their noise. To stop before
#' that, a fraction of the samples (`validation`) is held out: they are not
#' used to adjust the weights, only to compute the loss after every epoch.
#' Training stops once this *validation loss* has not improved for
#' `patience` epochs, and the weights from the best epoch are kept. This is
#' called *early stopping*. `plot(fit)` shows both curves.
#'
#' With `validation = 0` nothing is held out, so there is nothing to tell
#' when to stop: the network trains for exactly `epochs` epochs and the final
#' weights are kept.
#'
#' @section What to change, and when:
#' * If `plot(fit)` shows the validation loss still falling at the last
#'   epoch, raise `epochs`.
#' * If the validation loss jumps around or training "diverges", lower `lr`.
#' * To hold the model back more strongly (few samples, many features),
#'   raise the `dropout` of [bn_arch()] or `weight_decay`. Note the scale of
#'   `weight_decay`: each training step shrinks the weights by the fraction
#'   `lr * weight_decay`, so at the default learning rate values below about
#'   0.1 have almost no effect. The default (0.001) is a very light touch.
#' * `l1` pushes the weights of unhelpful gene-pathway links towards zero.
#'   It makes them small, not exactly zero.
#' * Set `seed` whenever a result should be repeatable. If you do not, a
#'   seed is drawn and stored in the fitted model (`fit$seed`), so the fit can
#'   still be repeated afterwards.
#'
#' @section Missing values:
#' `missing` says what happens to missing values (`NA`) in the omics data,
#' both when fitting and when predicting. A patient who lacks a whole omics
#' layer is simply a row of `NA` in that layer.
#'
#' * `"indicator"` (default). For every feature that has missing values, the
#'   network gets a second input that is 1 where the value is missing and 0
#'   where it is present, connected to the same pathways as the feature
#'   itself. The missing value is replaced by a placeholder (the feature's
#'   mean in the training samples); because the flag has weights of its own,
#'   the network learns what a missing value should count for, including
#'   nothing at all. No value is estimated for the patient. This is the
#'   missing-indicator method (Ferrini et al., 2026). It is the only option
#'   here that can use the fact that a value is missing, which matters when
#'   values are missing for a reason, such as falling below a detection
#'   limit. Its cost is extra weights: with scattered missing values in many
#'   features and few samples, it can do worse than the simpler options.
#' * `"mask"`. A missing value sends nothing into the network. Each gene or
#'   pathway adds up what its observed members send and multiplies the total
#'   by (number of members) / (number observed), so the total is on the same
#'   scale whether or not something is missing; with `weights = "shared"`
#'   this is the average of the observed members. A node with no observed
#'   member is itself missing, and so on upwards. No extra weights, but a
#'   node computed from only a few of its members is noisier.
#' * `"impute"`. Each missing value is replaced by the feature's mean in the
#'   training samples.
#' * `"fail"`. Stop with an error.
#'
#' `"mask"` and `"impute"` both assume that whether a value is missing tells
#' you nothing about the outcome. None of the options is best everywhere; if
#' it matters, put `missing` in the grid of [bn_tune()] or compare the
#' options with [bn_cv()].
#'
#' Missing outcomes and covariates are a different matter and are never
#' filled in: the formula method of [bn_fit()] drops those samples with a
#' message.
#'
#' @param epochs The largest number of passes through the training samples.
#'   Default 200.
#' @param batch_size How many samples are used for each adjustment of the
#'   weights. `NULL` (default) uses 64, or for survival outcomes all training
#'   samples at once. For survival outcomes the loss compares each patient
#'   with those still at risk, so with a smaller `batch_size` the comparison
#'   is made within each batch only.
#' @param lr Learning rate: the size of each adjustment. Default 0.005.
#' @param weight_decay How strongly weights are shrunk towards zero at each
#'   step (the AdamW optimiser; intercepts are not shrunk). See "What to
#'   change, and when" for its scale.
#' @param l1 Penalty on the absolute size of the gene-pathway link weights.
#'   Default 0 (none). Only for `weights = "edge"`.
#' @param validation Fraction of the samples held out for early stopping,
#'   between 0 and 1. Default 0.2. The held-out samples are chosen at random,
#'   keeping the proportion of each class (or, for survival outcomes, of
#'   events) the same as in the rest. `0` holds nothing out.
#' @param patience How many epochs without improvement in the validation
#'   loss to wait before stopping. Default 20.
#' @param scale Put every feature on a common scale (mean 0, standard
#'   deviation 1) before fitting? `TRUE` (default) or `FALSE`, or a named
#'   vector to decide per omics layer, e.g. `c(rna = TRUE, mutation = FALSE)`
#'   to leave a 0/1 mutation layer as it is. Covariates and numeric outcomes
#'   are scaled unless `scale = FALSE`. Means and standard deviations are
#'   computed from the training samples only (not the held-out validation
#'   samples) and stored in the model, so new data are scaled in the same way.
#' @param missing What to do with missing omics values: `"indicator"`
#'   (default), `"mask"`, `"impute"` or `"fail"`. See "Missing values".
#' @param seed An integer making the fit repeatable: it fixes the initial
#'   weights, which samples are held out and the order of training. `NULL`
#'   (default) draws one and records it in the fitted model.
#' @param verbose Print the loss every ten epochs?
#' @param device Where torch computes: `"cpu"` (default) or `"cuda"` for a
#'   graphics card.
#' @return An object of class `bn_control`, to pass to [bn_fit()].
#' @references Ferrini, F. et al. (2026). Rethinking GNNs and missing
#'   features: challenges, evaluation and a robust solution. arXiv:2601.04855.
#' @seealso [bn_arch()] for the settings that shape the network.
#' @examples
#' bn_control(epochs = 50, seed = 1)
#' bn_control(missing = "mask", scale = c(rna = TRUE, mutation = FALSE))
#' @export
bn_control <- function(epochs = 200L,
                       batch_size = NULL,
                       lr = 5e-3,
                       weight_decay = 1e-3,
                       l1 = 0,
                       validation = 0.2,
                       patience = 20L,
                       scale = TRUE,
                       missing = c("indicator", "mask", "impute", "fail"),
                       seed = NULL,
                       verbose = FALSE,
                       device = "cpu") {
  missing <- rlang::arg_match(missing)
  if (validation < 0 || validation >= 1) {
    cli::cli_abort("{.arg validation} must be in [0, 1).")
  }
  if (!is.numeric(epochs) || epochs < 1) cli::cli_abort("{.arg epochs} must be a positive integer.")
  if (!is.numeric(patience) || patience < 1) cli::cli_abort("{.arg patience} must be a positive integer.")
  if (!is.numeric(lr) || lr <= 0) cli::cli_abort("{.arg lr} must be positive.")
  if (!is.null(batch_size) && (!is.numeric(batch_size) || batch_size < 2)) {
    cli::cli_abort("{.arg batch_size} must be at least 2.")
  }
  structure(
    list(epochs = as.integer(epochs), batch_size = batch_size, lr = lr,
         weight_decay = weight_decay, l1 = l1, validation = validation,
         patience = as.integer(patience), scale = scale, missing = missing, seed = seed,
         verbose = verbose, device = device),
    class = "bn_control"
  )
}

#' @export
print.bn_control <- function(x, ...) {
  cat_line("<bn_control>")
  cat_bullets(c(
    "epochs: {x$epochs} (patience {x$patience}, validation {x$validation})",
    "AdamW lr {x$lr}, weight decay {x$weight_decay}, L1 {x$l1}",
    "batch size: {x$batch_size %||% 'auto'}; device: {x$device}",
    "missing omics values: {x$missing %||% 'fail'}"
  ))
  invisible(x)
}
