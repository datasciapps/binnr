# binnr (development version)

## Missing values

* Missing omics values (`NA`) are supported, at fitting and at prediction,
  including samples that lack a whole omics layer. `bn_control(missing = )`
  chooses the method:
  * `"indicator"` (the default): every feature with missing values gets a
    companion 0/1 input marking where it is missing, wired like the feature
    itself, so the model learns what a missing value should count for; the
    value itself is a placeholder. Nothing is imputed. This is the
    missing-indicator method of Ferrini et al. (2026, arXiv:2601.04855).
  * `"mask"`: a missing feature sends no message; each node adds up its
    observed inputs and scales the total by (inputs / observed inputs); a node
    with no observed input is itself missing, up to the prediction head.
  * `"impute"`: the feature mean of the training samples.
  * `"fail"`: an error, as in binnr 0.1.0.

  With complete data all four give exactly the same fit.
* Behaviour change: the formula method of `bn_fit()` no longer drops samples
  with incomplete omics data (unless `missing = "fail"`), only samples with a
  missing outcome or covariate or with no omics values at all.
* `mae_to_omics(patients = "any")` keeps patients who lack some assays;
  `bn_fit()` uses it for `MultiAssayExperiment` input.

## Bug fixes

* Survival probabilities from `predict(type = "survival")` were wrong
  whenever the fitted linear predictor did not average zero over the training
  data: the baseline hazard came from `survival::basehaz()` on an offset-only
  model, which returns the hazard at the mean linear predictor, and was used
  as the hazard at zero. It is now computed directly. Risk scores, rankings
  and the C-index were not affected. Refit models saved earlier.
* `bn_tune()` with text columns from `expand.grid()` (which are factors)
  could fit a different activation function from the one named in the row.
  Settings from the grid now go through `bn_arch()` and `bn_control()`.

## Changes that affect results

* With `validation = 0` there is no early stopping: the model trains for
  `epochs` epochs, the final weights are kept and `best_loss` is `NA`.
  Previously training was stopped on the training loss. `bn_tune()` now
  refuses `validation = 0`.
* Scaling (of omics features, covariates and numeric outcomes) and the means
  used for missing values are computed from the training samples only, not
  from the samples held out for early stopping.
* Weight decay is no longer applied to intercepts.
* `bn_tune()` uses one seed for all rows of the grid, so every row is judged
  on the same held-out samples; previously, without a seed, each row drew its
  own.

## New

* `bn_cv()`: cross-validated predictions and performance (C-index; accuracy
  and AUC; RMSE and R squared), with tuning repeated inside each fold when a
  grid is given.
* `bn_simulate()`: a small made-up cohort with a known answer (two omics
  layers, one with missing values; clinical data; a pathway graph), used in
  the examples and in the new vignette.
* `vignette("survival-workflow")`: a complete analysis explained from first
  principles.
* `bn_tune()` and `bn_importance_stability()` take the data as `bn_fit()`
  does, so they work with the formula interface (`bn_tune(y ~ age, data = ,
  omics = , graph = , grid = )`). The grid may also vary `missing` and
  `preset`. Calls that pass `x, y, graph = ...` work as before.
* Reproducibility: the seed used is stored in the model (`fit$seed`; one is
  drawn if none is given), as are the held-out samples
  (`fit$validation_rows`). `reactome_graph()` records the Reactome release,
  the download date and file checksums in the graph; they are printed with
  the graph and with models fitted on it, and kept by `bn_prune()`,
  `bn_rewire()`, `bn_pad()` and `bn_drop_edges()`.
* `bn_control(scale = )` accepts a named vector to scale some omics layers
  and not others (e.g. to leave a 0/1 mutation layer alone).
* New checks, each with an explanatory error or warning: two columns for the
  same gene; row names of `data` and `omics` that do not match; `strata()`,
  `cluster()`, `frailty()`, `tt()` or `offset()` in the formula; a numeric
  outcome with two distinct values; `l1` with `weights = "shared"`; a
  validation set of fewer than two samples; a non-human species with gene
  symbols in `reactome_graph()`.
* `print()` of a model says what the loss is, how many samples were held
  out, how much was missing and how it was handled, the seed, the graph
  source, and whether the model was chosen by `bn_tune()`.
* The help pages of `bn_fit()`, `bn_arch()`, `bn_control()`, `bn_tune()`,
  `predict()` and `node_importance()` and the README are rewritten to be read
  without prior knowledge of the package or of neural networks.

# binnr 0.1.0

* The TCGA example cohorts are no longer shipped with the package. `tcga_cohort("BRCA")`
  / `tcga_cohort("PRAD")` build them from `curatedTCGAData` on first use (the same
  derivation as before, now in `R/tcga.R`) and cache the result in
  `tcga_cache_dir()` (`tools::R_user_dir("binnr", "cache")`, or `BINNR_CACHE`);
  `tcga_cached()` tests for a cached copy. Examples, tests and vignettes that need
  the data are skipped when it is not cached. `reactome_tcga` stays bundled.
  The installed package shrinks from about 6 MB to under 1 MB.
* New dataset helpers, all downloaded once into `binnr_cache_dir()`:
  `hartman_aki()` (septic-AKI plasma proteomics shipped with the Python `binn`
  package, 197 x 554 UniProt accessions) and `pnet_prostate()` (P-NET's 1,013
  prostate tumours with mutation and copy number for 9,229 genes, from the
  authors' Zenodo archive, including their train/validation/test split).
* `reactome_graph(identifiers = "uniprot")` builds the knowledge graph from
  `UniProt2Reactome.txt`, for proteomics inputs.
* Continuous integration: R CMD check on Linux/macOS/Windows (with the TCGA
  cohorts built and cached on Linux so vignettes and examples run), test
  coverage (codecov) and a pkgdown site. 176 testthat expectations.

# binnr 0.0.0.9000

* First alpha release for AI4Sci 2026.
* A `bn_graph` is an igraph object (node attributes `type`, `level`,
  `label`), so igraph and tidygraph functions apply directly; null models use
  `igraph::rewire()` and `igraph::sample_bipartite_gnm()`.
* Covariates are handled with hardhat (`mold()`/`forge()`); the baseline
  hazard comes from `survival::basehaz()`.
* Knowledge graphs: `bn_graph()`, `pathway_graph()`, `reactome_graph()`,
  `bn_prune()`, `bn_rewire()` (degree-preserving, pathway-size, Bernoulli and
  gene-permutation null models), `bn_drop_edges()` (incomplete
  knowledge graphs), `bn_pad()` (layered BINN graphs).
* Models: `bn_fit()` with formula, matrix/list and `MultiAssayExperiment`
  interfaces; classification, regression and Cox survival; multi-omics and
  clinical covariates; `bn_arch()` presets `"binn"` and `"gnn"`.
* Methods: `predict()`, `tidy()`, `glance()`, `autoplot()`,
  `node_importance()`, `node_activations()`, `bn_importance_stability()`;
  `update()` refits with a new graph or architecture.
* Example data `brca` (TCGA BRCA) and `reactome_tcga`.
