# binnr

<!-- badges: start -->
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/datasciapps/binnr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/datasciapps/binnr/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

**binnr** predicts a clinical outcome from omics data with a neural network
whose structure follows a pathway database, so that the parts of the model
can be named: this gene, that pathway.

> **Status:** alpha. The interface may still change.

## What it does, in one picture

An ordinary neural network connects everything to everything, and its hidden
units mean nothing in particular. A *biologically informed neural network*
(BINN) has one unit for every gene and every pathway, and only the connections
that a pathway database such as [Reactome](https://reactome.org) allows:

```
measurements          genes          pathways        larger pathways      prediction
RNA of TP53  ─┐
              ├──►  TP53  ──┐
protein TP53 ─┘             ├──►  DNA repair  ──┐
RNA of ATM   ─────►  ATM  ──┘                   ├──►  Cell cycle  ──┐
RNA of CDK1  ─────►  CDK1 ─────►  Mitosis  ─────┘                   ├──►  risk
                                              age, sex  ────────────┘
```

Each pathway computes a value from its member genes and passes it up. The
prediction is a weighted sum of the top-level pathways and any clinical
covariates. Because every unit is a named gene or pathway, you can ask which
of them the model relies on.

binnr supports

- several omics layers at once (RNA, protein, copy number, mutations, ...);
- clinical covariates alongside the omics;
- three kinds of outcome: a class, a number, or a survival time (Cox model);
- missing values, including patients who lack a whole omics layer, without
  imputing them;
- choosing settings (`bn_tune()`) and estimating honestly how well the model
  predicts (`bn_cv()`);
- any pathway graph: Reactome is one download away, and any other gene sets
  or hierarchy can be supplied as a table.

## Installation

```r
# install.packages("pak")
pak::pak("datasciapps/binnr")
torch::install_torch()   # once: downloads the numerical backend (libtorch)
```

`torch::install_torch()` needs an internet connection. For a computer
without one, see the
[torch installation guide](https://torch.mlverse.org/docs/articles/installation.html)
on installing from pre-downloaded files.

## A first analysis

The example uses a made-up cohort that comes with the package, so it runs as
it stands. Your own data need the same three pieces.

```r
library(binnr)
library(survival)

sim <- bn_simulate(n = 300, seed = 1)

# 1. Omics data: one matrix per layer. Rows are patients, columns are genes,
#    and the column names are gene identifiers. NA marks a missing value.
str(sim$omics)
#> List of 2
#>  $ rna    : num [1:300, 1:60] ...     (all patients)
#>  $ protein: num [1:300, 1:40] ...     (some values and some patients missing)

# 2. Clinical data: one row per patient, in the same order as the omics.
head(sim$clinical)

# 3. A pathway graph using the same gene identifiers.
sim$graph
# For real data:  g <- reactome_graph()                    # gene symbols
#                 g <- reactome_graph(identifiers = "uniprot")   # proteomics
```

Fit a survival model from both omics layers, adjusting for age and sex:

```r
fit <- bn_fit(Surv(time, event) ~ age + sex,
              data = sim$clinical, omics = sim$omics, graph = sim$graph,
              control = bn_control(seed = 1))
fit          # summary: what was used, how training went
plot(fit)    # training curves
```

How well does it predict patients it has not seen? `bn_cv()` answers with
cross-validation: it repeatedly fits on part of the patients and predicts the
rest.

```r
cv <- bn_cv(Surv(time, event) ~ age + sex,
            data = sim$clinical, omics = sim$omics, graph = sim$graph,
            folds = 5, seed = 1)
cv
#> * c_index: ... (95% interval ... to ..., approximate)
```

Predict for new patients, and see which pathways the model relies on:

```r
predict(fit, sim$omics, covariates = sim$clinical)                 # risk scores
predict(fit, sim$omics, covariates = sim$clinical,
        type = "survival", eval_time = c(2, 5))                    # event-free probabilities
node_importance(fit, sim$omics, covariates = sim$clinical)
```

`vignette("survival-workflow")` goes through a complete analysis step by step:
checking the inputs, a clinical-only baseline, choosing settings, missing
values, interpreting the model, and what to report.

## The functions you will use

| step | function | what it does |
|---|---|---|
| graph | `reactome_graph()`, `pathway_graph()` | get the pathway graph from Reactome, or build one from your own gene sets |
| fit | `bn_fit()` | fit the model |
| settings | `bn_arch()`, `bn_control()` | the shape of the network; how it is trained and what happens to missing values |
| choose | `bn_tune()` | pick the best of a few candidate settings |
| evaluate | `bn_cv()` | cross-validated predictions and performance |
| use | `predict()` | risk scores, classes, probabilities, survival probabilities |
| interpret | `node_importance()`, `bn_importance_stability()`, `node_activations()` | which genes and pathways matter, whether that is stable, and a score per pathway and patient |
| check | `bn_rewire()`, `bn_drop_edges()` | does the *specific* pathway knowledge help, or would a random graph do as well? |

Every help page explains its subject from scratch; start with `?bn_fit`.

## Things worth knowing before you rely on a result

- **Missing values.** By default each feature with missing values gets a
  companion 0/1 flag saying "missing here", and the model learns what that
  should count for; nothing is imputed. Two alternatives (leave missing
  values out of the sums, or fill in feature means) are a setting away, and
  none is best in every situation. See "Missing values" in `?bn_control`.
- **Performance.** The loss printed with a fitted model is used to stop
  training and choose settings, so it is optimistic. Quote `bn_cv()` or a
  separate test set.
- **Interpretation.** Two fits that predict equally well can rely on
  different pathways. Check `bn_importance_stability()` before reading
  meaning into a single pathway.
- **Reproducibility.** Set a `seed`. Reactome changes several times a year:
  the release is recorded in the graph and in the fitted model, and you
  should save the graph with your analysis (`saveRDS()`); see
  `?reactome_graph`.
- **Sample size.** Hundreds of samples and thousands of features is a hard
  setting for any model. Compare against a simple baseline (a Cox model on
  the clinical variables alone, or `glmnet`) before concluding that the
  network adds something.

## For readers who know the BINN literature

binnr implements the network as message passing on the knowledge graph
rather than as a stack of masked dense layers. The classic feedforward BINN
(P-NET, BINN) is the default and a special case, checked numerically by a
unit test; ragged hierarchies need no padding nodes; and each assumption is an
argument:

| BINN assumption | `bn_arch()` argument | alternative |
|---|---|---|
| one number per pathway | `hidden_dim = 1` | several numbers per node |
| a separate weight per link | `weights = "edge"` | `"shared"`: pathways average their members |
| predict from the top pathways | `readout = "roots"` | `"pathways"`: predict from all of them |
| layer-by-layer schedule with padding | not needed | updates follow the graph (`bn_pad()` reproduces the padded version) |

The graph is data, so null models (`bn_rewire()`), incomplete graphs
(`bn_drop_edges()`) and padded graphs (`bn_pad()`) are one-line variations:

```r
fit_null <- update(fit, graph = bn_rewire(sim$graph, seed = 1))
```

## Learn more

- `vignette("survival-workflow")`: a complete analysis, explained from first
  principles
- `vignette("binnr")`: a tour of the features on TCGA breast cancer
- `vignette("benchmark")`: comparison with glmnet, ranger and xgboost on TCGA
  breast and prostate cancer

## Citation

Selby, D., Pavliuk, D., Grossmann, G. and Vollmer, S. (2026). *Open tools for
more accessible and transparent biologically informed deep learning.*
2nd International Conference on AI for Science (AI4Sci 2026), Mainz.

## Authors

David Selby, Daria Pavliuk, Gerrit Grossmann and Sebastian Vollmer, Deutsches
Forschungszentrum für Künstliche Intelligenz (DFKI).
