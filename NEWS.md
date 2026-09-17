# spatioSDM 0.1.0

* Initial development release.
* Vignettes: a synthetic-data walkthrough (`spatioSDM.Rmd`, builds offline) and a
  real-data walkthrough (`real-data.Rmd`) covering GBIF occurrence retrieval,
  environmental subsampling, spatial block tuning, dispersal-constrained
  projection and time-step range dynamics.
* Core modelling: `fit_sdm()` (maxnet/glm/gam/gbm/randomForest), `fit_adm()`
  (Poisson/negative-binomial/Poisson GAM abundance models), `fit_nested_sdm()`
  (two-stage coarse-to-fine hierarchical model), `fit_ensemble()` +
  `ensemble_project()` (multi-model ensembles with uncertainty).
* Spatial/environmental cross-validation via `spatial_block_cv()` (k-means,
  checkerboard, environmental blocking).
* Pluggable dispersal kernels (`dispersal_kernel()`: exponential, log-normal,
  Weibull, gamma, normal, Cauchy, composite, arbitrary mixture) with
  anisotropic and advective-drift projection (`constrain_dispersal()`).
* Time-step range-dynamics maps (`create_time_maps()`), richness stacking
  (`stack_richness()`, `richness_diff()`).
* Diagnostics: permutation variable importance (`variable_importance()`),
  response curves (`response_curve()`), nine binarisation thresholds
  (`thresholds()`), and evaluation (`evaluate_sdm()`).
* Data: GBIF download and cleaning (`get_occurrences()`), environmental
  subsampling (`env_subsample()`).
* Parallelism via `future.apply` in `tune_sdm()` and `fit_ensemble()`.
