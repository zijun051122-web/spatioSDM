# spatioSDM 0.2.0

* `patch_network()` and `patch_pressure()` support directed barriers,
  donor masks, relative pressure and conservative transport. Optional
  Matrix acceleration is available for large sparse graphs.
* `patch_habitat()`, `fit_patch_dynamics()` and `predict()` separate arrival,
  establishment, persistence, detection and a conditional abundance index.
  A missed visit, a surveyed zero and an unvisited site have different roles.
  Optional `source_prior` distinguishes uncovered graph mass from
  explicit barriers under a sparse-survey assumption.
* `forecast_patch_counts()` projects a binomial plus Poisson count law,
  optionally conditioning retention estimates on linked census records.
  `forecast_linked_census()` estimates a separate continuous-time loss
  hazard and entry rate from linked surveys with unequal intervals.
  Empirical initial states allow transfer to unsurveyed sites.
  Optional geometric groups model clustered entry at an unchanged
  expected count.
  `forecast_patch_panel()` learns separate forecast weights for detection,
  newly detected sites and counts with time and spatial holdouts.
* `project_patch_community()` simulates a propagule bank, juvenile and
  adult cohorts, density limitation and competition. `sample_patch_surveys()`
  creates repeat surveys with known latent occupancy for validation.
* See `docs/colonisation/` for the test protocols, cross-year and geographic
  comparisons, finite-sample bounds, data sources and scripts. The new
  interfaces are opt-in. Existing range and batch defaults are unchanged.

# spatioSDM 0.1.0

* Initial development release.
* `survey_diffusion()` forecasts visited and unvisited cells from a survey
  network. Options include a two-scale kernel, forward validation with an
  internal geographic holdout and a bound on excess loss versus a reference.
* `survey_alerts()` allocates a fixed visit budget with fractional ties.
* `survey_turnover()` ranks new detections using historical survey pairs.
* Repeated-survey jobs in `run_sdm_batch()` now accept `history`.
  `fit_range_dynamics()` compares four reach curves using forward
  detection error. `range_dynamics_series()` advances continuous
  sources with station history, turnover and optional resident retention.
  Set `retention = "auto"` to validate both retention modes on the same folds.
  Existing jobs without survey histories keep their original dynamics.
* `run_sdm_batch()` fits once per species, reuses environmental projections
  across scenarios, and writes maps, range statistics and failure records.
* `sample_background()` samples distinct eligible cells with optional effort
  weights, environmental strata and inside/outside buffer quotas.
* `select_dispersal_kernel()` compares five shapes by forward or grouped
  validation on training distances, with explicit small-sample fallback.
* Faster maxTSS search, range statistics and directional distances. Optional
  FNN acceleration for dense Euclidean searches on metre-based grids.
* `fit_pivot_kernel()` corrects the shape of a mean-matched exponential
  using a finite-sample reference for normalized positive distances.
  `pivot_crps()` returns paired predictions' CRPS and bounds on their gain.
* `fit_stable_kernel()` estimates a mean-preserving distance distribution
  with a penalty on changes in score across historical groups or years.
* `fit_shoulder_kernel()` uses two local rank neighbourhoods, a smoothed
  CRPS projection, grouped or forward bandwidth selection and an analytic
  limit on excess loss relative to the matched Gamma kernel.
* `fit_envelope_kernel()` jointly adjusts multiple distance ranges using
  a convex, mean-preserving fit with a common bound on excess CRPS.
  Its scale, zero mass and Gamma comparator follow the existing estimators.
* `fit_block_kernel()` learns regularized shape corrections from complete
  groups or cohorts. The peak variant bounds excess CRPS for all outcomes.
  Both variants work with `transport_crps()` and existing window forecasts.
* `fit_transport_kernel()` recalibrates the Gamma probability axis with
  fixed mean and zero mass. `transport_crps()` reports paired scores and
  outcome-independent bounds on their difference.
* `fit_local_kernel()` fits a mean-preserving local mixture with variable
  widths. `observed_kernel()` and `guarded_kernel()` use known observation
  gaps or a hard recording limit to improve fixed-window distance scores.
* `fit_transfer_kernel()` shrinks a mixture of local uniform kernels toward
  a Gamma fit with the same zero probability and mean. It supports grouped
  or forward validation, recent-cohort weights and window power scaling.
  Reported gain bounds apply to internal validation scores only.
* `fit_adaptive_kernel()` preserves observed zero distances and the sample
  mean. It selects a log-scale bandwidth by leave-group-out CRPS subject
  to an integrated squared deviation limit. Projections and diagnostics
  handle thresholds where only the origin is reachable.
* `fit_speed_kernel()` fits a mean-preserving Erlang mixture to observed
  distances using penalized CRPS. It reports a numerical optimality bound.
  Persistent speeds scale linearly within each projection window. The
  resulting specification works with projections, diagnostics and frontiers.
* `dispersal_kernel_spec("shared-rate", ...)` and `mixed_reach()` add
  an exact beta-prime reach distribution with within-window dependence.
  `fit_arrival()` and its prediction method fit annual first detections
  with right censoring, regularized species offsets and monotone distance
  effects. The spatial reanalysis is reproducible with
  `inst/benchmarks/arrival_validation.R`. Existing defaults are unchanged.
* `dispersal_frontier()` computes per-cell critical annual rates for the
  isotropic binary model, including local loss, recolonisation and maturation.
  It integrates a common uncertain rate without resampling, including the
  covariance between cells in range-size uncertainty. The new vignette
  derives the recurrence and the precise scope of its error advantage.
* Binary `dispersal_series()` accepts a separate `suitability_threshold`.
  By default it still follows `binary_threshold`. Annual specifications
  use the inverse reach threshold to retain ties at the gate.
* Single-year kernels and shape-one Weibull sums now use exact distributions.
  FFT queries expose numerical bounds and diagnostics count cells whose
  decisions are unresolved. Fixed and empirical rate laws include atoms at
  the threshold, and singleton samples are drawn correctly. Legacy
  multi-step uncertainty output still counts new cells under cumulative sources.
* Raster projections and recursive range projections accept annual kernel
  specifications in km/year, using the same multi-year distribution as
  dispersal diagnostics. Optional `maturity_years` delays onward spread from
  newly occupied cells. The README includes a three-cell example.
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
* Scale-aware dispersal saturation diagnostics (`dispersal_diagnostics()`):
  quantifies whether a given dispersal rate actually constrains a landscape,
  using only the new colonization candidates (future-suitable cells outside the
  current range). Reports candidate-distance and reach-probability
  distributions, reach-distance quantiles (`d10`/`d50`/`d90`), fraction
  reachable (`F10`/`F50`/`F90`), saturation indices, and a `binary_saturation`
  flag distinct from probability-level saturation.
* Ecologically standardized multi-kernel framework: `dispersal_kernel_spec()`
  parameterizes exponential / gamma / Weibull / log-normal kernels by a single
  **annual mean dispersal distance** `E[D_annual]` (so kernels share the same
  ecological scale), `multi_year_kernel()` propagates the annual kernel to the
  n-year cumulative displacement (exact Gamma convolution for exponential and
  gamma; FFT numerical convolution for Weibull and log-normal, flagged
  `method = "fft"`), and `kernel_survival()` is the unified `P(S_n >= d)` query.
  `dispersal_diagnostics()` is now kernel-aware and accepts a `spec`.
* Dispersal-rate uncertainty propagation: `dispersal_uncertainty_spec()`
  describes the annual mean dispersal distance `R` as a positive random variable
  (fixed / empirical samples / log-normal / truncated-normal / gamma),
  `sample_dispersal_rates()` draws from it reproducibly, and
  `dispersal_uncertainty()` propagates the draws through the verified
  `kernel_spec` -> `multi_year_kernel` -> `kernel_survival` pipeline (one latent
  rate per trajectory) to yield a pixel **accessibility probability** raster
  (distinct from the mean reach probability), `saturation_probability` with its
  Monte-Carlo standard error, and range-metric uncertainty intervals. `R` > 0 is
  enforced by construction. Stage 3 isolates rate uncertainty (kernel fixed).
* Multi-time-step dispersal propagation (`dispersal_series()`): the
  generation-by-generation forward projection of megaSDM's `dispersalRate()`
  loop, with the source updated at each step and the kernel accumulated over
  the step interval, returning binary/invadable raster series and a
  range-dynamics statistics table.
* `dispersal_series()` and `constrain_dispersal()` reproduce megaSDM's official
  multi-year semantics when `kernel = "exponential"`: annual exponential
  increments are convolved into a Gamma distribution over `elapsed_years`
  (`1 - pgamma(d, shape = elapsed, rate = elapsed / rate)`), not approximated
  by scaling a single exponential. `dispersal_series(suitability_mode = "binary")`
  (now the default) also reproduces megaSDM's binarisation gate
  (`dispersal probability * binary suitability >= 0.5`). The previous default
  behaviour (single scaled exponential + continuous-suitability gate) is kept
  as the explicitly non-megaSDM `suitability_mode = "continuous"` extension.
* Time-step range-dynamics maps (`create_time_maps()`), richness stacking
  (`stack_richness()`, `richness_diff()`).
* Diagnostics: permutation variable importance (`variable_importance()`),
  response curves (`response_curve()`), nine binarisation thresholds
  (`thresholds()`), and evaluation (`evaluate_sdm()`).
* Data: GBIF download and cleaning (`get_occurrences()`), environmental
  subsampling (`env_subsample()`).
* Parallelism via `future.apply` in `tune_sdm()` and `fit_ensemble()`.
* Scale diagnostics for dispersal: `constrain_dispersal()` now warns when the
  kernel is too narrow for the grid (no cell beyond the source is reachable) or
  when the constraint removes almost no habitat (suitability-weighted efficacy
  below 1%). Both used to fail silently, producing valid-looking but
  meaningless maps. Efficacy is computed from the actual suitability and
  distance fields rather than the grid extent, so it stays sensitive regardless
  of study-area size and avoids having to define a "target habitat" threshold.
  The `rate` documentation now states the unit contract explicitly and notes
  that the grain is per time step, not per year (multiply by the interval in
  years to reuse a km/year rate). Test fixtures were given explicit CRSes so
  their cell sizes are no longer silently interpreted as degrees.
