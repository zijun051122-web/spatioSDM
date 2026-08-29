# Shared synthetic data helper (auto-loaded by testthat before each test file).

make_sdm_data <- function(n = 300) {
  set.seed(42)
  env <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 30, ymin = 0, ymax = 30)
  # Two predictors with clear gradients.
  x <- terra::init(env, "col") / 30   # 0..1 west-to-east
  y <- terra::init(env, "row") / 30   # 0..1 (row 1 = north)
  names(x) <- "x1"; names(y) <- "x2"
  env <- c(x, y)

  # Presence probability increases with x1 and decreases with x2.
  v <- terra::values(env, mat = TRUE)
  prob <- 1 / (1 + exp(-(2 * v[, "x1"] - 2 * v[, "x2"])))
  cells <- seq_len(terra::ncell(env))
  occ_cells <- sample(cells, size = 120, prob = prob)
  occ <- terra::vect(terra::xyFromCell(env, occ_cells))
  bg_cells <- sample(cells, size = 300)
  bg <- terra::vect(terra::xyFromCell(env, bg_cells))

  list(env = env, occ = occ, bg = bg)
}
