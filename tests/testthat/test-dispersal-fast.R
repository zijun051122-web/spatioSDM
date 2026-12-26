test_that("range statistics match direct set differences and the original cell order", {
  grid <- terra::rast(ncols = 8, nrows = 5, xmin = -174, xmax = 130,
                      ymin = 30, ymax = 68, crs = "EPSG:4326")
  cases <- list(rep(0,40), rep(NA_real_,40), rep(1,40),
                rep(c(NA,-1,0,1,1e-18,NaN,Inf,-Inf),5),
                rep(c(0.5, 0, 2, NA),10))
  for (a in cases) for (b in cases) {
    prev <- terra::setValues(grid, a)
    cur <- if (identical(a,b)) prev else terra::setValues(grid, b)
    first <- which(a > 0)
    next_cells <- which(b > 0)
    xy <- terra::xyFromCell(grid,next_cells)
    expected <- data.frame(year=2004, NumberCells=length(next_cells),
      CellChange=length(next_cells)-4L, T1notT2=length(setdiff(first,next_cells)),
      T2notT1=length(setdiff(next_cells,first)), Overlap=length(intersect(first,next_cells)),
      CentroidX=if(length(next_cells)) mean(xy[,1]) else NA_real_,
      CentroidY=if(length(next_cells)) mean(xy[,2]) else NA_real_)
    expect_identical(.range_stats(prev, cur, 4L, 2004), expected)
  }
})

test_that("directional distances agree exactly with point-by-point distances", {
  for (ll in c(TRUE, FALSE)) {
    r <- terra::rast(nrows=6, ncols=13, xmin=-180, xmax=180, ymin=-79, ymax=86,
                     crs=if (ll) "EPSG:4326" else "EPSG:3857")
    pts <- rbind(c(-179.999,81.3), c(179.9,4.3), c(0,0), c(0,0), c(125.9,-51.4))
    xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
    motion <- c(terra::setValues(r, rep(c(-1,.1,NA),26)),
                terra::setValues(r, rep(c(.6,NA),39)))
    for (drift in list(NULL,motion)) for (direction in list(NULL,0,32.7,270)) {
      adjust <- if (is.null(drift)) xy * 0 else terra::values(drift)
      adjust[is.na(adjust)] <- 0
      angle <- if (is.null(direction)) 0 else direction*pi/180
      scale <- if (is.null(direction)) 1 else 1/2.3
      expected <- vapply(seq_len(nrow(xy)), function(k) {
        dx <- xy[k,1] - pts[,1] - adjust[k,1]
        dy <- xy[k,2] - pts[,2] - adjust[k,2]
        if (ll) {
          mid <- (xy[k,2] - adjust[k,2] + pts[,2])/2
          dx <- ((dx + 180) %% 360 - 180) * 111.32 * cos(mid*pi/180)
          dy <- dy * 111.32
        }
        along <- dx*cos(angle) + dy*sin(angle)
        cross <- -dx*sin(angle) + dy*cos(angle)
        min(sqrt((along*scale)^2 + cross^2))
      }, numeric(1))
      actual <- .effective_distance(r, pts, direction, 2.3, drift)
      expect_true(identical(actual, expected, num.eq = FALSE))
    }
  }
})

test_that("a farther source can minimize directional distance", {
  grid <- terra::rast(ncols=1,nrows=1,xmin=-1,xmax=1,ymin=-1,ymax=1,crs="EPSG:3857")
  pts <- rbind(c(0,1), c(4,0))
  expect_identical(.effective_distance(grid, pts, 0, 8, NULL), 0.5)
})
