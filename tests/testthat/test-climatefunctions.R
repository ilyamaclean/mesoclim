solstice <- 2458291L # 21 June 2018

test_that("clearskyrad matches the C++ version and is zero at night", {
  hours <- 0:23
  r <- clearskyrad(solstice, hours, 50, -5)
  cpp <- clearskyradmCpp(rep(solstice, 24), hours, 50, -5)
  expect_equal(r, as.vector(cpp), tolerance = 1e-6)
  expect_equal(r[c(1:4, 23:24)], rep(0, 6))
  expect_true(all(r >= 0))
})

test_that("daily clear-sky radiation is the mean over all minutes", {
  jd <- c(solstice, solstice + 183L)
  daily <- clearskyradmCpp(jd, c(12, 12), 50, 0, hourly = FALSE)
  minutes <- sapply(jd, function(j) mean(clearskyrad(j, (0:1439) / 60, 50, 0)))
  expect_equal(as.vector(daily), minutes, tolerance = 1e-6)
  expect_equal(minutes, c(358.5, 42.4), tolerance = 0.005)
})

test_that("clearskyrad is close to ERA5 radiation in cloud-free hours", {
  f <- system.file("extdata/era5raw/era5_sample.nc", package = "mesoclim")
  sw <- terra::rast(f, "ssrd")
  xy <- terra::crds(sw[[1]], na.rm = FALSE)
  tme <- as.POSIXlt(terra::time(sw), tz = "UTC")
  observed <- terra::values(sw) / 3600
  cloud <- terra::values(terra::rast(f, "tcc"))
  cloud <- pmax(cloud, cbind(1, cloud[, -ncol(cloud)]))
  jd <- juldayvCpp(tme$year + 1900, tme$mon + 1, tme$mday)
  # ERA5 radiation is the mean over the preceding hour
  modelled <- clearskyradmCpp(jd, tme$hour - 0.5, xy[, 2], xy[, 1])
  clear <- cloud < 0.05 & modelled > 50
  expect_gt(sum(clear), 100)
  expect_lt(abs(sum(modelled[clear]) / sum(observed[clear]) - 1), 0.2)
})

test_that("sky view matches exact values for idealised horizons", {
  sky_view <- function(horizon) {
    local_mocked_bindings(.horizon = function(dtm, azimuth) {
      matrix(tan(horizon(azimuth) * pi / 180), nrow(dtm), ncol(dtm))
    })
    dtm <- terra::rast(matrix(0, 3, 3), crs = "EPSG:27700")
    unique(round(as.vector(terra::values(calculate_terrain_shading(dtm, skyview_only = TRUE))), 6))
  }
  expect_equal(sky_view(function(a) 0), 1)
  expect_equal(sky_view(function(a) 30), 0.75)
  expect_equal(sky_view(function(a) 70), cos(70 * pi / 180)^2, tolerance = 1e-5)
  expect_equal(sky_view(function(a) if (a < 180) 60 else 0), 0.625)
  expect_equal(sky_view(function(a) if ((a %/% 90) %% 2 == 0) 45 else 0), 0.75)
})

# Bowls of `width` cells, each a separate basin about (width / 2)^2 m deep
bowls <- function(n, width) {
  p <- (seq_len(n) - 0.5) %% width - width / 2
  terra::rast(outer(p, p, function(x, y) x^2 + y^2), crs = "EPSG:27700")
}

test_that("basindelin finds each basin on grids of any size", {
  for (width in c(75, 100)) {
    for (method in c("any", "steepest")) {
      basins <- basindelin(bowls(300, width), boundary = 2, method = method)
      expect_equal(length(unique(terra::values(basins)[, 1])), (300 / width)^2)
    }
  }
})

test_that("basindelin finds one basin per low point on a large real landscape", {
  dtm <- terra::rast(system.file("extdata/dtms/lizard50m.tif", package = "mesoclim"))
  basins <- basindelin(dtm)
  expect_equal(is.na(terra::values(basins)), is.na(terra::values(dtm)), ignore_attr = TRUE)
  # Low points are areas of equal elevation with no lower neighbour
  elev <- terra::values(dtm)[, 1]
  land <- !is.na(elev)
  level <- terra::values(terra::patches(dtm, directions = 8, values = TRUE))[, 1]
  lowest <- terra::values(terra::focal(dtm, 3, "min", na.rm = TRUE))[, 1]
  has_lower <- tapply(lowest[land] < elev[land], level[land], any)
  expect_equal(max(terra::values(basins), na.rm = TRUE), sum(!has_lower))
})

test_that("Tpsdownscale reprojects a coarse grid in longitude and latitude", {
  dtmf <- terra::rast(system.file("extdata/dtms/dtmf.tif", package = "mesoclim"))
  dtmf <- terra::aggregate(dtmf, 5, na.rm = TRUE)
  dtmc <- terra::rast(
    nrows = 8, ncols = 8, extent = terra::ext(-5.7, -4.7, 49.7, 50.4), crs = "EPSG:4326",
    vals = rep(c(0, 50, 120, 80), 16)
  )
  rain <- terra::setValues(dtmc, 1:64 / 10)
  tps <- function(r, dtmc) suppressWarnings(Tpsdownscale(r, dtmc, dtmf, fast = FALSE))
  projected <- tps(terra::project(rain, terra::crs(dtmf)), terra::project(dtmc, terra::crs(dtmf)))
  expect_equal(terra::values(tps(rain, dtmc)), terra::values(projected))
})
