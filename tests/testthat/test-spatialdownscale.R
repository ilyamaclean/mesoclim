lw_inputs <- function(elev = 0) {
  dtmc <- terra::rast(matrix(0, 4, 4), extent = terra::ext(0, 4000, 0, 4000), crs = "EPSG:27700")
  dtmf <- terra::rast(matrix(elev, 20, 20), extent = terra::ext(1000, 3000, 1000, 3000), crs = "EPSG:27700")
  tme <- as.POSIXlt(c("2018-05-01", "2018-05-02"), tz = "UTC")
  layers <- function(r, v) {
    out <- c(r * 0 + v[1], r * 0 + v[2])
    terra::time(out) <- as.POSIXct(tme)
    out
  }
  tc <- layers(dtmc, c(10, 12))
  tcf <- layers(dtmf, c(10, 12) - 0.0065 * elev)
  rh <- layers(dtmc, c(70, 80))
  list(
    lwrad = layers(dtmc, c(300, 320)), tc = tc, tcf = tcf, rh = rh,
    rhf = relhumdownscale(rh, tc, tcf, dtmc), tme = tme, dtmf = dtmf, dtmc = dtmc
  )
}

layer_means <- function(r) terra::global(r, "mean", na.rm = TRUE)[[1]]

test_that("lwdownscale reduces longwave with elevation", {
  lwf <- do.call(lwdownscale, c(lw_inputs(950), terrainshade = FALSE))
  change <- (layer_means(lwf) - c(300, 320)) / 9.5
  # Marty et al. (2002): about -2.9 W/m^2 per 100 m
  expect_true(all(change > -3.5 & change < -2.3))
})

test_that("lwdownscale returns coarse values when elevation is unchanged", {
  inputs <- lw_inputs(0)
  lwf <- do.call(lwdownscale, c(inputs, terrainshade = FALSE))
  expect_equal(layer_means(lwf), c(300, 320), tolerance = 1e-6)
  expect_equal(as.numeric(terra::time(lwf)), as.numeric(as.POSIXct(inputs$tme)))
})

test_that("lwdownscale adds longwave emitted by terrain", {
  inputs <- lw_inputs(0)
  lwf <- do.call(lwdownscale, c(inputs, skyview = inputs$dtmf * 0 + 0.75))
  terrain <- 0.97 * 5.67e-8 * (c(10, 12) + 273.15)^4
  expect_equal(layer_means(lwf), 0.75 * c(300, 320) + 0.25 * terrain, tolerance = 1e-6)
})

test_that("lwdownscale accepts arrays and caps emissivity at 1", {
  inputs <- lw_inputs(0)
  arrays <- inputs
  for (v in c("lwrad", "tc", "rh")) arrays[[v]] <- terra::as.array(inputs[[v]])
  expect_equal(
    terra::values(do.call(lwdownscale, arrays)),
    terra::values(do.call(lwdownscale, inputs)),
    ignore_attr = TRUE
  )

  inputs$lwrad <- inputs$lwrad * 2
  lwf <- do.call(lwdownscale, c(inputs, terrainshade = FALSE))
  expect_equal(layer_means(lwf), 5.67e-8 * (c(10, 12) + 273.15)^4, tolerance = 1e-6)
})

test_that("spatialdownscale passes humidity to lwdownscale", {
  climdata <- read_climdata(mesoclim::ukcpinput)
  days <- 1:10
  for (v in names(climdata)) {
    if (inherits(climdata[[v]], "array")) climdata[[v]] <- climdata[[v]][, , days]
    if (inherits(climdata[[v]], "SpatRaster") && v != "dtm") climdata[[v]] <- climdata[[v]][[days]]
  }
  climdata$tme <- climdata$tme[days]
  dtmf <- terra::rast(system.file("extdata/dtms/dtmf.tif", package = "mesoclim"))
  dtmm <- terra::rast(system.file("extdata/dtms/dtmm.tif", package = "mesoclim"))

  mesodat <- suppressMessages(spatialdownscale(
    climdata, mesoclim::ukcp18sst, dtmf, dtmm,
    cad = FALSE, coastal = FALSE, include_tmean = TRUE, terrainshade = FALSE
  ))
  tmean <- .hourtoday(temp_dailytohourly(climdata$tmin, climdata$tmax, climdata$tme), mean)
  expected <- lwdownscale(
    climdata$lwrad, tmean, mesodat$tmean, climdata$relhum,
    mesodat$relhum, climdata$tme, dtmf, climdata$dtm, terrainshade = FALSE
  )
  expect_equal(terra::values(mesodat$lwrad), terra::values(expected),
    ignore_attr = TRUE, tolerance = 1e-5
  )
})
