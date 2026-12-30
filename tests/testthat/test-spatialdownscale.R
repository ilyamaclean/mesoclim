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

sw_inputs <- function(relief = 1, days = 3) {
  climdata <- read_climdata(mesoclim::ukcpinput)
  tme <- as.POSIXlt(climdata$tme)[seq_len(days)]
  swrad <- .rast(.is(climdata$swrad)[, , seq_len(days)], climdata$dtm)
  terra::time(swrad) <- as.POSIXct(tme)
  dtmf <- terra::rast(system.file("extdata/dtms/dtmf.tif", package = "mesoclim"))
  list(swrad = swrad, tme = tme, dtmf = terra::aggregate(dtmf, 4) * relief, dtmc = climdata$dtm)
}

test_that("daily shortwave matches the hourly route on gentle and steep terrain", {
  for (relief in c(1, 8)) {
    inputs <- sw_inputs(relief)
    daily <- do.call(swdownscale, c(inputs, terrainshade = TRUE))
    hourly_inputs <- inputs
    hourly_inputs$swrad <- swrad_dailytohourly(inputs$swrad, tme = inputs$tme)
    hourly_inputs$tme <- as.POSIXlt(terra::time(hourly_inputs$swrad))
    hourly <- do.call(swdownscale, c(hourly_inputs, terrainshade = TRUE))
    rmse <- function(a, b) sqrt(mean((terra::values(a) - terra::values(.hourtoday(b)))^2, na.rm = TRUE))
    expect_lt(rmse(daily$drf, hourly$drf), 2)
    expect_lt(rmse(daily$swf, hourly$swf), 2)
  }
})

test_that("swdownscale keeps radiation above the clear-sky value", {
  inputs <- sw_inputs()
  inputs$dtmf <- inputs$dtmf * 0
  inputs$dtmc <- inputs$dtmc * 0
  inputs$swrad <- inputs$swrad * 0 + 500
  terra::time(inputs$swrad) <- as.POSIXct(inputs$tme)
  expect_equal(layer_means(do.call(swdownscale, inputs)$swf), rep(500, 3), tolerance = 0.005)
  shaded <- do.call(swdownscale, c(inputs, terrainshade = TRUE))
  expect_equal(layer_means(shaded$swf), rep(500, 3), tolerance = 0.01)
})

test_that("swdownscale uses a supplied sky view", {
  inputs <- sw_inputs()
  full <- do.call(swdownscale, c(inputs, terrainshade = TRUE, skyview = inputs$dtmf * 0 + 1))
  half <- do.call(swdownscale, c(inputs, terrainshade = TRUE, skyview = inputs$dtmf * 0 + 0.5))
  expect_equal(terra::values(half$drf), terra::values(full$drf) / 2, ignore_attr = TRUE)
})

# Clear, calm weather over a valley, with sunshine from 06:00 to 17:00 if hourly
drainage_inputs <- function(tme, wind, swrad, temps) {
  dtmc <- terra::rast(matrix(100, 4, 4), extent = terra::ext(0, 4000, 0, 4000), crs = "EPSG:27700")
  valley <- outer(20:1, abs(1:20 - 10.5), function(i, j) 2 * i + 15 * j)
  dtmf <- terra::rast(valley, extent = terra::ext(1000, 3000, 1000, 3000), crs = "EPSG:27700")
  layers <- function(v) {
    out <- terra::rast(array(rep(rep_len(v, length(tme)), each = 16), dim = c(4, 4, length(tme))),
      extent = terra::ext(dtmc), crs = terra::crs(dtmc)
    )
    terra::time(out) <- as.POSIXct(tme)
    out
  }
  climdata <- c(
    list(dtm = dtmc, tme = tme, windheight_m = 2, tempheight_m = 1.5),
    lapply(temps, layers),
    lapply(list(relhum = 80, pres = 101, lwrad = 310, swrad = swrad, windspeed = wind, winddir = 180), layers)
  )
  list(climdata = climdata, dtmf = dtmf, basins = dtmf * 0 + 1)
}

hourly_drainage <- function(wind) {
  tme <- as.POSIXlt(as.POSIXct("2018-05-01", tz = "UTC") + 3600 * 0:23)
  x <- drainage_inputs(tme, wind, ifelse(0:23 %in% 6:17, 300, 0), list(temp = 15))
  run <- function(cad) temphrly_downscale(x$climdata, NA, x$dtmf, NA, x$basins, cad = cad, coastal = FALSE)
  terra::global(run(TRUE) - run(FALSE), "min", na.rm = TRUE)[[1]]
}

test_that("hourly cold-air drainage only occurs without strong sunshine", {
  cooling <- hourly_drainage(0.5)
  daytime <- 0:23 %in% 6:17
  expect_equal(cooling[daytime], rep(0, 12))
  expect_true(all(cooling[!daytime] < -0.05))
  expect_equal(hourly_drainage(3), rep(0, 24))
})

test_that("cold-air drainage tests wind at the output temperature height", {
  # Drainage occurs below about 1.14 m/s at 2 m in these conditions
  expect_lt(hourly_drainage(1.05)[1], -0.05)
  tme <- as.POSIXlt(c("2018-05-01", "2018-05-02"), tz = "UTC")
  x <- drainage_inputs(tme, 1.05, 200, list(tmin = 15, tmax = 20))
  run <- function(cad) {
    tempdaily_downscale(x$climdata, NA, NA, x$dtmf, NA, x$basins, NA, cad = cad, coastal = FALSE)$tmin
  }
  expect_lt(terra::global(run(TRUE) - run(FALSE), "min", na.rm = TRUE)[1, 1], -0.05)
})

test_that("winddownscale uses wind direction at the centre of the fine grid", {
  grid <- function(v, n, e) terra::rast(matrix(v, n, n), extent = terra::ext(e), crs = "EPSG:27700")
  dtmc <- grid(0, 4, c(0, 4000, 0, 4000))
  dtmf <- grid(0, 10, c(2500, 3500, 2500, 3500))
  # Coefficients identify the direction sector: 1 = N, 2 = NE ... 8 = NW
  sector <- function(direction, speed = 5) {
    wind <- c(dtmc * 0 + speed, dtmc * 0 + speed)
    terra::time(wind) <- as.POSIXct(c("2018-05-01", "2018-05-02"), tz = "UTC")
    wca <- array(rep(1:8, each = 100), dim = c(10, 10, 8))
    out <- winddownscale(wind, c(direction, direction), dtmf, dtmf, dtmc, wca = wca, zi = 2, zo = 2)
    layer_means(out / 5)[1]
  }
  # Mean direction either side of north
  expect_equal(sector(grid(rep(c(350, 10), 8), 4, c(0, 4000, 0, 4000))), 1)
  # Local rather than regional direction
  west_east <- grid(rep(c(180, 180, 90, 90), each = 4), 4, c(0, 4000, 0, 4000))
  expect_equal(sector(west_east), 3)
  # Missing at the centre
  missing <- grid(rep(c(350, 10), 8), 4, c(0, 4000, 0, 4000))
  missing[terra::cellFromXY(missing, cbind(c(2500, 3500, 2500, 3500), c(2500, 2500, 3500, 3500)))] <- NA
  expect_equal(sector(missing), 1)
})
