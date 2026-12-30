lw_hourly_inputs <- function(start = "2018-05-01") {
  tme <- as.POSIXlt(seq(as.POSIXct(start, tz = "UTC"), by = "day", length.out = 4))
  hours <- 0:95
  to_array <- function(v) aperm(array(v, c(length(v), 2, 2)), c(2, 3, 1))
  list(
    lw = to_array(c(280, 300, 320, 340)),
    hrtemps = to_array(10 + 5 * sin((hours - 9) * pi / 12)),
    hrrh = to_array(75 - 15 * sin((hours - 9) * pi / 12)),
    tme = tme
  )
}

daily_means <- function(x) colMeans(matrix(x, nrow = 24))

test_that("lw_dailytohourly preserves daily means", {
  inputs <- lw_hourly_inputs()
  hrlw <- do.call(lw_dailytohourly, inputs)
  expect_equal(dim(hrlw), c(2, 2, 96))
  expect_equal(daily_means(hrlw[1, 2, ]), c(280, 300, 320, 340))
})

test_that("lw_dailytohourly uses the same clear-sky emissivity as lwdownscale", {
  # 10 deg C and 80% humidity: ea = 978.9 Pa, emissivity = 0.747
  hrlw <- lw_dailytohourly(300, rep(10, 24), rep(80, 24), adjust = FALSE)
  expect_equal(as.vector(hrlw), rep(0.747 * 5.67e-8 * 283.15^4, 24), tolerance = 1e-3)

  # Constant cloud effect within each day
  inputs <- lw_hourly_inputs()
  adjusted <- do.call(lw_dailytohourly, inputs)
  clear <- do.call(lw_dailytohourly, c(inputs, adjust = FALSE))
  expect_equal(clear, .clearskyem(inputs$hrtemps, inputs$hrrh) * .lwup(inputs$hrtemps, em = 1))
  ratio <- matrix((adjusted / clear)[1, 1, ], nrow = 24)
  expect_equal(ratio, matrix(ratio[1, ], 24, 4, byrow = TRUE))
})

test_that("lw_dailytohourly returns all hours across a year boundary", {
  inputs <- lw_hourly_inputs("2018-12-30")
  hrlw <- do.call(lw_dailytohourly, inputs)
  expect_equal(dim(hrlw), c(2, 2, 96))

  rasters <- inputs
  for (v in c("lw", "hrtemps", "hrrh")) rasters[[v]] <- terra::rast(inputs[[v]])
  hrlwr <- do.call(lw_dailytohourly, rasters)
  expect_equal(terra::as.array(hrlwr), hrlw, ignore_attr = TRUE)
  expect_equal(
    as.numeric(terra::time(hrlwr)),
    as.numeric(as.POSIXct("2018-12-30", tz = "UTC")) + 3600 * 0:95
  )
})

test_that("lw_dailytohourly gives the same values for vectors and arrays", {
  inputs <- lw_hourly_inputs()
  vectors <- inputs
  for (v in c("lw", "hrtemps", "hrrh")) vectors[[v]] <- inputs[[v]][1, 1, ]
  expect_equal(
    as.vector(do.call(lw_dailytohourly, vectors)),
    do.call(lw_dailytohourly, inputs)[1, 1, ]
  )
})

test_that("temp_dailytohourly uses each cell's own coordinates", {
  r <- terra::rast(terra::ext(0, 600000, 0, 1200000), res = c(200000, 240000), crs = "EPSG:27700")
  tme <- as.POSIXlt(seq(as.POSIXct("2018-06-19", tz = "UTC"), by = "day", length.out = 3))
  tmn <- c(r, r, r)
  terra::values(tmn) <- 8 + seq_len(terra::ncell(r) * 3) / 10
  tmx <- tmn + 10
  hourly <- temp_dailytohourly(tmn, tmx, tme = tme)

  ll <- terra::project(terra::crds(r, na.rm = FALSE), "EPSG:27700", "EPSG:4326")
  expected <- t(sapply(seq_len(terra::ncell(r)), function(i) {
    temp_dailytohourly(as.numeric(tmn[i]), as.numeric(tmx[i]), tme, lat = ll[i, 2], long = ll[i, 1])
  }))
  expect_equal(terra::values(hourly), expected, ignore_attr = TRUE, tolerance = 1e-6)
})

day_range <- function(x) apply(matrix(x, nrow = 24), 2, range)
midnight_steps <- function(x) abs(diff(x))[24 * seq_len(length(x) / 24 - 1)]
days_from <- function(start, n) as.POSIXlt(seq(as.POSIXct(start, tz = "UTC"), by = "day", length.out = n))

test_that("temp_dailytohourly matches daily extremes without jumps", {
  tmn <- c(4, 9, 3, 8, 10, 5)
  tmx <- c(12, 16, 11, 19, 14, 13)
  # Includes places where dawn or the warmest hour falls on another UTC day, and polar day and night
  for (start in c("2018-06-19", "2018-12-19", "2018-03-19")) {
    for (lat in c(-70, -35, 0, 50, 60, 66, 75)) {
      for (long in c(-170, -120, -5, 60, 95, 150)) {
        hourly <- temp_dailytohourly(tmn, tmx, days_from(start, 6), lat = lat, long = long)
        label <- paste(start, lat, long)
        expect_equal(day_range(hourly), rbind(tmn, tmx), ignore_attr = TRUE, label = label)
        # With small changes between days, no hour should differ much from the next
        settled <- 6 + tmn / 10
        hourly <- temp_dailytohourly(settled, settled + 8, days_from(start, 6), lat = lat, long = long)
        expect_lt(max(abs(diff(hourly))), 4.5, label = label)
      }
    }
  }
  steps <- midnight_steps(temp_dailytohourly(tmn, tmx, days_from("2018-05-01", 6), 50, -5))
  expect_lt(max(steps), 1)
})

test_that("temp_dailytohourly leaves only missing days empty", {
  tmn <- c(4, 9, NA, 8, 10)
  tmx <- c(12, 16, 11, 19, 14)
  tme <- days_from("2018-05-01", 5)
  hourly <- matrix(temp_dailytohourly(tmn, tmx, tme, 50, -5), nrow = 24)
  expect_equal(colSums(is.na(hourly)), c(0, 0, 24, 0, 0))
  expect_equal(apply(hourly[, -3], 2, range), rbind(tmn, tmx)[, -3], ignore_attr = TRUE)
})

test_that("temp_dailytohourly handles equal minimum and maximum temperatures", {
  tmn <- terra::rast(matrix(8, 2, 2), extent = terra::ext(170000, 190000, 30000, 50000), crs = "EPSG:27700")
  tmn <- c(tmn, tmn + 1)
  hourly <- terra::values(temp_dailytohourly(tmn, tmn, tme = days_from("2018-05-01", 2)))
  expect_equal(hourly, matrix(rep(c(8, 9), each = 96), 4), ignore_attr = TRUE)
})

test_that("temp_dailytohourly is close to hourly ERA5 temperatures", {
  era5 <- terra::rast(system.file("extdata/era5raw/era5_sample.nc", package = "mesoclim"), "t2m")
  xy <- terra::crds(era5[[1]], na.rm = FALSE)
  observed <- terra::values(era5) - 273.15
  tme <- as.POSIXlt(terra::time(era5)[seq(1, 744, 24)], tz = "UTC")
  modelled <- t(sapply(seq_len(nrow(xy)), function(i) {
    daily <- day_range(observed[i, ])
    temp_dailytohourly(daily[1, ], daily[2, ], tme, lat = xy[i, 2], long = xy[i, 1])
  }))
  expect_lt(sqrt(mean((modelled - observed)^2)), 0.95)
  expect_lt(max(apply(modelled, 1, midnight_steps)), 1)
})
