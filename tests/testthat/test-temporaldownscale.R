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
