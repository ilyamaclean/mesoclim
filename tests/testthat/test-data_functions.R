hourly_climdata <- function(sunshine) {
  tme <- as.POSIXlt(as.POSIXct("2018-06-21", tz = "UTC") + 3600 * 0:47)
  dtm <- terra::rast(matrix(50, 3, 4), extent = terra::ext(180000, 220000, 30000, 60000), crs = "EPSG:27700")
  layers <- function(v) array(rep(rep_len(v, 48), each = 12), dim = c(3, 4, 48))
  ll <- .latlongfromrast(dtm)
  clear <- clearskyrad(.jday(tme), tme$hour, ll$lat, ll$long)
  c(
    list(dtm = dtm, tme = tme, windheight_m = 10, tempheight_m = 2),
    lapply(list(
      temp = 15, relhum = 80, pres = 101, prec = 0, lwrad = 320, windspeed = 5, winddir = 200,
      cloud = 0, swrad = sunshine(clear)
    ), layers)
  )
}

test_that("checkinputs only warns about hourly radiation above clear-sky values", {
  check <- function(sunshine) {
    invisible(capture.output(checkinputs(hourly_climdata(sunshine), "hour", plots = FALSE)))
  }
  expect_no_warning(check(function(clear) 0.7 * clear))
  expect_snapshot(check(function(clear) clear + 100))
})
