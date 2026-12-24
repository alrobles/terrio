# SPDX-FileCopyrightText: Copyright (c) 2026 Qiusheng Wu and Terrio contributors
# SPDX-License-Identifier: MIT

test_that("tr_mosaic() stitches adjacent and overlapping rasters with nodata", {
  r1 <- tr_raster(
    matrix(c(1, 2, 3, 4), 2, 2, byrow = TRUE),
    ext = c(xmin = 0, ymin = 0, xmax = 2, ymax = 2),
    crs = "EPSG:32610",
    nodata = -9999
  )
  r2 <- tr_raster(
    matrix(c(-9999, 20, 30, -9999), 2, 2, byrow = TRUE),
    ext = c(xmin = 1, ymin = 0, xmax = 3, ymax = 2),
    crs = "EPSG:32610",
    nodata = -9999
  )

  m <- tr_mosaic(list(r1, r2))
  expect_s3_class(m, "terrio_rast")
  expect_identical(dim(m), c(2L, 3L, 1L))
  expect_identical(as.numeric(tr_bounds(m)), c(0, 0, 3, 2))
  # Overlap col 2: r2 has nodata at row 1 (keep r1=2) and 30 at row 2 (overwrite r1=4)
  expect_identical(
    as.matrix(m),
    matrix(c(1, 2, 20, 3, 30, NA_real_), 2, 3, byrow = TRUE)
  )
})

test_that("tr_mosaic() supports VRT output, strip-streamed GeoTIFF/COG, and overwrite", {
  t1 <- tempfile(fileext = ".tif")
  t2 <- tempfile(fileext = ".tif")
  vrt <- tempfile(fileext = ".vrt")
  out_tif <- tempfile(fileext = ".tif")
  rds <- tempfile(fileext = ".rds")
  on.exit(unlink(c(t1, t2, vrt, out_tif, rds)), add = TRUE)

  r1 <- tr_raster(matrix(1:4, 2, 2, byrow = TRUE), ext = c(xmin = 0, ymin = 0, xmax = 2, ymax = 2), crs = "EPSG:32610")
  r2 <- tr_raster(matrix(5:8, 2, 2, byrow = TRUE), ext = c(xmin = 2, ymin = 0, xmax = 4, ymax = 2), crs = "EPSG:32610")
  tr_write(r1, t1)
  tr_write(r2, t2)

  mv <- tr_mosaic(c(t1, t2), dst = vrt)
  expect_s3_class(mv, "terrio_rast")
  expect_identical(dim(mv), c(2L, 4L, 1L))
  expect_identical(tr_read(mv), tr_read(tr_mosaic(list(r1, r2))))
  saveRDS(mv, rds)
  expect_identical(tr_read(readRDS(rds)), tr_read(mv))

  # VRT rejects in-memory rasters, creation options, and overwriting a source
  expect_error(tr_mosaic(list(r1, r2), dst = tempfile(fileext = ".vrt")), "path")
  expect_error(tr_mosaic(c(t1, t2), dst = tempfile(fileext = ".vrt"), compress = "DEFLATE"), "creation options")
  expect_error(tr_mosaic(c(t1, t2), dst = t1, format = "VRT", overwrite = TRUE), "overwrite")

  # Strip-streamed GeoTIFF + overwrite guard
  mt <- tr_mosaic(list(tr_raster(t1), tr_raster(t2)), dst = out_tif, compress = "DEFLATE")
  expect_identical(tr_read(mt), tr_read(mv))
  expect_error(tr_mosaic(c(t1, t2), dst = out_tif), "already exists")
  mt2 <- tr_mosaic(c(t1, t2), dst = out_tif, overwrite = TRUE)
  expect_identical(tr_read(mt2), tr_read(mv))
})

test_that("tr_mosaic() supports resolution, res, ext, tap, separate, bands, and cross-CRS", {
  fine <- tr_raster(matrix(1:16, 4, 4, byrow = TRUE), ext = c(xmin = 0, ymin = 0, xmax = 4, ymax = 4), crs = "EPSG:32610")
  coarse <- tr_raster(matrix(10:13, 2, 2, byrow = TRUE), ext = c(xmin = 4, ymin = 0, xmax = 8, ymax = 4), crs = "EPSG:32610")

  expect_identical(as.numeric(tr_res(tr_mosaic(list(fine, coarse), resolution = "highest"))), c(1, 1))
  expect_identical(as.numeric(tr_res(tr_mosaic(list(fine, coarse), resolution = "lowest"))), c(2, 2))
  expect_identical(as.numeric(tr_res(tr_mosaic(list(fine, coarse), res = c(x = 0.5, y = 0.5)))), c(0.5, 0.5))

  tap_m <- tr_mosaic(
    list(fine, coarse),
    resolution = "lowest",
    ext = c(xmin = 0.4, ymin = 0.4, xmax = 7.6, ymax = 3.6),
    target_aligned_pixels = TRUE
  )
  expect_identical(as.numeric(tr_bounds(tap_m)), c(0, 0, 8, 4))

  b2_a <- tr_raster(array(1:8, dim = c(2, 2, 2)), ext = c(xmin = 0, ymin = 0, xmax = 2, ymax = 2), crs = "EPSG:32610")
  b2_b <- tr_raster(array(11:18, dim = c(2, 2, 2)), ext = c(xmin = 2, ymin = 0, xmax = 4, ymax = 2), crs = "EPSG:32610")
  sep <- tr_mosaic(list(b2_a, b2_b), separate = TRUE, bands = 2L)
  expect_identical(dim(sep), c(2L, 4L, 2L))

  wgs <- tr_warp(fine, "EPSG:4326")
  reproj_m <- tr_mosaic(list(fine, wgs), dst_crs = "EPSG:32610")
  expect_identical(tr_crs(reproj_m)$epsg, 32610L)
})

test_that("tr_mosaic() validates invalid inputs", {
  expect_error(tr_mosaic(list()), "at least one")
  r <- tr_raster(matrix(1:4, 2, 2), ext = c(xmin = 0, ymin = 0, xmax = 2, ymax = 2), crs = "EPSG:32610")
  expect_error(tr_mosaic(list(r), format = "GTiff"), "when `dst` is given")
  expect_error(tr_mosaic(list(r), res = c(1, 2)), "named")
})
