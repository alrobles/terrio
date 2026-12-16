# SPDX-FileCopyrightText: Copyright (c) 2026 Qiusheng Wu and Terrio contributors
# SPDX-License-Identifier: MIT

test_that("wk::as_wkb() keeps each feature's coordinates, order and CRS", {
  skip_if_not_installed("wk")
  v <- tr_vect(c("POINT (-99.13 19.43)", "LINESTRING (0 0, 1 2)", "POINT (10 20)"),
               crs = "EPSG:4326")
  w <- wk::as_wkb(v)
  expect_s3_class(w, "wk_wkb")
  expect_identical(length(w), 3L)
  expect_identical(
    as.character(wk::as_wkt(w)),
    c("POINT (-99.13 19.43)", "LINESTRING (0 0, 1 2)", "POINT (10 20)")
  )
  expect_identical(tr_crs(as_terrio(w))$epsg, 4326L)
})

test_that("wk functions built on wk_handle() read a terrio_vect directly", {
  skip_if_not_installed("wk")
  v <- tr_vect(c("POINT (1 2)", "POINT (3 5)"), crs = "EPSG:3857")
  coords <- wk::wk_coords(v)
  expect_identical(coords$x, c(1, 3))
  expect_identical(coords$y, c(2, 5))
  bb <- unclass(wk::wk_bbox(v))
  expect_identical(c(bb$xmin, bb$ymin, bb$xmax, bb$ymax), c(1, 2, 3, 5))
  expect_false(is.null(wk::wk_crs(v)))
})

test_that("a layer without a CRS gives wk no CRS", {
  skip_if_not_installed("wk")
  v <- tr_vect("POINT (1 2)")
  expect_null(wk::wk_crs(v))
  expect_null(wk::wk_crs(wk::as_wkb(v)))
})

test_that("as_terrio() reads wkb, wkt and xy vectors with their coordinates and CRS", {
  skip_if_not_installed("wk")
  from_wkt <- as_terrio(wk::wkt(c("POINT (1 2)", "POINT (3 4)"), crs = "EPSG:4326"))
  expect_s3_class(from_wkt, "terrio_vect")
  expect_identical(dim(from_wkt)[1L], 2L)
  expect_identical(tr_crs(from_wkt)$epsg, 4326L)
  expect_identical(as.character(wk::as_wkt(from_wkt)), c("POINT (1 2)", "POINT (3 4)"))

  from_xy <- as_terrio(wk::xy(c(10, 30), c(20, 40)))
  expect_identical(wk::wk_coords(from_xy)$x, c(10, 30))
  expect_identical(wk::wk_coords(from_xy)$y, c(20, 40))
  expect_true(isTRUE(tr_crs(from_xy)$is_empty))

  from_wkb <- as_terrio(wk::as_wkb(wk::wkt("LINESTRING (0 0, 5 5)")))
  expect_identical(as.character(wk::as_wkt(from_wkb)), "LINESTRING (0 0, 5 5)")
})

test_that("missing geometries stay missing and aligned through wk", {
  skip_if_not_installed("wk")
  v <- tr_vect(c(NA_character_, "POINT (1 2)"), attrs = data.frame(id = 1:2))
  w <- wk::as_wkb(v)
  expect_identical(is.na(w), c(TRUE, FALSE))
  expect_identical(as.character(wk::as_wkt(w))[2L], "POINT (1 2)")

  back <- as_terrio(w)
  expect_identical(dim(back)[1L], 2L)
  expect_identical(is.na(wk::as_wkb(back)), c(TRUE, FALSE))
})
