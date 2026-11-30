test_that("radius selection switches above exactly 1,000 unique sites", {
  square <- expand.grid(x = 0:39, y = 0:39)
  hex <- expand.grid(x = 0:49, y = 0:49)
  hex <- hex[(hex$x + hex$y) %% 2 == 0, ]
  hex$y <- hex$y * sqrt(3)
  set.seed(45)
  irregular <- data.frame(x = runif(1200), y = runif(1200))
  for (points in list(square, hex, irregular)) {
    for (n in c(999L, 1000L)) {
      choice <- seg_choose_backend(points[seq_len(n), ])
      expect_identical(choice$search, "brute")
      expect_equal(choice$n_points, n)
      expect_null(choice$layout)
    }
  }
  expect_identical(seg_choose_backend(square[1:1001, ])$search, "grid")
  expect_identical(seg_choose_backend(hex[1:1001, ])$search, "grid")
  expect_identical(seg_choose_backend(irregular[1:1001, ])$search, "boost")
  repeated <- square[rep(1:1000, each = 3), ]
  expect_identical(seg_choose_backend(repeated)$search, "brute")
  expect_equal(seg_choose_backend(repeated)$n_points, 1000L)
})

test_that("small radius inputs bypass grid detection", {
  points <- data.frame(x = c(0, .2, 1), y = c(0, .1, 1))
  expect_identical(seg_choose_backend(points, grid_size = 1)$search, "brute")
  expect_error(seg_choose_backend(points, neighbors = "knn", grid_size = 1), "rectangular lattice")
})

test_that("kNN uses layout at every size and other lattices are irregular", {
  square <- expand.grid(x = 0:9, y = 0:9)
  hex <- square[(square$x + square$y) %% 2 == 0, ]
  hex$y <- hex$y * sqrt(3)
  for (points in list(square, hex)) {
    choice <- seg_choose_backend(points, neighbors = "knn")
    expect_identical(choice$search, "grid")
    expect_true(choice$layout %in% c("square", "hex"))
  }
  expect_identical(seg_choose_backend(transform(hex, x = x + 1e5, y = y - 2e5),
    neighbors = "knn")$layout, "hex")
  expect_identical(seg_choose_backend(square[-c(1, 30, 80), ], neighbors = "knn")$layout, "square")
  expect_identical(seg_choose_backend(transform(square, y = y * 2),
    neighbors = "knn")$search, "boost")
  expect_identical(seg_choose_backend(data.frame(x = 0:9, y = 0),
    neighbors = "knn")$layout, "irregular")
  expect_identical(seg_choose_backend(matrix(c(0, 0), 1), neighbors = "knn")$search, "boost")
  angle <- .23
  rotated <- as.matrix(square) %*% matrix(c(cos(angle), sin(angle),
    -sin(angle), cos(angle)), 2)
  expect_identical(seg_choose_backend(rotated, neighbors = "knn")$search, "boost")
  sf_points <- sf::st_as_sf(square, coords = c("x", "y"))
  expect_identical(seg_choose_backend(sf_points, neighbors = "knn")$layout, "square")
  before <- .Random.seed
  seg_choose_backend(square, neighbors = "knn")
  expect_identical(.Random.seed, before)
  for (size in list(0, -1, NA_real_, Inf, "one", 1:3, numeric()))
    expect_error(seg_choose_backend(square, grid_size = size), "positive finite")
})

test_that("auto agrees with explicit backends for radius and kNN", {
  small <- expand.grid(x = 0:3, y = 0:3)
  large <- expand.grid(x = 0:32, y = 0:32)
  hex <- expand.grid(x = 0:47, y = 0:47)
  hex <- hex[(hex$x + hex$y) %% 2 == 0, ]
  hex$y <- hex$y * sqrt(3)
  set.seed(16)
  irregular <- data.frame(x = runif(1100, 0, 32), y = runif(1100, 0, 32))
  for (d in list(small, large, hex, irregular)) {
    d$g <- rep(c("a", "b", "c"), length.out = nrow(d))
    vars <- list(g = seg_categorical("g"))
    for (mode in c("radius", "knn")) {
      choice <- seg_choose_backend(d, coords = c("x", "y"), neighbors = mode)
      measure <- function(search) seg(d, vars, coords = c("x", "y"),
        bands = if (mode == "radius") c(1.01, 3.01) else c(1, 5),
        neighbors = mode, search = search, output = "full")
      automatic <- measure("auto")
      expect_identical(automatic$neighbors$engine, choice$search)
      expect_identical(automatic$neighbors$selection$layout, choice$layout)
      expect_equal(automatic$analyses, measure(choice$search)$analyses, tolerance = 1e-11)
    }
    expect_error(seg(d, vars, coords = c("x", "y"), bands = 1,
      search = "optimal"), "should be one of")
  }
})

test_that("surfaces and shared cases use the size of the prepared support", {
  d <- sf::st_sf(a = c(10, 20), b = c(20, 10), geometry = sf::st_make_grid(
    sf::st_as_sfc(sf::st_bbox(c(xmin = 0, ymin = 0, xmax = 20, ymax = 20))),
    n = c(2, 1)))
  for (dimension in c(10, 32)) {
    r <- seg(d, list(g = seg_categorical(c("a", "b"))), bands = 1.01,
      surface = "grid", nrow = dimension, ncol = dimension)
    expect_identical(r$neighbors$engine, if (dimension == 10) "brute" else "grid")
    expect_equal(r$neighbors$selection$n_points, dimension^2)
  }
  points <- expand.grid(x = 0:39, y = 0:39)
  for (n in c(1000, 1001)) {
    d <- points[seq_len(n), ]
    d$g <- rep(c("a", "b"), length.out = n)
    cases <- rbind(transform(d, period = 1), transform(d, period = 2))
    r <- seg(cases, list(g = seg_categorical("g")), coords = c("x", "y"),
      case = "period", bands = 1.01)
    expect_equal(r$neighbors$selection$n_points, n)
    expect_identical(r$neighbors$engine, if (n <= 1000) "brute" else "grid")
    expect_equal(r$diagnostics$focal_searches, n)
  }
})

test_that("networks retain Boost traversal independently of the threshold", {
  network <- seg_network(data.frame(from = 1:3, to = 2:4))
  d <- data.frame(node = 1:4, g = c("a", "b", "a", "b"))
  for (mode in c("radius", "knn")) {
    r <- seg(d, list(g = seg_categorical("g")), network = network,
      node_id = "node", bands = 1, neighbors = mode)
    expect_identical(r$neighbors$engine, "boost")
  }
})
