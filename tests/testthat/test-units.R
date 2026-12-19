test_that("observation weights and distance kernels act independently", {
  d <- data.frame(id = c(1, 1, 2, 2), x = 1:4, y = 0, g = c("A", "B"),
                  w = c(3, 1, 3, 1), v = c(1, 4, 1, 4))
  vars <- list(first = seg_categorical("g"), second = seg_categorical("g", weight = "v"))
  spatial <- seg(d, vars, coords = c("x", "y"), bands = 4,
                 weight = "w", kernel = "uniform", output = "full")
  expect_equal(spatial$kernel, "uniform")
  expect_equal(spatial$analyses$first$env[[1]][, "A"], rep(.75, 4))
  expect_equal(spatial$analyses$second$env[[1]][, "A"], rep(.2, 4))
  units <- suppressMessages(seg(d, vars, unit = "id", output = "full"))
  expect_equal(units$analyses$first$env[[1]][, "A"], rep(.5, 2))
  expect_equal(units$analyses$second$env[[1]][, "A"], rep(.2, 2))
  expect_null(units$population)
})

test_that("conventional count rows match microdata and weighted long records", {
  counts <- data.frame(A = c(8, 2), B = c(2, 8))
  long <- data.frame(school = rep(c("west", "east"), each = 2),
                     group = c("A", "B"), n = c(8, 2, 2, 8))
  people <- long[rep(seq_len(nrow(long)), long$n), ]
  wide <- suppressMessages(seg(counts, c("A", "B"), output = "full"))
  expect_equal(wide$analyses[[1]]$indices$overall$d, 0.6, ignore_attr = TRUE)
  expect_equal(wide$diagnostics$focal_searches, 0)
  expect_null(wide$coords)
  expect_equal(wide$neighbors$space, "conventional")
  expect_error(sf::st_as_sf(wide), "No stored geometry")
  variants <- suppressMessages(list(
    seg(people, "group", unit = "school", output = "full"),
    seg(long, "group", unit = 1, weight = "n", output = "full"),
    seg(long, list(g = seg_categorical("group", weight = "n")),
        unit = "school", output = "full")
  ))
  for (result in variants) {
    expect_equal(result$analyses[[1]]$indices, wide$analyses[[1]]$indices)
    expect_equal(result$analyses[[1]]$env, wide$analyses[[1]]$env)
    env <- as.data.frame(result, what = "env")
    expect_equal(env$unit, long$school[c(1, 3)][env$location])
  }
  duplicate <- suppressMessages(seg(rbind(counts, counts), c("A", "B"),
                                    output = "full"))
  expect_equal(duplicate$site, 1:4)
})

test_that("units preserve exact ranks and ordinal distributions within cases", {
  d <- data.frame(year = rep(1:2, c(6, 4)), id = c(1:3, 1:3, 3:2, 3:2),
                  status = ordered(rep(1:2, 5)), income = 1:10)
  vars <- list(status = seg_ordinal("status"), income = seg_continuous("income"))
  result <- suppressMessages(seg(d, vars, unit = "id", case = "year",
    output = "full", keep_scores = TRUE, keep_contributions = TRUE))
  for (k in 1:2) {
    part <- d[d$year == k, ]
    spatial <- seg(transform(part, y = 0), vars, coords = c("id", "y"),
      bands = 0, output = "full", keep_scores = TRUE, keep_contributions = TRUE)
    expect_equal(result$cases[[k]]$analyses, spatial$analyses)
    expect_equal(result$cases[[k]]$unit, unique(part$id))
  }
  for (what in c("scores", "contributions", "env")) {
    tab <- as.data.frame(result, what = what)
    expect_setequal(tab$unit[tab$case == 2], 2:3)
  }
})

test_that("coordinate-free input requires meaningful units", {
  d <- data.frame(a = 1:3, b = 3:1, id = c("a", "b", NA))
  vars <- list(g = seg_categorical(c("a", "b")))
  expect_error(seg(d, list(g = seg_categorical("a"))), "Supply 'unit'")
  expect_error(seg(d, vars, unit = "id"), "Unit IDs")
  expect_error(seg(d, vars, unit = "id", coords = c("a", "b")), "single table")
  expect_error(seg(d, vars, bands = 2), "Conventional units")
  expect_error(seg(d, vars, neighbors = "knn"), "Conventional units")
  expect_error(seg(d, vars, kernel = "inverse"), "Conventional units")
})
