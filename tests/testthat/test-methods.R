test_that("methods share environments and match independent categorical calculations", {
  d <- data.frame(x = c(0, 1, 2, 6), y = 0, a = c(9, 0, 2, 7),
                  b = c(1, 2, 3, 0), c = c(0, 4, 1, 2))
  vars <- c("a", "b", "c")
  run <- function(...) seg(d, list(g = seg_categorical(vars)), coords = c("x", "y"),
                            bands = c(0, 1.5), kernel = "uniform", ...)
  all <- run(method = "all", output = "full", keep_contributions = TRUE)
  expect_equal(all$diagnostics$focal_searches, nrow(d))
  expect_equal(all$diagnostics$local_environments, 2 * nrow(d))
  expect_equal(all$method, c("dispersion", "variation_ratio", "divergence"))
  expect_equal(run()$method, "dispersion")
  expect_equal(as.data.frame(all, what = "exposure"), as.data.frame(run(), what = "exposure"))
  expect_equal(as.data.frame(all, what = "env"), as.data.frame(run(output = "full"), what = "env"))
  a <- all$analyses$g
  for (method in all$method) {
    fit <- a$by_method[[method]]
    for (b in 1:2) {
      ref <- categorical_reference(d[vars], a$env[[b]], method)
      for (key in c("h", "r", "s", "d")) {
        expect_equal(unname(fit$indices$overall[[key]][b]), ref$overall[[key]], tolerance = 1e-12)
        expect_equal(fit$indices$pairwise[[key]][[b]], ref$pairwise[[key]][[1]], tolerance = 1e-12)
      }
    }
    for (what in c("indices", "pairwise", "contributions")) {
      rows <- as.data.frame(all, what = what)
      actual <- rows[rows$method == method, -1]
      rownames(actual) <- NULL
      expect_equal(actual, as.data.frame(run(method = method, keep_contributions = TRUE),
                                         what = what))
    }
  }
  expect_error(run(method = "unknown"), "method")
  expect_equal(run(method = c("divergence", "dispersion"))$method,
               c("divergence", "dispersion"))
})

test_that("ordered dispersion and divergence integrate on the regional rank axis", {
  counts <- cbind(a = c(10, 0, 2, 1), b = c(3, 1, 0, 3), c = c(0, 6, 3, 1))
  d <- data.frame(x = c(1, 2, 3, 8), y = 0, counts)
  vars <- colnames(counts)
  result <- seg(d, list(o = seg_ordinal(vars), exact = seg_continuous(vars, scores = 1:3),
                        bins = seg_continuous(vars, representation = "intervals")),
                coords = c("x", "y"), bands = 1, kernel = "uniform",
                method = "all", keep_contributions = TRUE)
  alpha <- rowSums(counts) / sum(counts)
  P <- colSums(counts) / sum(counts)
  Q <- cumsum(P)
  z <- Q - P / 2
  local <- (abs(outer(d$x, d$x, "-")) <= 1) %*% counts
  C <- t(apply(local / rowSums(local), 1, cumsum))
  C[, 3] <- 1
  V <- list(h = function(x) -x * log(pmax(x, 1e-30)) - (1-x) * log(pmax(1-x, 1e-30)),
            r = function(x) x * (1-x), s = function(x) 2 * sqrt(x * (1-x)))
  slope <- list(h = function(x) log((1-x) / x), r = function(x) 1-2*x,
                s = function(x) (1-2*x) / sqrt(x*(1-x)))
  for (name in names(result$analyses)) {
    for (method in result$method) {
      a <- result$analyses[[name]]$by_method[[method]]
      expect_null(a$indices$overall$d)
      expect_null(a$contributions$overall$d)
      expect_length(a$indices$pairwise$d, 1)
      for (key in names(V)) {
        f <- V[[key]]
        component <- function(q, denominator) {
          p <- if (name == "bins") {
            apply(C, 1, function(row) approx(c(0, Q), c(0, row), q)$y)
          } else C[, match(q, Q)]
          mu <- sum(alpha * p)
          ref <- if (method == "dispersion") mu else q
          if (denominator) return(f(ref))
          correction <- if (method == "divergence") slope[[key]](q) * (mu-q) else 0
          f(ref) - sum(alpha * f(p)) + correction
        }
        total <- function(denominator) {
          fun <- Vectorize(function(q) component(q, denominator))
          if (name != "bins") {
            widths <- if (name == "exact") diff(z) else 1
            return(sum(widths * fun(Q[1:2])))
          }
          sum(mapply(function(l, r) integrate(fun, l, r, rel.tol = 1e-9,
                                              abs.tol = 1e-11)$value,
                     c(0, Q[1:2]), Q))
        }
        expected <- total(FALSE) / total(TRUE)
        expect_equal(a$indices$overall[[key]][[1]], expected, tolerance = 1e-8)
        expect_equal(sum(a$contributions$overall[[key]][[1]]), expected, tolerance = 1e-8)
      }
    }
  }
  expect_error(seg(d, list(o = seg_ordinal(vars)), measures = "dissimilarity",
                   scope = "overall"), "pairwise")
})
