test_that("the renamed public and private interfaces are distinct", {
  exports <- getNamespaceExports("segcetera")
  expect_true(all(c("seg", "seg_choose_backend", "seg_default_bands") %in% exports))
  expect_false(any(c("seg_measure", "seg_search", ".seg_choose_backend",
    ".seg_default_bands") %in% exports))
  expect_true(is.function(getFromNamespace(".seg_choose_backend", "segcetera")))
  expect_true(is.function(getFromNamespace(".seg_default_bands", "segcetera")))
  d <- data.frame(x = c(0, 1, 2), y = 0, g = c("a", "b", "a"))
  result <- segcetera::seg(d, list(g = seg_categorical("g")),
    coords = c("x", "y"), bands = 1.01)
  expect_s3_class(result, "seg_result")
  expect_identical(deparse(result$call[[1]]), "segcetera::seg")
})
