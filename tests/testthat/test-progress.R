test_that("verbose progress counts shared locations and leaves results unchanged", {
  d <- data.frame(x = rep(1:20, 2), y = 0, case = rep(1:2, each = 20),
                  a = rep(1:20, 2), b = rep(20:1, 2))
  run <- function(x, verbose, ...) seg(x,
    list(group = seg_categorical(c("a", "b"))), coords = c("x", "y"),
    bands = c(0, 2), verbose = verbose, ...)
  for (cases in list(NULL, "case")) {
    quiet_output <- capture.output(quiet <- run(d, FALSE, case = cases))
    messages <- capture.output(
      progress <- capture.output(loud <- run(d, TRUE, case = cases)),
      type = "message")
    expect_length(quiet_output, 0)
    expect_equal(progress, paste0("Progress: ", seq(10, 100, 10), "%"))
    expect_true(any(grepl(paste0("Processing 20 locations across ",
      if (is.null(cases)) 1 else 2, " case"), messages)))
    expect_equal(loud$analyses, quiet$analyses)
    expect_equal(loud$cases, quiet$cases)
  }
  progress <- capture.output(suppressMessages(run(d[1:2, ], TRUE)))
  expect_equal(progress[grepl("^Progress:", progress)],
               paste0("Progress: ", seq(10, 100, 10), "%"))
})
