# Shared-case reuse: compare one batched call with separate measurements.
library(segcetera)
library(bench)

N <- 2500L
case_count <- 4L
iterations <- 3L
seed <- 2026L
radius_bands <- c(50, 100, 200) * (1 + 1e-10)
knn_bands <- c(10, 100, 300)
note <- "Shared geography: batched cases versus separate calls"

sourced <- if (sys.nframe() > 0L) sys.frame(1L)$ofile
script <- grep("^--file=", commandArgs(), value = TRUE)
script <- normalizePath(if (!is.null(sourced)) sourced else
  if (length(script)) sub("^--file=", "", script[1]) else
    "project/benchmarks/bench_cases.R")
source(file.path(dirname(script), "support", "runner.R"))

args <- commandArgs(trailingOnly = TRUE)
N <- as.integer(bench_option(args, "points", N))
case_count <- as.integer(bench_option(args, "cases", case_count))
iterations <- as.integer(bench_option(args, "iterations", iterations))
radius_bands <- as.numeric(strsplit(bench_option(args, "radius",
  paste(radius_bands, collapse = ",")), ",")[[1]])
knn_bands <- as.numeric(strsplit(bench_option(args, "knn",
  paste(knn_bands, collapse = ",")), ",")[[1]])
note <- bench_option(args, "note", note)
stopifnot(length(N) == 1L, !is.na(N), N >= 2L,
  length(case_count) == 1L, !is.na(case_count), case_count >= 2L,
  length(iterations) == 1L, !is.na(iterations), iterations >= 1L,
  length(radius_bands) > 0, all(is.finite(radius_bands)), all(radius_bands >= 0),
  length(knn_bands) > 0, all(is.finite(knn_bands)), all(knn_bands > 0), max(knn_bands) <= N)
pattern_args <- list(N = N, side = 1000, grid = "square",
  group = c(A = 1, B = 1, C = 1), coef.score = c(group = 1, resource = 0))
settings <- list(N = N, cases = case_count, iterations = iterations,
  seed = seed, pattern = pattern_args, radius_bands = radius_bands,
  knn_bands = knn_bands)
run <- bench_start(script, settings, note, "report_cases.qmd")
rows <- timings <- list()
save_run <- function(status, error = "")
  bench_save(run, rows, timings, status = status, error = error)

tryCatch({
  save_run("running")
  set.seed(seed)
  pattern <- do.call(seg_pattern, pattern_args)
  observations <- do.call(rbind, lapply(seq_len(case_count), function(i) {
    d <- pattern
    d$case_id <- i
    shuffled <- sample.int(N, floor(N * (i - 1) / case_count))
    d$group[shuffled] <- sample(levels(d$group), length(shuffled), replace = TRUE)
    d
  }))
  variables <- list(group = seg_categorical("group"))
  separate_inputs <- split(observations, observations$case_id)
  for (mode in c("radius", "knn")) for (search in c("brute", "boost", "grid")) {
    bands <- if (mode == "radius") radius_bands else knn_bands
    measure <- function(x, ...) seg(x, variables, coords = c("x", "y"),
      neighbors = mode, search = search, bands = bands, scope = "overall", ...)
    run_separate <- function() lapply(separate_inputs, function(d) measure(d)$analyses)
    run_shared <- function() lapply(measure(observations, case = "case_id")$cases,
      `[[`, "analyses")
    proof <- measure(observations, case = "case_id", output = "full")
    expected <- lapply(separate_inputs, function(d) measure(d, output = "full")$analyses)
    stopifnot(proof$diagnostics$focal_searches == N,
      isTRUE(all.equal(lapply(proof$cases, `[[`, "analyses"), expected)))
    rm(proof, expected)
    timing <- bench::mark(separate = run_separate(), shared = run_shared(),
      iterations = iterations, filter_gc = FALSE, memory = FALSE, check = TRUE)
    elapsed <- setNames(lapply(timing$time, function(x) 1000 * as.numeric(x)),
      as.character(timing$expression))
    if (any(lengths(elapsed) != iterations)) stop("Timing interrupted")
    key <- paste(mode, search, sep = "-")
    rows[[key]] <- do.call(rbind, lapply(names(elapsed), function(method) {
      data.frame(neighbors = mode, search = search, N = N, cases = case_count,
        method = method, median_ms = median(elapsed[[method]]),
        searches = if (method == "shared") N else N * case_count)
    }))
    timings[[key]] <- do.call(rbind, lapply(names(elapsed), function(method)
      data.frame(neighbors = mode, search = search, N = N, cases = case_count,
        method = method, iteration = seq_along(elapsed[[method]]),
        elapsed_ms = elapsed[[method]])))
    save_run("running")
    print(rows[[key]], row.names = FALSE)
  }
  save_run("complete")
}, error = function(e) {
  save_run("failed", conditionMessage(e))
  stop(e)
}, interrupt = function(e) {
  save_run("interrupted", "Interrupted by user")
  stop(e)
})
