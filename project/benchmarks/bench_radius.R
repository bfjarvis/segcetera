# Radius-search calibration. Run with an optimized installed package.
# Each invocation saves a bundle under runs/bench_radius_YYYYMMDD_HHMMSS/.
library(segcetera)
library(bench)

# Data generation and full-result agreement checks are outside timed calls.
point_counts <- c(250L, 500L, 1000L, 1500L, 2500L, 3500L, 5000L, 7500L, 10000L)
layouts <- c(irregular = "runif", square = "square", hex = "hex")
kernels <- c("biweight", "unweighted")
probs <- eval(formals(seg_default_bands)$probs)
side <- 1000
seed <- 2026L
iterations <- 3L
sample_focals <- 256L
tolerance <- 1e-10
grid_radius_margin <- 1e-10 # Put lattice cutoffs just beyond floating-point shells.
pattern_args <- list(side = side, cycles = 0, center = 0,
  group = c(A = 1, B = 1, C = 1), noise.location = 1)
power <- 3
normalize <- TRUE
scope <- "overall"
practical_tie <- 0.05
note <- "Radius backends across point layouts and default distance bands"

# Small command-line overrides support focused runs without editing the script.
# Rscript project/benchmarks/bench_radius.R --points=250,500 --note="Trial"
sourced <- if (sys.nframe() > 0L) sys.frame(1L)$ofile
script <- grep("^--file=", commandArgs(), value = TRUE)
script <- normalizePath(if (!is.null(sourced)) sourced else
  if (length(script)) sub("^--file=", "", script[1]) else
    "project/benchmarks/bench_radius.R")
source(file.path(dirname(script), "support", "runner.R"))

args <- commandArgs(trailingOnly = TRUE)
allowed <- c("points", "iterations", "probs", "layouts", "note")
if (any(!sub("=.*", "", args) %in% paste0("--", allowed)))
  stop("Options are --points=, --iterations=, --probs=, --layouts=, and --note=")
point_counts <- as.integer(strsplit(bench_option(args, "points", paste(point_counts, collapse = ",")), ",")[[1]])
iterations <- as.integer(bench_option(args, "iterations", iterations))
probs <- as.numeric(strsplit(bench_option(args, "probs", paste(probs, collapse = ",")), ",")[[1]])
selected_layouts <- strsplit(bench_option(args, "layouts", paste(names(layouts), collapse = ",")), ",")[[1]]
note <- bench_option(args, "note", note)
stopifnot(length(point_counts) > 0, !anyNA(point_counts), all(point_counts >= 2L),
  !anyDuplicated(point_counts), length(iterations) == 1L, !is.na(iterations),
  iterations >= 1L, length(probs) > 0, all(is.finite(probs)),
  all(probs >= 0 & probs <= 1), !anyDuplicated(probs),
  length(selected_layouts) > 0, !anyDuplicated(selected_layouts),
  all(selected_layouts %in% names(layouts)))
point_counts <- sort(point_counts)
probs <- sort(probs)
layouts <- layouts[selected_layouts]

settings <- list(point_counts = point_counts, layouts = layouts, kernels = kernels,
  probs = probs, seed = seed, iterations = iterations, sample_focals = sample_focals,
  tolerance = tolerance, pattern = pattern_args, power = power,
  normalize = normalize, scope = scope, output = "indices",
  grid_radius_margin = grid_radius_margin, practical_tie = practical_tie)
run <- bench_start(script, settings, note, "report_radius.qmd")
rows <- timings <- support <- previews <- list()
save_run <- function(status, error = "")
  bench_save(run, rows, timings, support, previews, status, error)
tryCatch({
  save_run("running")
  run_search <- function(search, bands, output = "indices") {
    seg(pattern, variables, coords = c("x", "y"), bands = bands,
      neighbors = "radius", search = search, weighting = kernel, power = power,
      normalize = normalize, scope = scope, output = output)
  }
  expressions <- list(brute = quote(run_search("brute", bands)),
    boost = quote(run_search("boost", bands)), grid = quote(run_search("grid", bands)))

  for (N in point_counts) for (layout in names(layouts)) {
    message(format(Sys.time(), tz = "UTC", usetz = TRUE),
      ": preparing ", layout, "/", N)
    key_support <- paste(layout, N, sep = "-")
    set.seed(seed)
    pattern <- do.call(seg_pattern, c(list(N = N, grid = layouts[[layout]]), pattern_args))
    # Independent memberships hold category counts fixed across spatial layouts.
    pattern$group <- sample(pattern$group)
    if (N == point_counts[which.min(abs(point_counts - 1000L))]) {
      selected <- unique(round(seq(1, N, length.out = min(N, 1000L))))
      previews[[layout]] <- pattern[selected, c("x", "y")]
    }
    variables <- list(group = seg_categorical("group"))
    raw_radii <- seg_default_bands(pattern, coords = c("x", "y"), probs = probs)
    radii <- if (layout == "irregular") raw_radii else raw_radii * (1 + grid_radius_margin)
    backends <- if (layout == "irregular") c("brute", "boost") else names(expressions)
    focals <- sample.int(N, min(sample_focals, N))
    counts <- vapply(focals, function(i) {
      d <- sqrt((pattern$x - pattern$x[i])^2 + (pattern$y - pattern$y[i])^2)
      findInterval(radii, sort(d))
    }, integer(length(radii)))
    mean_neighbors <- rowMeans(matrix(counts, nrow = length(radii)))

    for (kernel in kernels) {
      message(format(Sys.time(), tz = "UTC", usetz = TRUE),
        ": checking full results for ", layout, "/", N, "/", kernel)
      # One full joint call per backend checks every environment and index band.
      reference <- run_search("brute", radii, output = "full")
      stopifnot(reference$diagnostics$focal_searches == N)
      grid_diagnostics <- NULL
      for (backend in setdiff(backends, "brute")) {
        candidate <- run_search(backend, radii, output = "full")
        agreement <- all.equal(reference$analyses, candidate$analyses, tolerance = tolerance)
        if (!isTRUE(agreement)) stop(layout, "/", N, "/", kernel, "/", backend,
          " disagrees with brute: ", paste(agreement, collapse = "; "))
        if (backend == "grid") grid_diagnostics <- candidate$diagnostics$grid
      }
      automatic <- run_search("auto", radii)
      grid_cells <- if (is.null(grid_diagnostics)) NA_real_ else
        prod(as.double(grid_diagnostics$dimensions))
      support[[key_support]] <- list(N = N, layout = layout,
        raw_radii = raw_radii, radii = radii,
        extent = max(diff(range(pattern$x)), diff(range(pattern$y))),
        sampled_focals = focals, mean_neighbors = mean_neighbors,
        auto_search = automatic$neighbors$engine, grid = grid_diagnostics,
        grid_cells = grid_cells, occupancy = N / grid_cells)
      rm(reference, candidate, automatic)

      for (i in seq_len(length(radii) + 1L)) {
        key <- paste(layout, N, kernel, i, sep = "-")
        joint <- i > length(radii)
        bands <- if (joint) radii else radii[i]
        message(format(Sys.time(), tz = "UTC", usetz = TRUE),
          ": timing ", key, if (joint) " (joint bands)" else " (single band)")
        # Rotate execution order across workloads; retain GC time in every sample.
        order <- (seq_along(backends) + i + match(N, point_counts) +
          match(layout, names(layouts)) + match(kernel, kernels)) %% length(backends) + 1L
        timing <- bench::mark(exprs = expressions[backends[order]],
          iterations = iterations, filter_gc = FALSE, memory = FALSE,
          check = function(x, y)
            isTRUE(all.equal(x$analyses, y$analyses, tolerance = tolerance)))
        elapsed <- lapply(timing$time, function(x) 1000 * as.numeric(x))
        if (any(lengths(elapsed) != iterations))
          stop("Timing interrupted before all repetitions completed: ", key)
        names(elapsed) <- as.character(timing$expression)
        rows[[key]] <- do.call(rbind, lapply(backends, function(backend) {
          x <- elapsed[[backend]]
          data.frame(layout = layout, N = N, weighting = kernel,
            mode = if (joint) "joint" else "single",
            band_quantile = if (joint) NA_real_ else probs[i],
            raw_radius = max(if (joint) raw_radii else raw_radii[i]),
            radius = max(bands), radius_pct_side = 100 * max(bands) / side,
            neighbor_pct = 100 * mean_neighbors[if (joint) length(radii) else i] / N,
            grid_cells = grid_cells, occupancy = N / grid_cells,
            auto_search = support[[key_support]]$auto_search,
            search = backend, median_ms = median(x),
            min_ms = min(x), max_ms = max(x), iterations = length(x),
            speedup_vs_brute = median(elapsed[["brute"]]) / median(x))
        }))
        timings[[key]] <- do.call(rbind, lapply(backends, function(backend)
            data.frame(layout = layout, N = N, weighting = kernel,
              mode = if (joint) "joint" else "single",
              band_quantile = if (joint) NA_real_ else probs[i],
              search = backend, iteration = seq_along(elapsed[[backend]]),
              elapsed_ms = elapsed[[backend]])))
        save_run("running")
        message(key, ": ", paste(rows[[key]]$search,
          sprintf("%.2f ms", rows[[key]]$median_ms), collapse = "; "))
        flush.console()
      }
    }
  }
  save_run("complete")
  message("Saved benchmark timings: ", file.path(run$directory, "benchmark.Rds"))
}, error = function(e) {
  save_run("failed", conditionMessage(e))
  stop(e)
}, interrupt = function(e) {
  save_run("interrupted", "Interrupted by user")
  stop(e)
})
