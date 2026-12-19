# Shared run storage for the canonical bench_*.R scripts.
bench_option <- function(args, name, default) {
  value <- args[startsWith(args, paste0("--", name, "="))]
  if (length(value) > 1L) stop("Repeated option: ", name)
  if (length(value)) substring(value, nchar(name) + 4L) else default
}

bench_start <- function(script, settings, note, report, directory = NULL) {
  benchmark_dir <- dirname(script)
  while (basename(benchmark_dir) != "benchmarks") {
    parent <- dirname(benchmark_dir)
    if (parent == benchmark_dir) stop("Run this script from the benchmark suite")
    benchmark_dir <- parent
  }
  root <- normalizePath(file.path(benchmark_dir, "../.."))
  started <- Sys.time()
  handle <- tools::file_path_sans_ext(basename(script))
  stopifnot(grepl("^bench_[a-z0-9_]+$", handle))
  runs <- file.path(benchmark_dir, "runs")
  dir.create(runs, showWarnings = FALSE)
  if (is.null(directory)) {
    id <- paste0(handle, "_", format(started, "%Y%m%d_%H%M%S", tz = "UTC"))
    directory <- file.path(runs, id)
    if (!dir.create(directory)) stop("A run already exists for this second; retry: ", id)
    dir.create(file.path(directory, "support"))
    stopifnot(file.copy(script, directory),
      file.copy(file.path(dirname(script), "support", "runner.R"),
        file.path(directory, "support", "runner.R")),
      file.copy(file.path(dirname(script), report), directory))
  } else {
    directory <- normalizePath(directory, mustWork = TRUE)
    id <- basename(directory)
    stopifnot(dirname(directory) == normalizePath(runs),
      grepl(paste0("^", handle, "_[0-9]{8}_[0-9]{6}$"), id),
      normalizePath(dirname(script)) == directory,
      file.exists(file.path(directory, "support", "runner.R")),
      file.exists(file.path(directory, report)))
    if (file.exists(file.path(directory, "benchmark.Rds")))
      stop("This prepared run already contains results; create a new run directory")
  }
  build <- tools::md5sum(c(
    file.path(find.package("segcetera"), "R", "segcetera.rdb"),
    getLoadedDLLs()[["segcetera"]][["path"]]))
  metadata <- list(run = id, benchmark = handle, note = note, script = basename(script),
    arguments = commandArgs(trailingOnly = TRUE), started = started,
    commit = system2("git", c("-C", shQuote(root), "rev-parse", "HEAD"), stdout = TRUE),
    working_tree = system2("git", c("-C", shQuote(root), "status", "--porcelain"), stdout = TRUE),
    package_version = as.character(packageVersion("segcetera")),
    package_path = find.package("segcetera"),
    compiler = system2(file.path(R.home("bin"), "R"), c("CMD", "config", "CXX17"), stdout = TRUE),
    compiler_flags = system2(file.path(R.home("bin"), "R"),
      c("CMD", "config", "CXX17FLAGS"), stdout = TRUE),
    dependencies = vapply(c("Rcpp", "RcppArmadillo", "BH", "bench"),
      function(p) as.character(packageVersion(p)), character(1)),
    source_md5 = tools::md5sum(file.path(directory,
      c(basename(script), "support/runner.R"))), system = Sys.info(), session = sessionInfo())
  message("Benchmark run: ", directory)
  list(id = id, directory = directory, inventory = file.path(benchmark_dir, "inventory.csv"),
    settings = settings, build = build, metadata = metadata)
}

# Receives timing tables, rather than bench objects or measurement outputs.
bench_save <- function(run, rows, timings, support = list(), previews = list(),
                       status = "running", error = "") {
  checkpoint <- file.path(run$directory, "benchmark.Rds")
  first <- !file.exists(checkpoint)
  summary <- if (length(rows)) do.call(rbind, rows) else data.frame()
  samples <- if (length(timings)) do.call(rbind, timings) else data.frame()
  rownames(summary) <- rownames(samples) <- NULL
  metadata <- run$metadata
  metadata$finished <- if (status != "running") Sys.time()
  metadata$error <- error
  temporary <- file.path(run$directory, ".benchmark.Rds.tmp")
  saveRDS(list(format_version = 1L, status = status, settings = run$settings,
    build = run$build, metadata = metadata, summary = summary, samples = samples,
    support = support, previews = previews), temporary)
  if (!file.rename(temporary, checkpoint)) stop("Could not replace benchmark checkpoint")
  if (first || status != "running") {
    inventory <- if (file.exists(run$inventory)) read.csv(run$inventory,
      colClasses = "character", check.names = FALSE) else NULL
    entry <- data.frame(run = run$id, script = metadata$script,
      started = format(metadata$started, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      finished = if (status == "running") "" else
        format(metadata$finished, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      status = status, note = metadata$note, package_version = metadata$package_version,
      commit = metadata$commit, workloads = length(rows), comparisons = nrow(summary), error = error)
    if (!is.null(inventory)) inventory <- inventory[inventory$run != run$id, , drop = FALSE]
    write.csv(rbind(inventory, entry), run$inventory, row.names = FALSE, na = "")
  }
}
