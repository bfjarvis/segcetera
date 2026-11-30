# Benchmark Suite

Repeatable development benchmarks using [bench](https://bench.r-lib.org/).
This directory is excluded from package builds.

## Canonical runners

| Runner | Purpose | Report |
| --- | --- | --- |
| `bench_radius.R` | Radius-search timing across weighting schemes, square/hexagonal/irregular layouts, point counts, and distance bands. Compares brute and Boost, plus grid offsets where applicable. | `report_radius.qmd` |
| `bench_cases.R` | Shared-geography case reuse versus separate calls, with radius and kNN neighborhoods and all three backends. | `report_cases.qmd` |

`bench_knn.R` is reserved for a future focused kNN search benchmark. Radius
selection overhead can be added to `bench_radius.R` when needed.

Each purpose has one current `bench_<purpose>.R` runner at the top level.
Parameters live near the top of each script. Shared storage and inventory code
lives in `support/runner.R`; its actual version is copied into every run.

The radius suite uses uniformly random points as the irregular-layout proxy
for administrative representative points. These coordinate-input timings
describe spatial search; polygon input preparation adds its own cost.

## Layout

```text
benchmarks/
  README.md
  inventory.csv
  bench_radius.R
  bench_cases.R
  report_radius.qmd
  report_cases.qmd
  support/
    runner.R
    bundle_calibration.R
  runs/
    bench_radius_YYYYMMDD_HHMMSS/
      bench_radius.R
      support/runner.R
      report_radius.qmd
      benchmark.Rds
      report/
```

Run names combine the runner stem with a UTC timestamp to the second.
Every invocation creates a new bundle. A same-second collision stops with a
retry message, preserving the existing directory.

For a run-specific design, create its directory first and copy the runner,
`support/runner.R`, and report template into it. Edit the copied settings and
pass `directory = dirname(script)` to its `bench_start()` call. This uses the
prepared bundle and protects any existing results from replacement.

`inventory.csv` accumulates the run ID, source script, note, status, start/finish
times, package version, source commit, and completed workload counts. Failed and
interrupted runs retain their completed timing checkpoints. Run bundles and
the local inventory are ignored by Git.

## Run Benchmarks

Use an optimized installed build in a fresh session. A private library preserves
your ordinary installation:

```sh
mkdir -p /tmp/segcetera-benchmark-library
R CMD INSTALL --preclean --library=/tmp/segcetera-benchmark-library .
R_LIBS_USER=/tmp/segcetera-benchmark-library Rscript --vanilla \
  project/benchmarks/bench_radius.R --note="Radius calibration"
```

`devtools::load_all()` commonly uses debug compilation. Retain installation
output when comparing compilers; the RDS records configured compiler flags and
installed R/native build checksums. Keep other CPU-intensive jobs idle while timing.

Examples of focused runs:

```sh
Rscript --vanilla project/benchmarks/bench_radius.R \
  --points=250,500 --iterations=3 --probs=0.1,0.5 \
  --layouts=irregular,square,hex --note="Small radius comparison"

Rscript --vanilla project/benchmarks/bench_cases.R \
  --points=250 --cases=4 --iterations=3 --knn=10,100 \
  --note="Shared-case comparison"
```

The default radius suite spans 250 through 10,000 points, normalized biweight
with power 3 and unweighted neighborhoods, ten sampled distance quantiles
individually and jointly, and three timed repetitions. Data generation and
full environment/index agreement checks precede timing. Timed calls include
input preparation, search construction, weights, overall indices, and exposure;
garbage-collection time is retained.

`benchmark.Rds` contains timing summaries and individual samples, settings,
build/session metadata, and input diagnostics/previews. Measurement outputs and
raw `bench` objects remain in the running process.

## Render Reports

Quarto reads the selected run from `runs/`. From the repository root:

```sh
quarto render project/benchmarks/report_radius.qmd \
  --execute-dir . -P run:RUN_ID \
  --output-dir runs/RUN_ID/report --no-clean
```

Use `report_cases.qmd` for a case-reuse run. The output path is relative to
`project/benchmarks/`. Keep rendered files in the bundle's `report/`
subdirectory. The report source used is copied into the selected run; its RDS
remains unchanged. To use that archived report directly, render
`project/benchmarks/runs/RUN_ID/report_radius.qmd` with the same parameter and
`--output-dir report`.

Reports show median timings with points and lines. Radius heuristics use a 5%
practical-tie criterion. They are machine- and workload-specific calibrations;
additional distributions and independent runs establish transferability.
The radius runner retains the relative `1e-10` lattice-radius expansion used
in the current calibration while exact-shell consistency remains under review.

## Backend Heuristic

The package uses a fixed site-count/layout heuristic through `search = "auto"`;
timings remain in the run bundles as evidence for reviewing that rule.
`seg_choose_backend()` exposes the same selection without running a measurement.

Older exploratory artifacts have been moved out of this suite into
`project/scratch/benchmark-legacy/`. The completed 10,000-point calibration
remains under `runs/bench_radius_20261127_142508/`.
