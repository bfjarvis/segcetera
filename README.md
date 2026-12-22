# segcetera

<img src="man/figures/logo.png" align="right" width="300" alt="segcetera logo" />


**`segcetera`** is an R package for measuring segregation across organizational units, spatial neighborhoods, and networks. It implements categorical, ordinal, and continuous segregation measures based on the work of Reardon and colleagues, with a common interface for individual records and aggregated counts.

Use it to study how segregation changes with neighborhood scale, describe the population surrounding each location, rasterize your population, perform repeated measures over time, and calculate groups’ exposures to one another.

Importantly, segcetera is designed with speed and efficiency in mind. The goal has been to enable workflows for population scale data sets, with records that span multiple, repeated measurement instances.

`segcetera` supports:

- Dissimilarity, information theory, relative diversity, and n-root indices, plus exposure and isolation summaries.
- Fixed-distance and k-nearest-neighbor neighborhoods, with spatial weighting options.
- Regular-grid searches that reuse offsets and radius weights across locations.
- Analysis of several variables in one call, sharing neighborhood searches.
- Local population compositions and continuous-rank summaries, with tabular and spatial outputs for downstream uses.
- Rasterization and pycnophylactic smoothing of polygon population data.
- Neighborhoods defined by network hops or travel costs.
- shared neighborhood searches for repeated observations of the same geography/system.

Jump into an empirical analysis using the [Getting started](https://benjaminfjarvis.com/segcetera/articles/segcetera-auckland.html), peruse the [Function reference](https://benjaminfjarvis.com/segcetera/reference/index.html), or [Report an issue](https://github.com/bfjarvis/segcetera/issues)

## Installation

Install from GitHub with [pak](https://pak.r-lib.org/):

```r
pak::pak("bfjarvis/segcetera")
```

You'll need R 4.2 or later and tools for compiling C++. For the development version, use `pak::pak("bfjarvis/segcetera@develop")`.

## Key functions

| Function | Use |
|:--|:--|
| `seg()` | Calculate segregation indices and local environments. |
| `seg_categorical()`, `seg_ordinal()`, `seg_continuous()` | Specify [multiple variables](vignettes/segcetera-multiple-variables.Rmd) in one analysis. |
| `seg_network()` | Define [network neighborhoods](vignettes/segcetera-networks.Rmd) using connections or travel costs. |
| `seg_surface()` | Redistribute polygon counts onto a [population grid](vignettes/articles/segcetera-surface-construction.Rmd), with optional pycnophylactic smoothing. |
| `seg_pattern()` | [Simulate populations](vignettes/articles/segcetera-simulation.Rmd) for teaching and testing. |

See the [measure definitions](vignettes/segcetera-measure-definitions.Rmd) for the formulas and the [sensitivity examples](vignettes/articles/segcetera-sensitivity.Rmd) for how the indices respond to changes in neighborhood composition.

## Basic syntax

The following example uses the `seg_pattern()` generating function, and then uses `seg()` to performs a first segregation analysis, calculating segregation for bespoke neighborhoods generated using bandwidth of 50, 100, and 250 in a popullation distributed across a 1,000 by 1,000 square. 

 Let's simulate a population in a square 1,000 units across and calculate dissimilarity and information theory at three radii.

```r
library(segcetera)

set.seed(42)
city <- seg_pattern(N = 1000, side = 1000)

result <- seg(
  city,
  coords = c("x", "y"),
  variables = "group",
  bands = c(50, 100, 250),
  measures = c("D", "H"),
  scope = "overall"
)

as.data.frame(result)
```

More examples, and a more detailed overview of the syntax, is provided in the vignettes.

## Origins and acknowledgments

I began `segcetera` as a fork of [`seg` 0.6-1](https://github.com/syunhong/seg/tree/d01d6c6126851ff99e415549f547cd2fea1e9973), developed by Seong-Yun Hong and David O'Sullivan. I gratefully acknowledge their work and the contributions of Changlock Choi to `seg`. Hong, O'Sullivan, and Yukio Sadahiro describe the original methods in [Implementing Spatial Segregation Measures in R](https://doi.org/10.1371/journal.pone.0113767) (2014).

The hypothetical population patterns and parts of their documentation come from `seg`. The Auckland example uses unchanged copies of the [area-unit boundaries and population counts from the original `seg` repository](https://github.com/syunhong/seg/tree/d01d6c6126851ff99e415549f547cd2fea1e9973/test_data).

I have since redeveloped the analytical framework, computational implementation, and user interface. I thank Guilherme Chihaya for his contributions to the documentation and build configuration of `segcetera`, and Hadeer Ali Khalifa Ali for her extensive testing and validation of the package. I am responsible for the development and maintenance of `segcetera`.

## License

segcetera is distributed under the [GNU General Public License, version 3 or later](https://cran.r-project.org/web/licenses/GPL-3), continuing the license of the original `seg` package. Third-party components retain their respective licenses and notices; see [third-party notices](inst/NOTICE.md) for details.

## AI assistance disclosure

I used ChatGPT Codex, especially GPT-6 and GPT-6.1 Sol, extensively in developing this package. Its contributions spanned software design and implementation, refactoring, debugging, test development, documentation, vignette composition, and benchmarking. Tests and worked examples are provided to establish technical validity, but ultimately it is incumbent upon users to assess the package's suitability for their applications and independently check substantive results.
