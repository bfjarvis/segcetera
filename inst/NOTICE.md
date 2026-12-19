# Third-party notices

## Materials from seg

Seong-Yun Hong and David O'Sullivan authored [seg 0.6-1](https://github.com/syunhong/seg/tree/d01d6c6126851ff99e415549f547cd2fea1e9973). Its [DESCRIPTION](https://github.com/syunhong/seg/blob/d01d6c6126851ff99e415549f547cd2fea1e9973/DESCRIPTION) credits Benjamin Jarvis and Changlock Choi for code contributions and specifies GPL version 3 or later.

- `data/seg_data.rda` contains the original `data/segdata.rda` object renamed from `segdata` to `seg_data`. The description, format, and references in `man/seg_data.Rd` are adapted from `man/segdata.Rd`. The original documentation attributes the patterns to Morrill (1991) and Wong (1993).
- The five files in `inst/extdata/auck/` are unchanged copies of `auck.dbf`, `auck.prj`, `auck.shp`, `auck.shx`, and `auck_pop.csv` from the original repository's `test_data/` directory.

The upstream repository gives no separate copyright or licensing statement for the Auckland files.

## Boost

Euclidean neighborhood searches use Boost.Geometry; network searches use
Boost.Graph breadth-first and Dijkstra traversal. Boost headers are supplied
by the R package BH through LinkingTo; no Boost source is vendored or modified.

- Project: https://github.com/boostorg/geometry
- Project: https://github.com/boostorg/graph
- R distribution: https://CRAN.R-project.org/package=BH
- License: Boost Software License 1.0 (BSL-1.0).
- License text: https://www.boost.org/LICENSE_1_0.txt

Upstream headers retain their copyright and license notices. Record the BH
version with `packageVersion("BH")` when reporting compiled-build provenance.
