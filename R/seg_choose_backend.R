#' Choose a Neighbor-Search Backend
#'
#' Applies the same Euclidean search heuristic as `seg(search = "auto")`:
#' radius neighborhoods use brute force for at most 1,000 unique spatial sites.
#' Above that threshold, square and hexagonal layouts use grid offsets and other
#' layouts use Boost. For kNN, square and hexagonal layouts always use grid
#' offsets and other layouts always use Boost. The decision is independent of
#' bandwidths, weights, and variable types.
#'
#' The threshold uses the common spatial support after repeated locations have
#' been combined. Small radius inputs skip layout detection. Other inputs use existing
#' axis-aligned grid validation to recognize square spacing or the alternating
#' cells of a hexagonal lattice. Other layouts are classified as irregular.
#' Missing grid cells are supported; supply known `grid_size` for sparse grids.
#' Explicit backends remain available through [seg()]. Networks use
#' Boost traversal independently of this Euclidean rule.
#'
#' A leading dot marks a private implementation helper. Package code calls
#' `.seg_choose_backend()` with prepared support; this public function accepts
#' and validates user inputs.
#'
#' @param x,coords,polygon_points As in [seg_default_bands()].
#' @param neighbors Neighborhood strategy: `"radius"` or `"knn"`.
#' @param grid_size Optional known cell spacing, as in [seg()].
#' @return A list with `search`, `n_points`, `layout`, and `reason`.
#'   `layout` is `NULL` when the site-count threshold determines the choice.
#' @seealso [seg()]
#' @examples
#' seg_choose_backend(expand.grid(x = 0:9, y = 0:9))$search
#' seg_choose_backend(expand.grid(x = 0:49, y = 0:49))$search
#' @export
seg_choose_backend <- function(x, coords = NULL, neighbors = c("radius", "knn"),
                               grid_size = NULL,
                               polygon_points = c("point_on_surface", "centroid")) {
  neighbors <- match.arg(neighbors)
  checked <- .seg_geometry(x, NULL, coords, match.arg(polygon_points))
  sites <- .seg_site_layout(list(list(checked = checked)))
  selected <- .seg_choose_backend(sites$coords, "auto", neighbors, grid_size)
  c(list(search = selected$search), selected$selection)
}

# Shared by seg() and seg_choose_backend(); validated site coordinates arrive
# here once. Grid addresses are reused by the native backend when selected.
.seg_choose_backend <- function(coords, search, neighbors, grid_size) {
  if (!is.null(grid_size) && (!is.numeric(grid_size) || !length(grid_size) ||
      length(grid_size) > 2L || any(!is.finite(grid_size) | grid_size <= 0))) {
    stop("'grid_size' must contain one or two positive finite cell dimensions",
         call. = FALSE)
  }
  n <- nrow(coords)
  if (search == "auto" && neighbors == "radius" && n <= 1000L) {
    return(list(search = "brute", grid = NULL,
      selection = list(n_points = n, layout = NULL,
        reason = "Radius search with at most 1,000 unique spatial sites")))
  }
  candidate <- search == "grid" || !is.null(grid_size) ||
    as.double(length(unique(coords[, 1]))) * length(unique(coords[, 2])) <= 16 * n
  grid <- if (candidate) .seg_grid_layout(coords, grid_size,
    strict = search == "grid" || !is.null(grid_size))
  if (search == "grid") return(list(search = "grid", grid = grid, selection = NULL))

  layout <- "irregular"
  if (!is.null(grid) && all(grid$dimensions > 1L)) {
    ratio <- grid$size[1] / grid$size[2]
    if (abs(ratio - 1) < 1e-8) layout <- "square"
    if (min(abs(ratio - c(sqrt(3), 1 / sqrt(3)))) < 1e-8 &&
        length(unique((as.double(grid$col) + grid$row) %% 2)) == 1L)
      layout <- "hex"
  }
  engine <- if (layout == "irregular") "boost" else "grid"
  list(search = engine, grid = if (engine == "grid") grid,
    selection = list(n_points = n, layout = layout,
      reason = if (engine == "grid") "Square or hexagonal layout"
        else "Irregular layout"))
}
