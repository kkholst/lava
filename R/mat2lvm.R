##' Create a lava model from an adjacency matrix
##'
##' Converts a matrix of (directed) transitions, e.g. the possible transitions
##' of a multistate model, to an `lvm` object with an edge (regression) for
##' each transition. The order of the columns defines the order of the
##' variables, `vars()`, which [tikz_lvm()] uses as the temporal ordering.
##'
##' @param m Square logical (or numeric) matrix with the states as row and
##'   column names (in the same order). `m[i, j]` is `TRUE` (non-zero) if there
##'   is a transition from state `i` (row) to state `j` (column).
##' @param labels Optional node labels, a named character vector or list
##'   passed to `labels<-` (e.g. `c(Tx = "Treatment")`).
##' @param ... Not used.
##' @return `lvm` object.
##' @seealso [tikz_lvm()]
##' @examples
##' st <- c("Tx", "Rec", "Death")
##' m <- matrix(FALSE, 3, 3, dimnames = list(st, st))
##' m["Tx", c("Rec", "Death")] <- TRUE
##' m["Rec", "Death"] <- TRUE
##' mod <- mat2lvm(m, labels = c(Tx = "Treatment"))
##' vars(mod)
##' labels(mod)
##' @export
mat2lvm <- function(m, labels = NULL, ...) {
  if (nrow(m) != ncol(m) || is.null(colnames(m)) ||
      !identical(rownames(m), colnames(m)))
    stop("'m' must be a square matrix with identical row and column names")
  mod <- lvm(colnames(m))
  for (i in seq_len(ncol(m))) {
    col <- m[, i] != 0
    if (any(col)) {
      from <- names(col)[which(col)]
      mod <- regression(mod, to=colnames(m)[i], from=from)
    }
  }
  if (!is.null(labels)) {
    labels(mod) <- labels
  }
  return(mod)
}
