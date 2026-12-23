# Create a lava model from an adjacency matrix

Converts a matrix of (directed) transitions, e.g. the possible
transitions of a multistate model, to an `lvm` object with an edge
(regression) for each transition. The order of the columns defines the
order of the variables,
[`vars()`](https://kkholst.github.io/lava/reference/vars.md), which
[`tikz_lvm()`](https://kkholst.github.io/lava/reference/tikz_lvm.md)
uses as the temporal ordering.

## Usage

``` r
mat2lvm(m, labels = NULL, ...)
```

## Arguments

- m:

  Square logical (or numeric) matrix with the states as row and column
  names (in the same order). `m[i, j]` is `TRUE` (non-zero) if there is
  a transition from state `i` (row) to state `j` (column).

- labels:

  Optional node labels, a named character vector or list passed to
  `labels<-` (e.g. `c(Tx = "Treatment")`).

- ...:

  Not used.

## Value

`lvm` object.

## See also

[`tikz_lvm()`](https://kkholst.github.io/lava/reference/tikz_lvm.md)

## Examples

``` r
st <- c("Tx", "Rec", "Death")
m <- matrix(FALSE, 3, 3, dimnames = list(st, st))
m["Tx", c("Rec", "Death")] <- TRUE
m["Rec", "Death"] <- TRUE
mod <- mat2lvm(m, labels = c(Tx = "Treatment"))
vars(mod)
#> [1] "Tx"    "Rec"   "Death"
labels(mod)
#>          Tx 
#> "Treatment" 
```
