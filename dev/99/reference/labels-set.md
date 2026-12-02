# Define labels of graph

Alters labels of nodes and edges in the graph of a latent variable model

## Usage

``` r
# Default S3 method
labels(object, ...) <- value
# S3 method for class 'lvm'
edgelabels(object, to, ...) <- value
# S3 method for class 'lvm'
edgelabels(object, lab = NULL, to = NULL, from = NULL,
  cex = 1.5, lwd = 1, lty = 1, col = "black", labcol = "black",
  arrowhead = "closed", expr = TRUE, debug = FALSE, ..., value)
# Default S3 method
nodecolor(object, var = vars(object), ...) <- value
# S3 method for class 'lvm'
nodecolor(object, var = vars(object),
  border, labcol, shape, lwd, ..., value)
```

## Arguments

- object:

  `lvm`-object.

- ...:

  Additional arguments. The assignment forms pass them on to the
  non-assignment forms, e.g. `border`, `labcol`, `shape` and `lwd` for
  `nodecolor<-`, and `cex`, `lwd`, `lty`, `col`, `labcol` and
  `arrowhead` for `edgelabels<-`.

- value:

  Node labels, edge labels or fill colors. If omitted in the
  non-assignment forms (`nodecolor(object, var)`,
  `edgelabels(object, to)`), the current fill colors/edge labels are
  returned (unless other attributes such as `border` are given).

- lab:

  Edge labels (alternative to `value`), or a formula specifying the
  edges (alternative to `to`), as in
  `edgelabels(m, y ~ x, value = "a")`.

- to:

  Formula specifying the edges (e.g. `y ~ x + z`), or a character vector
  of outcomes (together with `from`).

- from:

  Character vector of predictors (when `to` is a character vector of
  outcomes).

- cex:

  Size of the edge labels.

- lwd:

  Line width of the node borders (`nodecolor`) or the edges
  (`edgelabels`).

- lty:

  Line type of the edges.

- col:

  Color of the edges.

- labcol:

  Color of the node labels (`nodecolor`) or edge labels (`edgelabels`).

- arrowhead:

  Arrow head of the edges, e.g. `"closed"`, `"open"`, `"tee"`, `"dot"`
  or `"none"` (see
  [`Rgraphviz::renderGraph`](https://rdrr.io/pkg/Rgraphviz/man/renderGraph.html)).

- expr:

  Only used when `lab` is a matrix of labels (as in the `lvmfit`
  method): if TRUE the labels are parsed as expressions.

- debug:

  If TRUE debugging information is printed.

- var:

  Formula or character vector specifying the nodes/variables to alter.

- border:

  Colors of the node borders.

- shape:

  Shape of the nodes (e.g. `"rectangle"`, `"circle"`, `"ellipse"`).

## Value

The assignment forms and the non-assignment forms with `value` (or other
attributes) return the modified object. Otherwise `nodecolor` returns
the fill colors of the nodes, and `edgelabels` the edge labels named by
the edges as in regression formulas, e.g. `"y~x"` for the edge from `x`
to `y`.

## Details

The edges are specified by a formula as in
[`regression()`](https://kkholst.github.io/lava/reference/regression-set.md),
e.g. `y ~ x + z` for the edges from `x` and `z` to `y`, or by the
arguments `to` and `from`. The edge attributes (`value`, `cex`, `lwd`,
`lty`, `col`, `labcol`, `arrowhead`) are either a single value used for
all the edges, or one value per edge, e.g.
`edgelabels(m, y ~ z + x, value = c("a", "b"))` labels the edge from `z`
with `"a"` and the edge from `x` with `"b"`. With several outcomes and
predictors all the edges between them are used, with the predictors
varying fastest:
`edgelabels(m, c(y1, y2) ~ x1 + x2, value = c("a", "b", "c", "d"))`
gives the labels `"a"` (`y1~x1`), `"b"` (`y1~x2`), `"c"` (`y2~x1`) and
`"d"` (`y2~x2`).

The rendering information is used by
[`plot.lvm()`](https://kkholst.github.io/lava/reference/plot.lvm.md) and
[`tikz_lvm()`](https://kkholst.github.io/lava/reference/tikz_lvm.md).

## Author

Klaus K. Holst

## Examples

``` r
m <- lvm(c(y,v)~x+z)
regression(m) <- c(v,x)~z
labels(m) <- c(y=expression(psi), z=expression(zeta))
nodecolor(m,~y+z+x,border=c("white","white","black"),
          labcol="white", lwd=c(1,1,5)) <-  c("orange","indianred","lightgreen")
edgelabels(m,y~z+x, cex=c(2,1.5), col=c("orange","black"),labcol="darkblue",
           arrowhead=c("tee","dot"),
           lwd=c(3,1)) <- expression(phi,rho)
edgelabels(m,c(v,x)~z, labcol="red", cex=0.8,arrowhead="none") <- 2
if (interactive()) {
    plot(m,addstyle=FALSE)
}

# Non-assignment versions (e.g., for use with the pipe operator)
m <- lvm(y ~ x + z)
m <- nodecolor(m, ~ x + z, border = "red", value = "lightblue")
m <- edgelabels(m, y ~ x, col = "blue", value = "a")
nodecolor(m) # fill colors
#>           x           z 
#> "lightblue" "lightblue" 
edgelabels(m)
#> expression(`y~x` = "a")

m <- lvm(y~x)
labels(m) <- list(x="multiple\nlines")
if (interactive()) {
op <- par(mfrow=c(1,2))
plot(m,plain=TRUE)
plot(m)
par(op)

d <- sim(m,100)
e <- estimate(m,d)
plot(e,type="sd")
}
```
