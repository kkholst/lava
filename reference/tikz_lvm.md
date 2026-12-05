# TikZ diagram of a lava model

Creates TikZ code (and optionally an svg or pdf figure) of the graph of
a lava `lvm` object, e.g. a multistate model created with
[`mat2lvm()`](https://kkholst.github.io/lava/reference/mat2lvm.md). The
order of the variables in `vars(m)` defines the temporal ordering of the
states, and the states are placed left to right in that order.

## Usage

``` r
tikz_lvm(
  m,
  rows = 1,
  cols = NULL,
  layout = c("compact", "sequential"),
  labels = NULL,
  escape = TRUE,
  text.size = NULL,
  xsep = 3,
  ysep = 1.75,
  node.width = 1.6,
  node.height = 0.8,
  node.style = "draw, rounded corners, thick, align=center",
  edge.style = "-{Stealth[length=2.5mm]}, thick",
  edge.label.size = "footnotesize",
  edge.label.pos = 0.5,
  edge.label.side = "on",
  edge.label.style = "fill=white, inner sep=1pt",
  bend = 25,
  standalone = FALSE,
  file = NULL
)
```

## Arguments

- m:

  `lvm` object. Directed edges (`regression`) define transitions.

- rows:

  Row placement of the states (row 1 is the top row). Either

  - a single integer k: states are assigned to rows 1,...,k cyclically
    following the order of `vars(m)`,

  - a vector with one row index per state (in the order of `vars(m)`, or
    named by state),

  - a list where element i is a character vector of the states in row i.

  Row positions need not be integers (e.g. 1.5 places a state between
  rows 1 and 2).

- cols:

  Column placement of the states (column 1 is the leftmost), for full
  control of the positions together with `rows`. Either a vector with
  one column position per state (in the order of `vars(m)`, or named by
  state), or a list where element i is a character vector of the states
  in column i. Positions need not be integers. If NULL (default) the
  columns are determined by `layout`.

- layout:

  How the columns are determined when `cols` is NULL. "compact": a state
  shares the column of the previous state when its row is free and it
  has no transition to/from the states in that column (states in the
  same column are thus 'concurrent'). "sequential": each state gets its
  own column (strict temporal ordering).

- labels:

  Optional labels (named by state or in the order of `vars(m)`)
  overriding the model labels. By default `labels(m)` is used and, for
  states without a label, the variable name. A newline (`"\n"`) in a
  label is translated to a line break.

- escape:

  If TRUE, LaTeX special characters in the model labels, edge labels
  (character strings) and variable names are escaped, except inside math
  mode, so e.g. `"$a$"` or `"Rate $\\lambda_1$"` work as is. Set to
  FALSE to use arbitrary LaTeX code in `labels(m)` and `edgelabels(m)`.
  The `labels` argument is always used verbatim.

- text.size:

  Size of the label text: NULL (document default), a LaTeX size such as
  "small", "footnotesize", "large", or a font size in pt.

- xsep:

  Horizontal distance between columns (cm).

- ysep:

  Vertical distance between rows (cm).

- node.width:

  Minimum width of the states (cm).

- node.height:

  Minimum height of the states (cm).

- node.style:

  TikZ style of the states.

- edge.style:

  TikZ style of the transitions.

- edge.label.size:

  Size of the edge labels (as `text.size`).

- edge.label.pos:

  Position of the edge labels along the transition (0 = start, 1 = end).

- edge.label.side:

  Placement of the edge labels: "on" (on top of the line), "above",
  "below", "left", "right" (relative to the page), or "auto"/"swap" (to
  the left/right of the direction of the transition). Either a single
  value, or a vector named by the edges where an unnamed element is used
  for the other edges. The edges are named "to~from" as in regression
  formulas, e.g. `c("above", "AE~Tx" = "below")` for the transition from
  Tx to AE. Labels beside the line are drawn without the background fill
  of `edge.label.style`. Empty labels ("") are not drawn.

- edge.label.style:

  TikZ style of the edge labels.

- bend:

  Bend angle (degrees) for transitions whose straight line would cross
  another state. 0 gives straight lines only.

- standalone:

  If TRUE a complete standalone LaTeX document is returned.

- file:

  Optional file name. The format is given by the extension: ".svg"
  (requires `latex` and `dvisvgm`), ".pdf" (requires `pdflatex`),
  otherwise the TikZ code is written (a standalone document if
  `standalone=TRUE`). The figures also require the LaTeX packages
  `standalone` and `pgf` (TikZ), e.g. `tlmgr install standalone pgf`.

## Value

Character vector (class "tikz") with the TikZ code.

## Details

Rendering information stored in the model is used: `labels(m)`,
`nodecolor(m)` (fill, border, labcol, shape, lwd) and `edgelabels(m)`
(label, col, lty, lwd, labcol). R colours are translated to
`\definecolor`. Labels should be character strings (LaTeX math such as
`"$\\beta_1$"` can be used); other values (e.g. expressions) are
deparsed and used as text.

## See also

[`mat2lvm()`](https://kkholst.github.io/lava/reference/mat2lvm.md)

## Examples

``` r
st <- c("Tx", "Rec", "AE", "Death")
m <- matrix(FALSE, 4, 4, dimnames = list(st, st))
m["Tx", c("Rec", "AE", "Death")] <- TRUE
m[c("Rec", "AE"), "Death"] <- TRUE
mod <- mat2lvm(m, labels = c(Tx = "Treatment"))
edgelabels(mod, Rec ~ Tx) <- "$\\lambda_1(t)$"
tikz_lvm(mod, rows = c(2, 1, 3, 2))
#> % Requires \usetikzlibrary{arrows.meta}
#> \begin{tikzpicture}[state/.style={draw, rounded corners, thick, align=center, minimum width=1.6cm, minimum height=0.8cm}, trans/.style={-{Stealth[length=2.5mm]}, thick}, elabel/.style={pos=0.5, fill=white, inner sep=1pt, font=\footnotesize}]
#>   \node[state] (s1) at (0,-1.75) {Treatment};
#>   \node[state] (s2) at (3,0) {Rec};
#>   \node[state] (s3) at (3,-3.5) {AE};
#>   \node[state] (s4) at (6,-1.75) {Death};
#>   \draw[trans] (s1) to node[elabel] {$\lambda_1(t)$} (s2);
#>   \draw[trans] (s1) to (s3);
#>   \draw[trans] (s1) to (s4);
#>   \draw[trans] (s2) to (s4);
#>   \draw[trans] (s3) to (s4);
#> \end{tikzpicture}
if (FALSE) { # \dontrun{
tikz_lvm(mod, rows = c(2, 1, 3, 2), file = "msm.svg")
} # }
```
