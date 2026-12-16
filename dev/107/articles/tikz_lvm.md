# Drawing lava models with TikZ

``` r

library("lava")
```

The function
[`tikz_lvm()`](https://kkholst.github.io/lava/reference/tikz_lvm.md)
creates [TikZ](https://tikz.dev/) code for the graph of an `lvm` model.
It is designed for models where the variables have a natural ordering,
such as multistate models: the variables are placed from left to right
in the order of `vars(m)`, and the user decides which row (and
optionally which column) each variable is placed in. The code can be
included in a LaTeX document, or compiled directly to an SVG or PDF
figure.

``` r

m <- lvm(c("Alive", "Illness", "Death")) |>
  regression(Illness ~ Alive) |>
  regression(Death ~ Illness + Alive)
tikz_lvm(m, rows = 2, file="illnessdeath.svg")
```

![](tikz_lvm_files/figure-html/illnessdeath.svg)

## A multistate model

As an example we consider a multistate model for a clinical trial, where
patients start in the treatment state (`Tx`) and may move to recovery
(`Rec`), an adverse event (`AE`), both recovery and an adverse event
(`Rec+AE`), relapse (`Rel`) or death (`Death`). The possible transitions
are given by a matrix with a row for each state we move *from* and a
column for each state we move *to*:

``` r

st <- "
         Tx   Rec    AE Rec+AE   Rel Death
  Tx     FALSE  TRUE  TRUE  FALSE  TRUE  TRUE
  Rec    FALSE FALSE FALSE   TRUE  TRUE  TRUE
  AE     FALSE FALSE FALSE   TRUE  TRUE  TRUE
  Rec+AE FALSE FALSE FALSE  FALSE  TRUE  TRUE
  Rel    FALSE FALSE FALSE  FALSE FALSE FALSE
  Death  FALSE FALSE FALSE  FALSE FALSE FALSE
"
M <- as.matrix(read.table(text = st, check.names = FALSE))
```

[`mat2lvm()`](https://kkholst.github.io/lava/reference/mat2lvm.md)
converts the matrix to an `lvm` object with a directed edge for each
possible transition. The order of the columns defines the order of the
variables, which
[`tikz_lvm()`](https://kkholst.github.io/lava/reference/tikz_lvm.md)
uses as the temporal ordering of the states:

``` r

m <- mat2lvm(M)
vars(m)
```

    [1] "Tx"     "Rec"    "AE"     "Rec+AE" "Rel"    "Death" 

[`tikz_lvm()`](https://kkholst.github.io/lava/reference/tikz_lvm.md)
returns the TikZ code. The first line lists the TikZ libraries needed to
compile it:

``` r

tikz_lvm(m, rows = 3)
```

    % Requires \usetikzlibrary{arrows.meta}
    \begin{tikzpicture}[state/.style={draw, rounded corners, thick, align=center, minimum width=1.6cm, minimum height=0.8cm}, trans/.style={-{Stealth[length=2.5mm]}, thick}, elabel/.style={pos=0.5, fill=white, inner sep=1pt, font=\footnotesize}]
      \node[state] (s1) at (0,0) {Tx};
      \node[state] (s2) at (3,-1.75) {Rec};
      \node[state] (s3) at (3,-3.5) {AE};
      \node[state] (s4) at (6,0) {Rec+AE};
      \node[state] (s5) at (9,-1.75) {Rel};
      \node[state] (s6) at (9,-3.5) {Death};
      \draw[trans] (s1) to (s2);
      \draw[trans] (s1) to (s3);
      \draw[trans] (s1) to (s5);
      \draw[trans] (s1) to[bend left=25] (s6);
      \draw[trans] (s2) to (s4);
      \draw[trans] (s2) to (s5);
      \draw[trans] (s2) to (s6);
      \draw[trans] (s3) to (s4);
      \draw[trans] (s3) to (s5);
      \draw[trans] (s3) to (s6);
      \draw[trans] (s4) to (s5);
      \draw[trans] (s4) to (s6);
    \end{tikzpicture}

The figure is created by giving a file name with the extension `.svg` or
`.pdf` (this requires a LaTeX installation):

``` r

tikz_lvm(m, rows = 3, file = "msm.svg")
```

![](tikz_lvm_files/figure-html/msm.svg)

A transition whose straight line would cross another state is drawn as a
curve. The curvature is set with `bend` (`bend = 0` gives straight lines
only).

## Placing the states

### Rows

With a single number `rows = k`, the states are assigned to the rows
1,\ldots,k in turn, following the order of `vars(m)`. Row 1 is the top
row:

``` r

tikz_lvm(m, rows = 2, file = "rows2.svg")
```

![](tikz_lvm_files/figure-html/rows2.svg)

The rows can also be given explicitly, either as a list where element i
holds the states of row i, or as a vector with one row per state (in the
order of `vars(m)`, or named by state):

``` r

tikz_lvm(m, rows = list(c("Rec", "Rel"), c("Tx", "Rec+AE"), c("AE", "Death")),
         file = "rowslist.svg")
```

![](tikz_lvm_files/figure-html/rowslist.svg)

The same placement is obtained with `rows = c(2, 1, 3, 2, 1, 3)` or
`rows = c(Tx = 2, Rec = 1, AE = 3, "Rec+AE" = 2, Rel = 1, Death = 3)`.

### Columns

By default (`layout = "compact"`) a state shares the column of the
previous state when its row is free and there are no transitions between
it and the states already in that column. With `layout = "sequential"`
each state gets its own column. Full control over the placement is
obtained with the `cols` argument, which is specified in the same way as
`rows` (column 1 is the leftmost). Positions need not be integers:

``` r

tikz_lvm(m, rows = c(2, 1, 3, 2, 1, 3),
         cols = c(1, 2, 2, 2.75, 3.5, 3.5),
         file = "cols.svg")
```

![](tikz_lvm_files/figure-html/cols.svg)

The distance between the columns and rows is set with `xsep` and `ysep`
(in cm).

## Labels and colours

The rendering information stored in the model is used: node labels from
[`labels()`](https://kkholst.github.io/lava/reference/labels-set.md),
colours and shapes from
[`nodecolor()`](https://kkholst.github.io/lava/reference/labels-set.md),
and edge labels, colours, line types and widths from
[`edgelabels()`](https://kkholst.github.io/lava/reference/labels-set.md).
Labels are character strings, and LaTeX math can be used for the edge
labels:

``` r

m <- mat2lvm(M, labels = c(Tx = "Treat"))
m <- edgelabels(m, Rec ~ Tx, col = "darkgreen", lwd = 2,
                value = "$\\lambda(t)$")
m <- edgelabels(m, AE ~ Tx, lty = 2, value = "$\\alpha_{12}$")
m <- edgelabels(m, to = "Rel", from = "Rec+AE", value = "$\\hat\\beta^2$")
m <- nodecolor(m, ~ Tx, value = "lightblue")
m <- nodecolor(m, ~ Death, border = "red", labcol = "darkred",
               value = "#FFDDDD")
m <- nodecolor(m, ~ Rel, shape = "ellipse", value = "gold")
```

``` r

tikz_lvm(m, rows = c(2, 1, 3, 2, 1, 3), text.size = "small", bend = 20,
         file = "render.svg")
```

![](tikz_lvm_files/figure-html/render.svg)

The size of the text in the states is set with `text.size` and of the
edge labels with `edge.label.size`. By default the edge labels are
placed on the line. With `edge.label.side` they can instead be placed
beside it: `"above"`, `"below"`, `"left"` and `"right"` are relative to
the page, while `"auto"` and `"swap"` place the label to the left and
right of the direction of the edge. The placement can be given for all
edges, or for single edges named as in regression formulas, `"to~from"`
(e.g. `"AE~Tx"` for the transition from `Tx` to `AE`):

``` r

tikz_lvm(m, rows = c(2, 1, 3, 2, 1, 3), text.size = "small", bend = 20,
         edge.label.side = c("above", "AE~Tx" = "swap"),
         file = "side.svg")
```

![](tikz_lvm_files/figure-html/side.svg)

``` r

tikz_lvm(m, text.size = "small", bend = 20,
         rows = c(2, 1, 3, 2, 1, 3),
         cols = c(1, 1, 1, 2, 2, 2),
         edge.label.side = c("left", "Rel~Rec+AE" = "swap"),
         file = "side2.svg")
```

![](tikz_lvm_files/figure-html/side2.svg)

An empty edge label (`value = ""`) removes the label of an edge.

## A structural equation model example

``` r

m <- lvm(c(y1,y2,y3)~u1, c(z1,z2,z3)~u2, u2 ~ u1 + x, u1 ~ x) |>
  nodecolor(~y1+y2+y3, value="orange") |>
  nodecolor(~z1+z2+z3, value="navajowhite1") |>
  nodecolor(~u1+u2, value=c("lightblue", "lavender"), shape="ellipse") |>
  nodecolor(~x, value="palegreen3") |>
  labels(list(y1="$y_1$", y2="$y_2$", y3="$y_3$",
              z1="$z_1$", z2="$z_2$", z3="$z_3$",
              u1="$\\eta_1$", u2="$\\eta_2$", x="$x$"))

# Fixed positions of nodes
rows <- c(y1=1, y2=1, y3=1, z1=1, z2=1, z3=1,
          u1=2, u2=2, x=3)
cols <- c(y1=1, y2=2, y3=3, z1=4, z2=5, z3=6,
          u1=2, u2=5, x=3.5)

tikz_lvm(m, rows = rows, cols = cols,
         text.size = "Large", xsep = 2,
         file = "sem.svg")
```

![](tikz_lvm_files/figure-html/sem.svg)

## Output

The format of the output is given by the extension of `file`:

- `.svg`: SVG figure, compiled with `latex` and `dvisvgm`. The text is
  converted to outlines, so the figure does not depend on the fonts of
  the viewer.
- `.pdf`: PDF figure, compiled with `pdflatex`.
- any other extension: the TikZ code is written to the file.

The figures also require the LaTeX packages `standalone` and `pgf`
(TikZ), which are included in most LaTeX distributions. With TinyTeX
they can be installed with
`tinytex::tlmgr_install(c("standalone", "pgf"))`.

With `standalone = TRUE` the code is a complete LaTeX document that can
be compiled on its own. Otherwise the code can be included in a LaTeX
document that loads the TikZ libraries listed in the first line of the
code:

``` latex
\usepackage{tikz}
\usetikzlibrary{arrows.meta, shapes.geometric}
...
\input{msm.tex}
```
