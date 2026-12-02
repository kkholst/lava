##' TikZ diagram of a lava model
##'
##' Creates TikZ code (and optionally an svg or pdf figure) of the graph of a
##' lava `lvm` object, e.g. a multistate model created with [mat2lvm()]. The
##' order of the variables in `vars(m)` defines the temporal ordering of the
##' states, and the states are placed left to right in that order.
##'
##' Rendering information stored in the model is used: `labels(m)`,
##' `nodecolor(m)` (fill, border, labcol, shape, lwd) and `edgelabels(m)`
##' (label, col, lty, lwd, labcol). R colours are translated to `\definecolor`.
##' Labels should be character strings (LaTeX math such as `"$\\beta_1$"` can
##' be used); other values (e.g. expressions) are deparsed and used as text.
##'
##' @param m `lvm` object. Directed edges (`regression`) define transitions.
##' @param rows Row placement of the states (row 1 is the top row). Either
##'   - a single integer k: states are assigned to rows 1,...,k cyclically
##'     following the order of `vars(m)`,
##'   - a vector with one row index per state (in the order of `vars(m)`, or
##'     named by state),
##'   - a list where element i is a character vector of the states in row i.
##'
##'   Row positions need not be integers (e.g. 1.5 places a state between
##'   rows 1 and 2).
##' @param cols Column placement of the states (column 1 is the leftmost), for
##'   full control of the positions together with `rows`. Either a vector with
##'   one column position per state (in the order of `vars(m)`, or named by
##'   state), or a list where element i is a character vector of the states in
##'   column i. Positions need not be integers. If NULL (default) the columns
##'   are determined by `layout`.
##' @param layout How the columns are determined when `cols` is NULL.
##'   "compact": a state shares the column of the previous state
##'   when its row is free and it has no transition to/from the states in that
##'   column (states in the same column are thus 'concurrent').
##'   "sequential": each state gets its own column (strict temporal ordering).
##' @param labels Optional labels (named by state or in the order of
##'   `vars(m)`) overriding the model labels. By default `labels(m)` is used
##'   and, for states without a label, the variable name. A newline (`"\n"`) in a label is
##'   translated to a line break.
##' @param escape If TRUE, LaTeX special characters in the model labels, edge
##'   labels (character strings) and variable names are escaped, except inside
##'   math mode, so e.g. `"$a$"` or `"Rate $\\lambda_1$"` work as is. Set to
##'   FALSE to use arbitrary LaTeX code in `labels(m)` and `edgelabels(m)`.
##'   The `labels` argument is always used verbatim.
##' @param text.size Size of the label text: NULL (document default), a LaTeX
##'   size such as "small", "footnotesize", "large", or a font size in pt.
##' @param xsep Horizontal distance between columns (cm).
##' @param ysep Vertical distance between rows (cm).
##' @param node.width Minimum width of the states (cm).
##' @param node.height Minimum height of the states (cm).
##' @param node.style TikZ style of the states.
##' @param edge.style TikZ style of the transitions.
##' @param edge.label.size Size of the edge labels (as `text.size`).
##' @param edge.label.pos Position of the edge labels along the transition
##'   (0 = start, 1 = end).
##' @param edge.label.side Placement of the edge labels: "on" (on top of the
##'   line), "above", "below", "left", "right" (relative to the page), or
##'   "auto"/"swap" (to the left/right of the direction of the transition).
##'   Either a single value, or a vector named by the edges where an unnamed
##'   element is used for the other edges. The edges are named "to~from" as in
##'   regression formulas, e.g. `c("above", "AE~Tx" = "below")` for the
##'   transition from Tx to AE. Labels beside the line are drawn
##'   without the background fill of `edge.label.style`. Empty labels ("")
##'   are not drawn.
##' @param edge.label.style TikZ style of the edge labels.
##' @param bend Bend angle (degrees) for transitions whose straight line would
##'   cross another state. 0 gives straight lines only.
##' @param standalone If TRUE a complete standalone LaTeX document is returned.
##' @param file Optional file name. The format is given by the extension:
##'   ".svg" (requires `latex` and `dvisvgm`), ".pdf" (requires `pdflatex`),
##'   otherwise the TikZ code is written (a standalone document if
##'   `standalone=TRUE`). The figures also require the LaTeX packages
##'   `standalone` and `pgf` (TikZ), e.g. `tlmgr install standalone pgf`.
##' @return Character vector (class "tikz") with the TikZ code.
##' @seealso [mat2lvm()]
##' @examples
##' st <- c("Tx", "Rec", "AE", "Death")
##' m <- matrix(FALSE, 4, 4, dimnames = list(st, st))
##' m["Tx", c("Rec", "AE", "Death")] <- TRUE
##' m[c("Rec", "AE"), "Death"] <- TRUE
##' mod <- mat2lvm(m, labels = c(Tx = "Treatment"))
##' edgelabels(mod, Rec ~ Tx) <- "$\\lambda_1(t)$"
##' tikz_lvm(mod, rows = c(2, 1, 3, 2))
##' \dontrun{
##' tikz_lvm(mod, rows = c(2, 1, 3, 2), file = "msm.svg")
##' }
##' @export
tikz_lvm <- function(m,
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
                            file = NULL) {
  layout <- match.arg(layout)
  sides <- c(on = "", above = "above", below = "below", left = "left",
             right = "right", auto = "auto", swap = "auto, swap")
  bad <- setdiff(edge.label.side, names(sides))
  if (length(bad) > 0)
    stop("'edge.label.side' must be one of: ", paste(names(sides), collapse = ", "))
  v <- lava::vars(m)
  n <- length(v)
  ## Adjacency matrix: rows = from, columns = to
  A <- m$M[v, v, drop = FALSE] != 0

  ## edge.label.side is named by the edges as in regression formulas, "to~from"
  sidenames <- names(edge.label.side)
  if (!is.null(sidenames)) {
    sidenames <- gsub("[[:space:]]", "", sidenames)
    ij <- which(A, arr.ind = TRUE)
    edgenames <- paste0(v[ij[, 2]], "~", v[ij[, 1]])
    bad <- setdiff(sidenames[sidenames != ""], edgenames)
    if (length(bad) > 0)
      stop("Unknown edge(s) in 'edge.label.side': ", paste(bad, collapse = ", "),
           ". Edges are named 'to~from' as in regression formulas, e.g. '",
           edgenames[1], "'")
    names(edge.label.side) <- sidenames
  }
  labelside <- function(key) {
    s <- if (!is.null(sidenames) && key %in% sidenames) edge.label.side[[key]]
         else if (is.null(sidenames)) edge.label.side[[1]]
         else if (any(sidenames == "")) edge.label.side[sidenames == ""][[1]]
         else "on"
    sides[[s]]
  }

  ## Row/column positions given as a list (element i = states at position
  ## i), a vector named by state, or a vector in the order of vars(m)
  placement <- function(pos, what) {
    arg <- paste0(what, "s")
    res <- stats::setNames(rep(NA_real_, n), v)
    if (is.list(pos)) {
      for (i in seq_along(pos)) {
        bad <- setdiff(pos[[i]], v)
        if (length(bad) > 0)
          stop("Unknown state(s) in '", arg, "': ", paste(bad, collapse = ", "))
        res[pos[[i]]] <- i
      }
    } else if (!is.null(names(pos))) {
      bad <- setdiff(names(pos), v)
      if (length(bad) > 0)
        stop("Unknown state(s) in '", arg, "': ", paste(bad, collapse = ", "))
      res[names(pos)] <- pos
    } else {
      if (length(pos) != n)
        stop("'", arg, "' must be a list, a named vector, or have one ",
             "element per state (length(vars(m)) = ", n, ")")
      res[] <- pos
    }
    if (anyNA(res))
      stop("States without a ", if (what == "col") "column" else what, ": ",
           paste(v[is.na(res)], collapse = ", "))
    unname(as.numeric(res))
  }

  ## Row assignment
  if (!is.list(rows) && is.null(names(rows)) && length(rows) == 1 && n > 1) {
    row <- (seq_len(n) - 1) %% rows + 1
  } else {
    row <- placement(rows, "row")
  }

  ## Column assignment
  if (!is.null(cols)) {
    col <- placement(cols, "col")
  } else if (layout == "sequential") {
    col <- seq_len(n)
  } else {
    col <- integer(n)
    cur <- 1
    for (i in seq_len(n)) {
      if (i > 1) {
        here <- which(col[seq_len(i - 1)] == cur)
        if (row[i] %in% row[here] || any(A[here, i] | A[i, here]))
          cur <- cur + 1
      }
      col[i] <- cur
    }
  }

  dup <- duplicated(cbind(row, col)) | duplicated(cbind(row, col), fromLast = TRUE)
  if (any(dup))
    warning("States at the same position: ", paste(v[dup], collapse = ", "))

  ## Labels: user supplied > labels(m) > variable name
  texescape <- function(x) {
    x <- gsub("\\", "\\textbackslash{}", x, fixed = TRUE)
    x <- gsub("([&%$#_{}])", "\\\\\\1", x)
    x <- gsub("~", "\\textasciitilde{}", x, fixed = TRUE)
    gsub("^", "\\textasciicircum{}", x, fixed = TRUE)
  }
  ## Escape the text outside math mode ($...$), keep the math verbatim
  texescape_text <- function(x) {
    vapply(x, function(s) {
      if (is.na(s)) return(s)
      pos <- gregexpr("\\$[^$]+\\$", s)
      math <- regmatches(s, pos)[[1]]
      txt <- texescape(regmatches(s, pos, invert = TRUE)[[1]])
      paste(c(rbind(txt, c(math, ""))), collapse = "")
    }, character(1), USE.NAMES = FALSE)
  }
  setlab <- function(lab, newlab, escape) {
    if (is.null(names(newlab))) {
      if (length(newlab) != n) stop("'labels' must be named or of length n")
      names(newlab) <- v
    }
    newlab <- newlab[names(newlab) %in% v & !is.na(newlab)]
    nm <- names(newlab)
    newlab <- as.character(newlab)
    if (escape) newlab <- texescape_text(newlab)
    lab[nm] <- gsub("\n", "\\\\", newlab, fixed = TRUE)
    lab
  }
  lab <- setlab(stats::setNames(v, v), v, escape)
  mlab <- labels(m)
  if (!is.null(mlab)) lab <- setlab(lab, mlab, escape)
  if (!is.null(labels)) lab <- setlab(lab, labels, FALSE)

  ## Text size
  fontspec <- function(size) {
    sizes <- c(tiny = 5, scriptsize = 7, footnotesize = 8, small = 9,
               normalsize = 10, large = 12, Large = 14.4, LARGE = 17.28,
               huge = 20.74, Huge = 24.88)
    if (is.null(size)) return(list(font = NULL, pt = 10))
    if (is.numeric(size))
      return(list(font = sprintf("\\fontsize{%s}{%s}\\selectfont",
                                 size, round(1.2 * size, 2)), pt = size))
    size <- sub("^\\\\", "", size)
    if (!size %in% names(sizes))
      stop("Text size must be numeric or one of: ",
           paste(names(sizes), collapse = ", "))
    list(font = paste0("\\", size), pt = sizes[[size]])
  }
  font <- fontspec(text.size)
  pt <- font$pt
  efont <- fontspec(edge.label.size)
  node.style <- paste(c(node.style,
                        sprintf("minimum width=%scm", node.width),
                        sprintf("minimum height=%scm", node.height),
                        if (!is.null(font$font)) sprintf("font=%s", font$font)),
                      collapse = ", ")
  edge.label.style <- paste(c(sprintf("pos=%s", edge.label.pos),
                              edge.label.style,
                              if (!is.null(efont$font))
                                sprintf("font=%s", efont$font)),
                            collapse = ", ")

  id <- paste0("s", seq_len(n))
  x <- (col - 1) * xsep
  y <- -(row - 1) * ysep
  fmt <- function(z) as.character(round(z, 4))

  ## R colours -> \definecolor
  coldefs <- character(0)
  tikzcol <- function(col) {
    rgb <- tryCatch(grDevices::col2rgb(col, alpha = TRUE), error = function(e) NULL)
    if (is.null(rgb)) return(col)
    hex <- sprintf("%02X%02X%02X", rgb[1], rgb[2], rgb[3])
    nm <- paste0("mscol", hex)
    if (!nm %in% names(coldefs))
      coldefs[nm] <<- sprintf("\\definecolor{%s}{HTML}{%s}", nm, hex)
    nm
  }
  lwd2tikz <- function(lwd) sprintf("line width=%spt", fmt(0.8 * lwd))
  lty2tikz <- function(lty) {
    if (is.numeric(lty))
      lty <- c("blank", "solid", "dashed", "dotted", "dotdash", "longdash",
               "twodash")[(lty %% 7) + 1]
    switch(lty,
           blank = "draw=none",
           solid = NULL,
           dashed = "dashed",
           dotted = "dotted",
           dotdash = "dash dot",
           longdash = "dash pattern=on 6pt off 2pt",
           twodash = "dash pattern=on 4pt off 1pt on 1pt off 1pt",
           NULL)
  }

  ## Node rendering (lava::nodecolor)
  nr <- m$noderender
  nattr <- function(attr, var) {
    a <- nr[[attr]]
    if (!is.null(a) && var %in% names(a) && !is.na(a[[var]])) a[[var]] else NULL
  }
  geometric <- FALSE
  shape <- stats::setNames(rep("rectangle", n), v)
  nodeopt <- vapply(v, function(var) {
    opt <- character(0)
    s <- nattr("shape", var)
    if (!is.null(s)) {
      s <- switch(s, circle = , doublecircle = "circle",
                  ellipse = , oval = "ellipse",
                  diamond = "diamond",
                  box = , rect = , rectangle = , square = "rectangle",
                  plaintext = , plain = , none = "none", "rectangle")
      if (s %in% c("ellipse", "diamond")) geometric <<- TRUE
      shape[var] <<- s
      opt <- c(opt, switch(s, none = "draw=none", rectangle = "sharp corners",
                           circle = sprintf("circle, minimum width=%scm", node.height),
                           s))
    }
    f <- nattr("fill", var)
    if (!is.null(f)) {
      opt <- c(opt, sprintf("fill=%s", tikzcol(f)))
      alpha <- tryCatch(grDevices::col2rgb(f, alpha = TRUE)[4], error = function(e) 255)
      if (alpha < 255) opt <- c(opt, sprintf("fill opacity=%s", fmt(alpha / 255)),
                                "text opacity=1")
    }
    b <- nattr("col", var)
    if (!is.null(b)) opt <- c(opt, sprintf("draw=%s", tikzcol(b)))
    tc <- nattr("textCol", var)
    if (!is.null(tc)) opt <- c(opt, sprintf("text=%s", tikzcol(tc)))
    lw <- nattr("lwd", var)
    if (!is.null(lw)) opt <- c(opt, lwd2tikz(lw))
    paste(opt, collapse = ", ")
  }, character(1))

  ## Edge rendering (lava::edgelabels). Attributes are stored in
  ## m$edgerender and m$edgerender$futureinfo, named "from~to".
  er <- m$edgerender
  fi <- er$futureinfo
  eattr <- function(attr, key) {
    for (a in list(er[[attr]], fi[[attr]])) {
      if (!is.null(a) && key %in% names(a)) {
        val <- a[[key]]
        if (length(val) > 0 && !(is.atomic(val) && is.na(val))) return(val)
      }
    }
    NULL
  }
  edgelab <- function(key) {
    l <- eattr("label", key)
    if (is.null(l)) return(NULL)
    if (!is.character(l)) l <- paste(deparse(l), collapse = "")
    if (trimws(l) == "") return(NULL)
    if (escape) l <- texescape_text(l)
    gsub("\n", "\\\\", l, fixed = TRUE)
  }
  edgeopt <- function(key) {
    opt <- character(0)
    cl <- eattr("col", key)
    if (!is.null(cl) && cl != "black") opt <- c(opt, sprintf("draw=%s", tikzcol(cl)))
    lt <- eattr("lty", key)
    if (!is.null(lt)) opt <- c(opt, lty2tikz(lt))
    lw <- eattr("lwd", key)
    if (!is.null(lw) && lw != 1) opt <- c(opt, lwd2tikz(lw))
    opt
  }

  ## Approximate node sizes (cm) from the label text, used to detect
  ## transitions that cross other states
  lines <- strsplit(lab, "\\\\\\\\")
  chars <- vapply(lines, function(l)
    max(nchar(gsub("\\\\[a-zA-Z]+|[{}$\\\\]", "", l)), 0), numeric(1))
  em <- pt / 72.27 * 2.54
  textw <- 0.55 * em * chars + 0.3
  texth <- 1.2 * em * lengths(lines) + 0.3
  scale <- ifelse(shape == "ellipse", sqrt(2), ifelse(shape == "diamond", 2, 1))
  w <- pmax(node.width, scale * textw)
  h <- pmax(node.height, scale * texth)
  circ <- shape == "circle"
  w[circ] <- h[circ] <- pmax(node.height, sqrt(textw^2 + texth^2))[circ]
  hw <- w / 2 + 0.1
  hh <- h / 2 + 0.1

  ## Does the segment p0-p1 intersect the box of state l?
  seghit <- function(p0, p1, l) {
    d <- p1 - p0
    lo <- c(x[l] - hw[l], y[l] - hh[l]); hi <- c(x[l] + hw[l], y[l] + hh[l])
    t0 <- 0; t1 <- 1
    for (k in 1:2) {
      if (abs(d[k]) < 1e-12) {
        if (p0[k] < lo[k] || p0[k] > hi[k]) return(FALSE)
      } else {
        ta <- (lo[k] - p0[k]) / d[k]; tb <- (hi[k] - p0[k]) / d[k]
        t0 <- max(t0, min(ta, tb)); t1 <- min(t1, max(ta, tb))
        if (t0 > t1) return(FALSE)
      }
    }
    TRUE
  }
  ## Path from i to j as a polyline: straight (angle 0) or the cubic Bezier
  ## used by TikZ for 'bend left=angle' (negative angle = bend right)
  pathpts <- function(i, j, angle = 0) {
    p0 <- c(x[i], y[i]); p3 <- c(x[j], y[j])
    if (angle == 0) return(rbind(p0, p3))
    rot <- function(u, a) c(u[1] * cos(a) - u[2] * sin(a),
                            u[1] * sin(a) + u[2] * cos(a))
    d <- p3 - p0
    a <- angle * pi / 180
    p1 <- p0 + 0.3915 * rot(d, a)
    p2 <- p3 + 0.3915 * rot(-d, -a)
    t <- seq(0, 1, length.out = 41)
    cbind((1 - t)^3 * p0[1] + 3 * (1 - t)^2 * t * p1[1] + 3 * (1 - t) * t^2 * p2[1] + t^3 * p3[1],
          (1 - t)^3 * p0[2] + 3 * (1 - t)^2 * t * p1[2] + 3 * (1 - t) * t^2 * p2[2] + t^3 * p3[2])
  }
  ## Indices of the states (other than i and j) crossed by the path
  blockers <- function(i, j, angle = 0) {
    p <- pathpts(i, j, angle)
    others <- setdiff(seq_len(n), c(i, j))
    others[vapply(others, function(l)
      any(vapply(seq_len(nrow(p) - 1), function(k)
        seghit(p[k, ], p[k + 1, ], l), logical(1))), logical(1))]
  }
  ## Choose a bend for a transition whose straight line is blocked: prefer the
  ## side away from the blocking states, and the first candidate crossing no
  ## states (otherwise the one crossing the fewest)
  choosebend <- function(i, j, b) {
    cross <- sum(sign((x[j] - x[i]) * (y[b] - y[i]) - (y[j] - y[i]) * (x[b] - x[i])))
    side <- if (cross > 0) -1 else 1
    cand <- c(side * bend, -side * bend, side * bend * 1.6, -side * bend * 1.6)
    nhit <- vapply(cand, function(a) length(blockers(i, j, a)), numeric(1))
    a <- cand[which.min(nhit)]
    sprintf("to[bend %s=%s]", if (a > 0) "left" else "right", fmt(abs(a)))
  }

  nodes <- sprintf("  \\node[%s] (%s) at (%s,%s) {%s};",
                   ifelse(nodeopt == "", "state", paste0("state, ", nodeopt)),
                   id, fmt(x), fmt(y), lab[v])
  edges <- character(0)
  for (i in seq_len(n)) {
    for (j in which(A[i, ])) {
      b <- if (i != j && bend != 0) blockers(i, j) else integer(0)
      if (i == j) {
        path <- "to[loop above]"
      } else if (A[j, i]) {
        ## Transitions in both directions: separate the two arrows
        path <- sprintf("to[bend left=%s]",
                        fmt(if (length(b) > 0) bend else max(bend / 2, 10)))
      } else if (length(b) > 0) {
        path <- choosebend(i, j, b)
      } else {
        path <- "to"
      }
      key <- paste0(v[i], "~", v[j])
      opt <- paste(c("trans", edgeopt(key)), collapse = ", ")
      el <- edgelab(key)
      if (!is.null(el)) {
        tc <- eattr("textCol", key)
        side <- labelside(paste0(v[j], "~", v[i]))
        lopt <- paste(c("elabel",
                        if (side != "") c(side, "fill=none", "outer sep=1.5pt"),
                        if (!is.null(tc) && tc != "black")
                          sprintf("text=%s", tikzcol(tc))),
                      collapse = ", ")
        path <- sprintf("%s node[%s] {%s}", path, lopt, el)
      }
      edges <- c(edges, sprintf("  \\draw[%s] (%s) %s (%s);",
                                opt, id[i], path, id[j]))
    }
  }

  libs <- paste(c("arrows.meta", if (geometric) "shapes.geometric"),
                collapse = ", ")
  res <- c(
    sprintf("%% Requires \\usetikzlibrary{%s}", libs),
    sprintf("\\begin{tikzpicture}[state/.style={%s}, trans/.style={%s}, elabel/.style={%s}]",
            node.style, edge.style, edge.label.style),
    if (length(coldefs) > 0) paste0("  ", coldefs),
    nodes, edges,
    "\\end{tikzpicture}")
  document <- function(classopt = "tikz")
    c(sprintf("\\documentclass[%s,border=2mm]{standalone}", classopt),
      sprintf("\\usetikzlibrary{%s}", libs),
      "\\begin{document}", res[-1], "\\end{document}")
  if (!is.null(file)) {
    ext <- tolower(tools::file_ext(file))
    if (ext == "pdf") {
      compile_tikz(document(), file, "pdf")
    } else if (ext == "svg") {
      compile_tikz(document("tikz,dvisvgm"), file, "svg")
    } else {
      writeLines(if (standalone) document() else res, file)
    }
  }
  if (standalone) res <- document()
  structure(res, class = "tikz")
}

## Compile a standalone LaTeX document to pdf (pdflatex) or svg (latex +
## dvisvgm, with the text converted to paths)
compile_tikz <- function(doc, file, format = c("pdf", "svg")) {
  format <- match.arg(format)
  progs <- if (format == "pdf") "pdflatex" else c("latex", "dvisvgm")
  missing <- progs[Sys.which(progs) == ""]
  if (length(missing) > 0)
    stop("Cannot create ", format, ": ", paste(missing, collapse = ", "),
         " not found (requires a LaTeX installation)")
  tmp <- tempfile("tikz")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  tex <- file.path(tmp, "figure.tex")
  writeLines(doc, tex)
  run <- function(cmd, args) {
    out <- suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE))
    status <- attr(out, "status")
    if (!is.null(status) && status != 0) {
      log <- file.path(tmp, "figure.log")
      err <- if (file.exists(log)) grep("^!", readLines(log), value = TRUE)
      if (length(err) == 0) err <- utils::tail(out, 10)
      if (any(grepl("File `.*' not found", err)))
        err <- c(err, paste("A LaTeX package is missing. The figures require",
                            "the LaTeX packages 'standalone' and 'pgf'",
                            "(e.g. 'tlmgr install standalone pgf')."))
      stop(cmd, " failed:\n", paste(err, collapse = "\n"), call. = FALSE)
    }
  }
  latexargs <- c("-interaction=nonstopmode", "-halt-on-error",
                 paste0("-output-directory=", shQuote(tmp)), shQuote(tex))
  if (format == "pdf") {
    run("pdflatex", latexargs)
    out <- file.path(tmp, "figure.pdf")
  } else {
    run("latex", latexargs)
    out <- file.path(tmp, "figure.svg")
    run("dvisvgm", c("--no-fonts", "--bbox=papersize", paste0("--output=", shQuote(out)),
                     shQuote(file.path(tmp, "figure.dvi"))))
  }
  if (!file.copy(out, file, overwrite = TRUE))
    stop("Could not write ", file)
  invisible(file)
}

##' @export
print.tikz <- function(x, ...) {
  cat(unclass(x), sep = "\n")
  invisible(x)
}
