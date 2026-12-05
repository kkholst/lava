# mat2lvm and tikz_lvm

msm_matrix <- function() {
  st <- c("Tx", "Rec", "AE", "Death")
  m <- matrix(FALSE, 4, 4, dimnames = list(st, st))
  m["Tx", c("Rec", "AE", "Death")] <- TRUE
  m[c("Rec", "AE"), "Death"] <- TRUE
  m
}

# Coordinates of the nodes, named by the node text
tikz_coords <- function(x) {
  nodes <- grep("\\\\node\\[", x, value = TRUE)
  xy <- sub(".* at \\(([^)]*)\\).*", "\\1", nodes)
  res <- do.call(rbind, lapply(strsplit(xy, ","), as.numeric))
  rownames(res) <- sub(".*\\{(.*)\\};$", "\\1", nodes)
  res
}

test_that("mat2lvm", {
  m <- msm_matrix()
  mod <- mat2lvm(m, labels = c(Tx = "Treatment"))
  expect_true(inherits(mod, "lvm"))
  expect_equal(vars(mod), colnames(m))
  expect_equal(mod$M[vars(mod), vars(mod)] != 0, m)
  expect_equal(labels(mod)[["Tx"]], "Treatment")
  # 0/1 matrix gives the same model
  expect_equal(mat2lvm(m * 1)$M, mod$M)
  # Invalid input
  expect_error(mat2lvm(m[, 1:3]), "square")
  m2 <- m
  rownames(m2) <- rev(rownames(m))
  expect_error(mat2lvm(m2), "identical row and column names")
})

test_that("tikz_lvm, nodes and edges", {
  mod <- mat2lvm(msm_matrix(), labels = c(Tx = "Treatment"))
  x <- tikz_lvm(mod, rows = c(2, 1, 3, 2))
  expect_s3_class(x, "tikz")
  expect_equal(sum(grepl("\\\\node\\[", x)), 4)
  expect_equal(sum(grepl("\\\\draw\\[", x)), 5)
  expect_true(any(grepl("{Treatment}", x, fixed = TRUE)))
  expect_true(any(grepl("(s1) to (s4)", x, fixed = TRUE)))
  xy <- tikz_coords(x)
  expect_equal(xy[, 1], c(Treatment = 0, Rec = 3, AE = 3, Death = 6))
  expect_equal(xy[, 2], c(Treatment = -1.75, Rec = 0, AE = -3.5, Death = -1.75))
  expect_output(print(x), "\\\\begin\\{tikzpicture\\}")
  # Special characters are escaped outside math mode
  x <- tikz_lvm(mod, labels = c(Rec = "R_1"), escape = TRUE)
  expect_true(any(grepl("{R_1}", x, fixed = TRUE))) # 'labels' used verbatim
  labels(mod) <- c(Rec = "R_1 & $\\beta_1$")
  x <- tikz_lvm(mod)
  expect_true(any(grepl("{R\\_1 \\& $\\beta_1$}", x, fixed = TRUE)))
})

test_that("tikz_lvm, rows and cols", {
  mod <- mat2lvm(msm_matrix())
  # Sequential layout: one column per state
  xy <- tikz_coords(tikz_lvm(mod, layout = "sequential"))
  expect_equal(unname(xy[, 1]), c(0, 3, 6, 9))
  expect_equal(unname(xy[, 2]), rep(0, 4))
  # List and named vector forms are equivalent
  x1 <- tikz_lvm(mod,
                 rows = list(c("Rec", "Death"), "Tx", "AE"),
                 cols = list("Tx", c("Rec", "AE"), "Death"))
  x2 <- tikz_lvm(mod,
                 rows = c(Death = 1, Tx = 2, Rec = 1, AE = 3),
                 cols = c(Tx = 1, Rec = 2, AE = 2, Death = 3))
  expect_equal(unclass(x1), unclass(x2))
  # Fractional positions
  xy <- tikz_coords(tikz_lvm(mod, rows = 1, cols = c(1, 2, 2.5, 4),
                             xsep = 2))
  expect_equal(unname(xy[, 1]), c(0, 2, 3, 6))
  # Invalid input
  expect_error(tikz_lvm(mod, cols = c(1, 2)), "one element per state")
  expect_error(tikz_lvm(mod, cols = c(Tx = 1)), "States without a column")
  expect_error(tikz_lvm(mod, rows = list("Tx", "Foo")), "Unknown state")
  expect_warning(tikz_lvm(mod, rows = 1, cols = c(1, 1, 2, 3)),
                 "same position: Tx, Rec")
})

test_that("tikz_lvm, rendering information", {
  mod <- mat2lvm(msm_matrix())
  mod <- edgelabels(mod, Rec ~ Tx, col = "red", lty = 2, value = "$\\lambda_1$")
  mod <- edgelabels(mod, AE ~ Tx, value = "")
  mod <- nodecolor(mod, ~ Death, shape = "ellipse", value = "gold")
  x <- tikz_lvm(mod, rows = c(2, 1, 3, 2))
  expect_true(any(grepl("\\definecolor{mscolFF0000}{HTML}{FF0000}", x,
                        fixed = TRUE)))
  e <- grep("(s1) to node", x, fixed = TRUE, value = TRUE)
  expect_length(e, 1)
  expect_match(e, "draw=mscolFF0000, dashed", fixed = TRUE)
  expect_match(e, "{$\\lambda_1$} (s2)", fixed = TRUE)
  # Empty label: no label node
  expect_true(any(grepl("(s1) to (s3)", x, fixed = TRUE)))
  expect_match(grep("(s4)", x, fixed = TRUE, value = TRUE)[1],
               "ellipse, fill=mscolFFD700")
  expect_match(x[1], "shapes.geometric")
  # Label placement
  # Edges named "to~from" as in regression formulas (spaces ignored)
  x <- tikz_lvm(mod, rows = c(2, 1, 3, 2),
                edge.label.side = c("below", "Rec ~ Tx" = "above"))
  expect_match(grep("(s2);", x, fixed = TRUE, value = TRUE),
               "node[elabel, above,", fixed = TRUE)
  expect_error(tikz_lvm(mod, edge.label.side = "top"), "edge.label.side")
  expect_error(tikz_lvm(mod, edge.label.side = c("Tx~Rec" = "above")),
               "Unknown edge")
})

test_that("tikz_lvm, output", {
  mod <- mat2lvm(msm_matrix())
  x <- tikz_lvm(mod, standalone = TRUE)
  expect_match(x[1], "documentclass")
  expect_equal(x[length(x)], "\\end{document}")
  f <- tempfile(fileext = ".tex")
  on.exit(unlink(f))
  tikz_lvm(mod, file = f)
  expect_equal(readLines(f), unclass(tikz_lvm(mod)))

  skip_on_cran()
  skip_if(Sys.which("pdflatex") == "", "pdflatex not available")
  # LaTeX installations may lack the packages used by tikz_lvm
  texfiles <- suppressWarnings(
    system2("kpsewhich", c("standalone.cls", "tikz.sty"), stdout = TRUE))
  skip_if(length(texfiles) < 2, "LaTeX packages standalone/pgf not available")
  f <- tempfile(fileext = ".pdf")
  on.exit(unlink(f), add = TRUE)
  tikz_lvm(mod, rows = 2, file = f)
  expect_true(file.exists(f) && file.size(f) > 0)
  expect_error(tikz_lvm(mod, labels = c(Tx = "\\undefinedmacro"),
                        file = tempfile(fileext = ".pdf")),
               "Undefined control sequence")
})
