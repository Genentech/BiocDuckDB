# The rows of a SingleCellExperiment that was read are subset with the row data and
# the assays lazy. A SingleCellExperiment keeps its row data as the mcols of its
# rowRanges, which GenomicRanges refuses when it has row names; DuckDBDataFrame
# 1.0.7 drops the labels of a table that S4Vectors strips (rownames(x) <- NULL), so
# that the subset works, and the rows are found by their keys.

.lazy_sce <- function() {
    m <- matrix(as.integer((seq_len(60) * 7L) %% 11L), 6L, 10L,
                dimnames = list(paste0("g", 1:6), paste0("c", 1:10)))
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = m),
        rowData = S4Vectors::DataFrame(sym = paste0("S", 1:6), len = c(10, 20, 30, 40, 50, 60),
                                       row.names = rownames(m)),
        colData = S4Vectors::DataFrame(g = rep(c("a", "b"), 5), row.names = colnames(m)))
    d <- tempfile("lazysce")
    writeParquet(sce, d)
    list(dir = d, m = m, x = readParquet(d))
}

.agrees <- function(r, m, i, j) {
    expect_identical(rownames(r), rownames(m)[i])
    expect_identical(colnames(r), colnames(m)[j])
    expect_equal(unname(as.matrix(SummarizedExperiment::assay(r, "counts"))), unname(m[i, j, drop = FALSE]))
    rd <- as.data.frame(SummarizedExperiment::rowData(r))
    expect_identical(unname(as.character(rd[["sym"]])), paste0("S", 1:6)[i])
    expect_equal(unname(rd[["len"]]), c(10, 20, 30, 40, 50, 60)[i])
    cd <- as.data.frame(SummarizedExperiment::colData(r))
    expect_identical(unname(as.character(cd[["g"]])), rep(c("a", "b"), 5)[j])
}

test_that("the rows of a lazily read SingleCellExperiment are subset, in any order", {
    t <- .lazy_sce()
    on.exit(unlink(t$dir, recursive = TRUE))
    all_cols <- 1:10
    .agrees(t$x[1:5, ], t$m, 1:5, all_cols)
    .agrees(t$x[c(5, 2, 3), ], t$m, c(5, 2, 3), all_cols)
    .agrees(t$x[c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE), ], t$m, c(1, 3, 5), all_cols)
    .agrees(t$x[c("g4", "g1"), ], t$m, c(4, 1), all_cols)
    .agrees(t$x[2:4, c(7, 1, 3)], t$m, 2:4, c(7, 1, 3))
    .agrees(t$x[1:5, ][2:3, ], t$m, 2:3, all_cols)
    .agrees(head(t$x, 3), t$m, 1:3, all_cols)
})

test_that("a subset of the rows is still lazy", {
    t <- .lazy_sce()
    on.exit(unlink(t$dir, recursive = TRUE))
    r <- t$x[1:5, ]
    expect_s4_class(SummarizedExperiment::assay(r, "counts"), "DelayedMatrix")
    expect_s4_class(SummarizedExperiment::rowData(r), "DuckDBDataFrame")
})

test_that("a subset of the rows can be written, and read back", {
    t <- .lazy_sce()
    out <- tempfile("lazysub")
    on.exit(unlink(c(t$dir, out), recursive = TRUE))
    writeParquet(t$x[c(5, 2, 3), ], out)
    .agrees(readParquet(out), t$m, c(5, 2, 3), 1:10)
})
