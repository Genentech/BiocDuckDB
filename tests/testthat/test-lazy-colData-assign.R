# A lazy colData (a DuckDBDataFrame) in a real SingleCellExperiment takes
# assignments of plain R vectors. This is the DuckDBDataFrame `[[<-` that
# SingleCellExperiment machinery calls, and it is tested here because this is the
# package that depends on SingleCellExperiment; DuckDBDataFrame does not.

test_that("[[<- works end to end on a real SingleCellExperiment's lazy colData", {
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(seq_len(20), nrow = 4)),
        colData = S4Vectors::DataFrame(g = letters[1:5]))
    d <- tempfile("lazycd")
    on.exit(unlink(d, recursive = TRUE))
    writeParquet(se, d)
    cd <- SummarizedExperiment::colData(readParquet(d))
    expect_s4_class(cd, "DuckDBDataFrame")

    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = matrix(seq_len(20), nrow = 4)),
        colData = cd)
    sce$qc_pass <- c(TRUE, TRUE, FALSE, TRUE, FALSE)
    expect_equal(unname(as.vector(sce$qc_pass)), c(TRUE, TRUE, FALSE, TRUE, FALSE))
    expect_identical(unname(as.character(sce$g)), letters[1:5])
})
