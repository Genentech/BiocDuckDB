# Freezing the lazy chain of a DuckDBMatrix that a solver multiplies in a loop: the
# frozen matrix is the same matrix, and the fallback of DuckDBIrlbaParam freezes.

skip_if_not_installed("BiocSingular")
skip_if_not_installed("irlba")

.frozen_cases <- function() {
    m <- makeSparseDuckDBMatrix()
    nz <- normalizeCounts(m)
    list(plain = m,
         normalized = nz,
         normalized_none = normalizeCounts(m, transform = "none"),
         arithmetic = (m * 2 + 1)[2:30, ] - 1,
         subset_of_normalized = nz[c(3L, 5L, 7L, 11L, 2L), c(1:4, 9:15)],
         chain = log2(normalizeCounts(m, transform = "none") + 1) * 3)
}

test_that("a frozen DuckDBMatrix is the same matrix, for plain and deep chains", {
    for (nm in names(cases <- .frozen_cases())) {
        x <- cases[[nm]]
        fz <- BiocDuckDB:::.freezeDuckDBMatrix(x)
        expect_true(is(fz, class(x)), info = nm)
        expect_identical(dim(fz), dim(x), info = nm)
        expect_identical(dimnames(fz), dimnames(x), info = nm)
        expect_equal(as.matrix(fz), as.matrix(x), tolerance = 1e-12, info = nm)
        # the operations that a solver makes
        set.seed(1L)
        v <- rnorm(ncol(x)); w <- rnorm(nrow(x))
        expect_equal(unname(as.vector(x %*% v)), unname(as.vector(fz %*% v)), tolerance = 1e-10, info = nm)
        expect_equal(unname(as.vector(w %*% x)), unname(as.vector(w %*% fz)), tolerance = 1e-10, info = nm)
        expect_equal(MatrixGenerics::colSums(fz), MatrixGenerics::colSums(x), tolerance = 1e-10, info = nm)
        expect_equal(MatrixGenerics::rowSums(fz[2:4, ]), MatrixGenerics::rowSums(x[2:4, ]), tolerance = 1e-10, info = nm)
        # the matrix that was given is not changed
        expect_equal(as.matrix(x), as.matrix(cases[[nm]]), info = nm)
    }
})

test_that("a deep chain is frozen once, and a frozen or plain query is left as it is", {
    nz <- normalizeCounts(makeSparseDuckDBMatrix())
    fz <- BiocDuckDB:::.freezeDuckDBMatrix(nz)
    expect_false(identical(fz@seed@table@conn, nz@seed@table@conn))
    # the text is the query of the chain, held as a base query that dbplyr does not expand again
    expect_s3_class(fz@seed@table@conn[["lazy_query"]], "lazy_base_query")
    expect_identical(colnames(fz@seed@table@conn), colnames(nz@seed@table@conn))
    # a second freeze finds nothing to expand
    again <- BiocDuckDB:::.freezeDuckDBMatrix(fz)
    expect_identical(again@seed@table@conn, fz@seed@table@conn)
    # something that is not a DuckDBMatrix is returned as it is
    expect_identical(BiocDuckDB:::.freezeDuckDBMatrix(sparse_dense), sparse_dense)
})

test_that("a query with a window order or groups is not frozen", {
    conn <- DuckDBDataFrame::tblconn(makeSparseDuckDBMatrix()@seed@table, select = FALSE)
    ordered <- dbplyr::window_order(conn, dplyr::desc(!!as.name(colnames(conn)[1L])))
    expect_identical(BiocDuckDB:::.freezeConn(ordered), ordered)
    grouped <- dplyr::group_by(dplyr::mutate(conn, extra = 1), !!as.name(colnames(conn)[1L]))
    expect_identical(BiocDuckDB:::.freezeConn(grouped), grouped)
    # an ungrouped, unordered chain is frozen and gives the same rows
    chain <- dplyr::filter(dplyr::mutate(conn, extra = 2 * 3), !!as.name(colnames(conn)[1L]) > 0)
    fz <- BiocDuckDB:::.freezeConn(chain)
    expect_s3_class(fz[["lazy_query"]], "lazy_base_query")
    key <- as.name(colnames(conn)[1L])
    expect_equal(dplyr::collect(dplyr::arrange(fz, !!key, !!as.name(colnames(conn)[2L]))),
                 dplyr::collect(dplyr::arrange(chain, !!key, !!as.name(colnames(conn)[2L]))))
})

test_that("DuckDBIrlbaParam freezes the matrix that it falls back on, and the result is the oracle's", {
    nz <- normalizeCounts(makeSparseDuckDBMatrix(), transform = "none")
    dense <- as.matrix(nz)
    k <- 3L
    frozen_calls <- 0L
    original <- BiocDuckDB:::.freezeDuckDBMatrix
    local_mocked_bindings(.freezeDuckDBMatrix = function(x) {
        frozen_calls <<- frozen_calls + 1L
        original(x)
    }, .package = "BiocDuckDB")
    set.seed(1L)
    oracle <- irlba::irlba(dense, nv = k, center = TRUE)
    set.seed(1L)
    res <- BiocSingular::runSVD(nz, k = k, center = TRUE,
                                BSPARAM = DuckDBIrlbaParam(memory_limit = 1))
    expect_identical(frozen_calls, 1L)
    expect_equal(res$d, oracle$d, tolerance = 1e-8)
    expect_equal(abs(unname(res$v)), abs(oracle$v), tolerance = 1e-6)
    # and the same as the fallback of before, which did not freeze
    local_mocked_bindings(.freezeDuckDBMatrix = function(x) x, .package = "BiocDuckDB")
    set.seed(1L)
    plain <- BiocSingular::runSVD(nz, k = k, center = TRUE,
                                  BSPARAM = DuckDBIrlbaParam(memory_limit = 1))
    expect_equal(res$d, plain$d, tolerance = 1e-10)
    expect_equal(unname(res$u), unname(plain$u), tolerance = 1e-8)

    # the way in memory does not freeze
    frozen_calls <- 0L
    local_mocked_bindings(.freezeDuckDBMatrix = function(x) { frozen_calls <<- frozen_calls + 1L; x },
                          .package = "BiocDuckDB")
    BiocSingular::runSVD(nz, k = k, center = TRUE, BSPARAM = DuckDBIrlbaParam())
    expect_identical(frozen_calls, 0L)
})
