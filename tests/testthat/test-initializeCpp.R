# Tests the beachmat/tatami fast path for DuckDBArraySeed (initializeCpp.R,
# initializeOptions.R, loadIntoMemory.R). This is a performance optimization
# for anything that already goes through beachmat::initializeCpp (e.g.
# BiocSingular's compute_center/compute_scale); it must never change results,
# and it must never turn previously-working (if slower) code into an error --
# every unsupported case should fall back to beachmat's generic path.
#
# library(testthat); library(BiocDuckDB); source("setup.R"); source("test-initializeCpp.R")

skip_if_not_installed("beachmat")
skip_if_not_installed("BiocSingular")
skip_if_not_installed("irlba")

test_that("initializeCpp on a sparse DuckDBArraySeed returns a real tatami pointer", {
    pqmat <- makeSparseDuckDBMatrix()
    ptr <- beachmat::initializeCpp(pqmat@seed)
    expect_true(inherits(ptr, "externalptr"))
})

test_that(".duckdb_seed_to_sparse_matrix() extracts the projected (datacols) values, not the raw column", {
    # tblconn(table, select = FALSE) returns the table's RAW, unprojected
    # columns; select(conn, all_of(datacol_name)) afterward then selects by
    # the datacols *name*, which silently picks up the raw column whenever a
    # transformed datacol shares its name with the underlying raw column
    # (the common case: a Math/Ops transform rewrites a datacol's expression
    # in place, e.g. value -> log(value + 1), without renaming it). This
    # never errors -- the extracted matrix has the right shape and sparsity,
    # just the wrong (untransformed) values -- so it has to be checked
    # against the actual expected values, not just "did it run".
    pqmat <- makeSparseDuckDBMatrix()
    logmat <- log1p(pqmat)

    extract <- BiocDuckDB:::.duckdb_seed_to_sparse_matrix
    sp <- as.matrix(extract(logmat@seed, memory_limit = 1e9))
    raw <- as.matrix(extract(pqmat@seed, memory_limit = 1e9))

    expect_equal(sp, log1p(raw))
    expect_false(isTRUE(all.equal(sp, raw)))
})

test_that("initializeCpp's fast path gives correct results on a transformed (log1p) DuckDBMatrix", {
    # The direct real-world case the bug above was reported against: PCA
    # (BiocSingular::runSVD -> compute_center) on a log-transformed assay
    # must center on the transformed values, not the raw counts.
    pqmat <- makeSparseDuckDBMatrix()
    logmat <- log1p(pqmat)
    log_dense <- log1p(sparse_dense)

    set.seed(1L)
    oracle <- irlba::irlba(log_dense, nv = 3L, center = TRUE)
    set.seed(1L)
    res <- BiocSingular::runSVD(logmat, k = 3L, center = TRUE, scale = FALSE,
                                BSPARAM = BiocSingular::IrlbaParam())
    expect_equal(res$d, oracle$d, tolerance = 1e-8)
})

test_that("initializeCpp's fast path does not change compute_center/runSVD results", {
    pqmat <- makeSparseDuckDBMatrix()
    # See test-DuckDBMatrix-svd.R: this fixture has near-degenerate singular
    # values, so irlba's unseeded random start vector must be pinned for a
    # reproducible comparison regardless of what ran earlier in the session.
    set.seed(1L)
    oracle <- irlba::irlba(sparse_dense, nv = 3L, center = TRUE)
    set.seed(1L)
    res <- BiocSingular::runSVD(pqmat, k = 3L, center = TRUE, scale = FALSE,
                                BSPARAM = BiocSingular::IrlbaParam())
    expect_equal(res$d, oracle$d, tolerance = 1e-8)
})

test_that("loadIntoMemory() works directly on a DuckDBMatrix or its seed", {
    pqmat <- makeSparseDuckDBMatrix()
    expect_true(inherits(BiocDuckDB::loadIntoMemory(pqmat), "externalptr"))
    expect_true(inherits(BiocDuckDB::loadIntoMemory(pqmat@seed), "externalptr"))
})

test_that("a non-zero-filled seed falls back gracefully instead of erroring", {
    pqmat <- makeSparseDuckDBMatrix()
    bad_seed <- pqmat@seed
    bad_seed@fill <- 1
    expect_no_error(ptr <- beachmat::initializeCpp(bad_seed))
    expect_true(inherits(ptr, "externalptr"))
})

test_that("duckdb.realize = FALSE falls back to beachmat's generic path", {
    pqmat <- makeSparseDuckDBMatrix()
    expect_message(
        ptr <- beachmat::initializeCpp(pqmat@seed, duckdb.realize = FALSE),
        "unknown matrix fallback"
    )
    expect_true(inherits(ptr, "externalptr"))
})

test_that("exceeding memory_limit falls back gracefully instead of erroring", {
    pqmat <- makeSparseDuckDBMatrix()
    old <- initializeOptions("memory_limit", 1)  # guaranteed to be exceeded
    on.exit(initializeOptions("memory_limit", old))
    expect_no_error(ptr <- beachmat::initializeCpp(pqmat@seed))
    expect_true(inherits(ptr, "externalptr"))
})

test_that("the memory_limit guard uses the corrected (not the old, dangerous) bytes-per-nonzero estimate", {
    # The guard's per-nonzero byte estimate was 16 (1 double + 2 integer
    # keys), which assumed row_key/col_key always collect() as integers and
    # ignored that the collected data.frame and the sparse matrix being
    # built from it transiently coexist. Measured empirically on synthetic
    # string- and integer-keyed COO fixtures at several sizes (see
    # initializeCpp.R for the full derivation): 92-214 bytes/nonzero for
    # string keys, ~120 bytes/nonzero for integer keys -- all far above 16,
    # confirming the old estimate could silently let through a case that
    # actually peaks several times over the configured memory_limit.
    #
    # This fixture's exact nnz is known from setup.R's sparse_df, so a
    # memory_limit strictly between the old (16 bytes/nonzero) and new (256
    # bytes/nonzero) estimates demonstrates the gap directly: the old guard
    # would have let this case through, the new one must refuse it.
    pqmat <- makeSparseDuckDBMatrix()
    extract <- BiocDuckDB:::.duckdb_seed_to_sparse_matrix
    nnz <- nrow(sparse_df)

    limit <- nnz * 64
    expect_true(nnz * 16 < limit)   # the old estimate would have passed
    expect_true(nnz * 256 > limit)  # the corrected estimate correctly refuses
    expect_error(extract(pqmat@seed, memory_limit = limit), "exceeds")

    # A limit comfortably above the corrected estimate still succeeds (the
    # guard still isn't a hard "always refuse", just a corrected threshold).
    expect_no_error(extract(pqmat@seed, memory_limit = nnz * 256 * 2))
})

test_that("initializeOptions get/set round-trips", {
    old <- initializeOptions("realize")
    on.exit(initializeOptions("realize", old))
    initializeOptions("realize", FALSE)
    expect_identical(initializeOptions("realize"), FALSE)
})

test_that(".keyPositions is match() on every key column, and skips the hash only for 1..n", {
    kp <- BiocDuckDB:::.keyPositions
    keys <- setNames(1:6, letters[1:6])
    for (v in list(c(3L, 1L, 6L, 3L), c(3, 1, 6, 3), c(2L, NA, 4L), integer(), c(7L, 2L), c(0L, 2L), c(1.5, 2), NA_integer_)) {
        expect_identical(kp(v, keys), match(v, unname(keys)), info = paste(format(v), collapse = " "))
    }
    # an integer64 is read as the number it holds
    expect_identical(kp(bit64::as.integer64(c(4, 2, 2)), keys), c(4L, 2L, 2L))
    expect_identical(kp(bit64::as.integer64(c(4, 9)), keys), c(4L, NA))
    # keys that are not exactly 1..n are looked up
    for (k in list(c(5L, 2L, 9L), 2:7, c(1L, 3L, 5L, 6L), c(1L, 2L, 4L, 3L), c(1L, NA, 3L), 1:6 + 0.5)) {
        v <- c(2L, 3L, 9L, 5L, 7L)
        expect_identical(kp(v, setNames(k, letters[seq_along(k)])), match(v, k), info = paste(format(k), collapse = " "))
    }
    # string keys are looked up
    expect_identical(kp(c("b", "z", "a"), setNames(c("a", "b", "c"), c("x", "y", "z"))), c(2L, NA, 1L))
})

test_that("the sparse matrix of an int64-keyed table is the one of an int32-keyed table", {
    skip_if_not_installed("bit64")
    m <- Matrix::rsparsematrix(40L, 15L, 0.2, rand.x = function(n) rpois(n, 5) + 1)
    dimnames(m) <- list(sprintf("g%02d", 1:40), sprintf("c%02d", 1:15))
    s <- as(m, "TsparseMatrix")
    df <- data.frame(index1 = s@i + 1L, index2 = s@j + 1L, value = s@x)
    keycols <- list(index1 = setNames(1:40, rownames(m)), index2 = setNames(1:15, colnames(m)))
    read_with <- function(d) {
        p <- tempfile(fileext = ".parquet")
        arrow::write_parquet(d, p)
        BiocDuckDB:::.duckdb_seed_to_sparse_matrix(
            DuckDBArray::DuckDBMatrix(p, datacol = "value", keycols = keycols)@seed, 2^31)
    }
    a <- read_with(df)
    df64 <- df
    df64$index1 <- bit64::as.integer64(df$index1)
    df64$index2 <- bit64::as.integer64(df$index2)
    b <- read_with(df64)
    expect_identical(a, b)
    expect_equal(as.matrix(a), as.matrix(m), ignore_attr = FALSE)
})
