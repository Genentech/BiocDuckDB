# How writeDatapackage() records what a package holds, and the arguments of the
# writers that go with it: the descriptor of the package, the entries of 'package',
# and the order of the entries of the assays.

skip_if_not_installed("SummarizedExperiment")

.wd_resource <- function(name = "features", format = "parquet", path = name) {
    list(name = name, path = path, dimension = "feature", layout = "data_frame",
         format = format, mediatype = "application/vnd.apache.parquet",
         schema = list(fields = list(list(name = "id", type = "integer"))))
}

.wd_write_parts <- function(dir, n_parts = 2L, rows = 3L) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    for (i in seq_len(n_parts)) {
        arrow::write_parquet(data.frame(id = seq_len(rows) + (i - 1L) * rows),
                             file.path(dir, sprintf("part-%d.parquet", i - 1L)))
    }
}

.wd_manifest <- function(path) {
    jsonlite::read_json(file.path(path, "datapackage.json"), simplifyVector = TRUE,
                        simplifyDataFrame = FALSE, simplifyMatrix = FALSE)
}

test_that("the stamps are counted from the files on disk, whatever the descriptor says", {
    out <- tempfile()
    on.exit(unlink(out, recursive = TRUE))
    .wd_write_parts(file.path(out, "features"), n_parts = 3L, rows = 4L)
    res <- .wd_resource()
    res$parts <- 99L           # stale numbers that came with the descriptor
    res$rows <- 99L
    writeDatapackage("summarized_experiment", list(res), out)
    r <- .wd_manifest(out)$resources[[1L]]
    expect_identical(r$parts, 3L)
    expect_identical(r$rows, 12L)
    # a part is added, and the manifest is written again from the one that was read
    arrow::write_parquet(data.frame(id = 100:101), file.path(out, "features", "part-3.parquet"))
    old <- .wd_manifest(out)$resources
    writeDatapackage("summarized_experiment", old, out)
    r <- .wd_manifest(out)$resources[[1L]]
    expect_identical(r$parts, 4L)
    expect_identical(r$rows, 14L)
})

test_that("a resource that is not Parquet, or whose files are not there, has no stamps", {
    out <- tempfile()
    on.exit(unlink(out, recursive = TRUE))
    dir.create(out)
    writeLines("{}", file.path(out, "metadata.json"))
    json <- .wd_resource("meta", format = "json", path = "metadata.json")
    ahead <- .wd_resource("later")        # a descriptor written ahead of its files
    writeDatapackage("summarized_experiment", list(json, ahead), out)
    res <- .wd_manifest(out)$resources
    for (r in res) {
        expect_null(r$parts)
        expect_null(r$rows)
    }
})

test_that("a resource that is marked incomplete, or has no Parquet file, is not written to a manifest", {
    out <- tempfile()
    on.exit(unlink(out, recursive = TRUE))
    .wd_write_parts(file.path(out, "features"))
    file.create(file.path(out, "features", "_INCOMPLETE"))
    expect_error(writeDatapackage("summarized_experiment", list(.wd_resource()), out),
                 "resource 'features' \\(features\\) is marked incomplete")
    unlink(file.path(out, "features", "_INCOMPLETE"))
    unlink(list.files(file.path(out, "features"), full.names = TRUE))
    expect_error(writeDatapackage("summarized_experiment", list(.wd_resource()), out),
                 "has no Parquet files to record")
    expect_false(file.exists(file.path(out, "datapackage.json")))
})

test_that("a number of rows past what an integer holds is written in full", {
    out <- tempfile()
    on.exit(unlink(out, recursive = TRUE))
    .wd_write_parts(file.path(out, "features"))
    testthat::local_mocked_bindings(
        resourceStamps = function(path, rows = TRUE) list(parts = 2L, rows = 3e9),
        .package = "BiocDuckDB")
    writeDatapackage("summarized_experiment", list(.wd_resource()), out)
    txt <- paste(readLines(file.path(out, "datapackage.json"), warn = FALSE), collapse = "\n")
    expect_match(txt, "\"rows\": 3000000000", fixed = TRUE)
})

test_that("the descriptor records properties that describe the package, and nothing else", {
    out <- tempfile()
    on.exit(unlink(out, recursive = TRUE))
    .wd_write_parts(file.path(out, "features"))
    writeDatapackage("summarized_experiment", list(.wd_resource()), out,
                     descriptor = list(name = "my-study", title = "A study",
                                       version = "1.0.0", keywords = c("rna", "single cell"),
                                       licenses = list(list(name = "MIT", path = "LICENSE"))))
    dp <- .wd_manifest(out)
    expect_identical(dp$name, "my-study")
    expect_identical(dp$title, "A study")
    expect_identical(dp$keywords, c("rna", "single cell"))
    expect_identical(dp$licenses[[1L]]$name, "MIT")
    expect_identical(names(dp)[1:2], c("$schema", "writer"))

    bad <- function(d) tryCatch(writeDatapackage("summarized_experiment", list(.wd_resource()),
                                                 tempfile(), descriptor = d),
                                error = function(e) conditionMessage(e))
    expect_match(bad(list(color = "red")), "properties that are not recorded: 'color'")
    expect_match(bad(list("a")), "a name for each")
    expect_match(bad(list(title = 1)), "'descriptor\\$title' must be a single string")
    expect_match(bad(list(keywords = 1:2)), "must be a character vector")
    expect_match(bad(list(licenses = list("MIT"))), "must be a list of lists")
    expect_match(bad(list(name = "My Study")), "lower case letters")
    expect_match(bad(list(title = "x", title = "y")), "each of them once")
})

test_that("the entries of 'package' that a writer uses are named, and any other is an error", {
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(1:6, 3, 2, dimnames = list(paste0("g", 1:3), c("c1", "c2")))))
    out <- tempfile()
    on.exit(unlink(out, recursive = TRUE))
    expect_error(writeParquet(se, out, package = list(model = "summarized_experiment",
                                                      resources = list(), title = "x")),
                 "'package' has entries that are not used: 'title'")
    expect_false(dir.exists(out))
    expect_error(writeParquet(se, out, package = "summarized_experiment"), "must be a list")
    writeParquet(se, out, package = list(model = "summarized_experiment", resources = list(),
                                         descriptor = list(title = "From a package entry")))
    expect_identical(.wd_manifest(out)$title, "From a package entry")
})

test_that("assay_order puts the entries of the assay together by feature or by sample", {
    set.seed(5)
    nr <- 60L; nc <- 50L
    m <- matrix(rpois(nr * nc, 1), nr, nc,
                dimnames = list(paste0("g", seq_len(nr)), paste0("c", seq_len(nc))))
    se <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = m))
    read_assay <- function(p) {
        f <- list.files(file.path(p, "assay_counts"), "[.]parquet$", full.names = TRUE, recursive = TRUE)
        do.call(rbind, lapply(sort(f), function(x) as.data.frame(arrow::read_parquet(x))))
    }
    sorted_by <- function(d, col) !is.unsorted(d[[col]])

    by_sample <- tempfile(); by_feature <- tempfile(); default <- tempfile()
    on.exit(unlink(c(by_sample, by_feature, default), recursive = TRUE))
    writeParquet(se, by_sample, assay_order = "sample")
    writeParquet(se, by_feature, assay_order = "feature")
    writeParquet(se, default)
    expect_true(sorted_by(read_assay(by_sample), "__sample__"))
    expect_true(sorted_by(read_assay(by_feature), "__feature__"))
    # the default is what it was, which is by feature
    expect_true(sorted_by(read_assay(default), "__feature__"))
    # every entry is there, whatever the order
    for (p in c(by_sample, by_feature)) {
        got <- as.matrix(SummarizedExperiment::assay(readParquet(p), "counts"))
        expect_equal(unname(got), unname(m))
        expect_identical(unname(dimnames(got)), unname(dimnames(m)))
    }
    # the feature and sample tables are not affected
    expect_no_error(readParquet(by_sample))
    expect_error(writeParquet(se, tempfile(), assay_order = "cell"),
                 "'assay_order' must be NULL, \"feature\" or \"sample\"")
})

test_that("assay_order applies to the assays of a SingleCellExperiment too", {
    skip_if_not_installed("SingleCellExperiment")
    set.seed(6)
    m <- matrix(rpois(30 * 20, 1), 30, 20, dimnames = list(paste0("g", 1:30), paste0("c", 1:20)))
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = m))
    out <- tempfile()
    on.exit(unlink(out, recursive = TRUE))
    writeParquet(sce, out, assay_order = "sample")
    f <- list.files(file.path(out, "assay_counts"), "[.]parquet$", full.names = TRUE, recursive = TRUE)
    d <- do.call(rbind, lapply(sort(f), function(x) as.data.frame(arrow::read_parquet(x))))
    expect_false(is.unsorted(d[["__sample__"]]))
    expect_s4_class(readParquet(out), "SingleCellExperiment")
})
