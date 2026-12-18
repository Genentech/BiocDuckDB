# The safety of a streamed write and of the manifest: an exclusive claim of the
# directory, an atomic manifest, the descriptor that goes into it, and the
# foreign keys that a hand-built descriptor carries.

blocks_of <- function(chunks) function(i) if (i <= length(chunks)) chunks[[i]] else NULL

test_that("a streamed write refuses a directory that already holds files", {
    tf <- tempfile(); on.exit(unlink(tf, recursive = TRUE), add = TRUE)
    path <- file.path(tf, "t")
    writeStreamingResource(blocks_of(list(data.frame(v = 1:3), data.frame(v = 4:6))),
                           path = path, dimension = "unbound", keycol = NULL, index_max = 6)
    before <- list.files(path)
    expect_error(
        writeStreamingResource(blocks_of(list(data.frame(v = 9L))),
                               path = path, dimension = "unbound", keycol = NULL, index_max = 1),
        "already exists and is not empty")
    # nothing was changed, and no part of the first write was left beside a new one
    expect_identical(list.files(path), before)
    got <- as.data.frame(DuckDBDataFrame::DuckDBDataFrame(path, keycol = "__index__"))
    expect_identical(sort(got$v), 1:6)

    f <- file.path(tf, "a_file"); file.create(f)
    expect_error(writeStreamingResource(blocks_of(list(data.frame(v = 1L))), path = f,
                                        dimension = "unbound", keycol = NULL, index_max = 1),
                 "not a directory")
})

test_that("an empty directory is taken, and the marker is there before the first block is built", {
    tf <- tempfile(); on.exit(unlink(tf, recursive = TRUE), add = TRUE)
    path <- file.path(tf, "t"); dir.create(path, recursive = TRUE)
    seen <- NULL
    res <- writeStreamingResource(
        function(i) {
            if (i == 1L) seen <<- file.exists(file.path(path, "_INCOMPLETE"))
            if (i == 1L) data.frame(v = 1:2) else NULL
        },
        path = path, dimension = "unbound", keycol = NULL, index_max = 2)
    expect_true(seen)
    expect_false(file.exists(file.path(path, "_INCOMPLETE")))
    expect_false(is.null(res))

    # a producer that fails while it builds the first block leaves the marker
    path2 <- file.path(tf, "u")
    expect_error(writeStreamingResource(function(i) stop("the source is gone"), path = path2,
                                        dimension = "unbound", keycol = NULL),
                 "the source is gone")
    expect_true(file.exists(file.path(path2, "_INCOMPLETE")))
    expect_error(DuckDBDataFrame::DuckDBDataFrame(path2), "incomplete|no Parquet")
})

test_that("an empty stream gives back the directory it made", {
    tf <- tempfile(); on.exit(unlink(tf, recursive = TRUE), add = TRUE)
    path <- file.path(tf, "t")
    expect_null(writeStreamingResource(function(i) NULL, path = path,
                                       dimension = "unbound", keycol = NULL))
    expect_false(dir.exists(path))
    dir.create(path)
    expect_null(writeStreamingResource(function(i) NULL, path = path,
                                       dimension = "unbound", keycol = NULL))
    expect_true(dir.exists(path))
    expect_length(list.files(path, all.files = TRUE, no.. = TRUE), 0L)
})

test_that("the manifest holds no n_rows, and is replaced as a whole", {
    tf <- tempfile(); on.exit(unlink(tf, recursive = TRUE), add = TRUE)
    res <- writeStreamingResource(blocks_of(list(data.frame(v = 1:3))),
                                  path = file.path(tf, "tbl"), dimension = "unbound",
                                  keycol = NULL, index_max = 3, name = "tbl")
    expect_identical(res[[1L]][["n_rows"]], 3)
    writeDatapackage("summarized_experiment", res, tf)
    manifest <- file.path(tf, "datapackage.json")
    m <- jsonlite::read_json(manifest)
    expect_null(m$resources[[1L]][["n_rows"]])
    expect_identical(m$resources[[1L]][["rows"]], 3L)
    # no temporary file is left beside it
    expect_identical(sort(list.files(tf, all.files = TRUE, no.. = TRUE)), c("datapackage.json", "tbl"))

    # a write that fails while the file is written leaves the earlier manifest
    before <- readLines(manifest)
    local_mocked_bindings(write_json = function(...) stop("disk full"), .package = "BiocDuckDB")
    expect_error(writeDatapackage("summarized_experiment", res, tf), "disk full")
    expect_identical(readLines(manifest), before)
    expect_identical(sort(list.files(tf, all.files = TRUE, no.. = TRUE)), c("datapackage.json", "tbl"))
})

test_that("addForeignKeys adds a key once, and refuses a field that is not there or holds lists", {
    res <- list(list(name = "dim", path = "dim", schema = list(fields = list(list(name = "k", type = "integer")))),
                list(name = "gp", path = "gp", format = "parquet",
                     schema = list(fields = list(list(name = "panel", type = "integer"),
                                                 list(name = "genes", type = "array"),
                                                 list(name = "gene", type = "string")))))
    fk <- list(fields = "gene", reference = list(resource = "features", fields = "__name__"))
    out <- addForeignKeys(res, list(fk))
    expect_length(out[[2L]][["schema"]][["foreignKeys"]], 1L)
    expect_null(out[[1L]][["schema"]][["foreignKeys"]])
    again <- addForeignKeys(out, list(fk))
    expect_identical(again, out)
    # one descriptor in, one descriptor out
    one <- addForeignKeys(res[[2L]], list(fk))
    expect_identical(one[["name"]], "gp")
    expect_length(one[["schema"]][["foreignKeys"]], 1L)
    # composite keys, and a second key beside the first
    two <- addForeignKeys(out, list(list(fields = c("panel", "gene"),
        reference = list(resource = "x", fields = c("a", "b")))))
    expect_length(two[[2L]][["schema"]][["foreignKeys"]], 2L)

    expect_error(addForeignKeys(res, list(list(fields = "nope",
        reference = list(resource = "features", fields = "__name__")))), "not a field")
    expect_error(addForeignKeys(res, list(list(fields = "genes",
        reference = list(resource = "features", fields = "__name__")))), "holds a list")
    expect_error(addForeignKeys(res, list(list(fields = "gene", reference = list(resource = "f")))),
                 "must be a list with 'fields'")
})

test_that("checkParquet reports a foreign key on a list field, a missing field, and, deep, a missing value", {
    skip_if_not_installed("arrow")
    tf <- tempfile(); on.exit(unlink(tf, recursive = TRUE), add = TRUE)
    dir.create(tf)
    for (nm in c("features", "samples", "panels")) dir.create(file.path(tf, nm))
    arrow::write_parquet(data.frame(`__feature__` = 1:3, `__name__` = c("g1", "g2", "g3"), check.names = FALSE),
                         file.path(tf, "features", "part-0.parquet"))
    arrow::write_parquet(data.frame(`__sample__` = 1:2, `__name__` = c("s1", "s2"), check.names = FALSE),
                         file.path(tf, "samples", "part-0.parquet"))
    arrow::write_parquet(data.frame(panel = 1:2, gene = c("g1", "gX"), stringsAsFactors = FALSE),
                         file.path(tf, "panels", "part-0.parquet"))
    f <- function(...) lapply(list(...), function(x) list(name = x[[1L]], type = x[[2L]]))
    res <- list(
        list(name = "features", path = "features", format = "parquet", dimension = "feature",
             layout = "data_frame", schema = list(fields = f(c("__feature__", "integer"), c("__name__", "string")),
             primaryKey = "__name__", sortOrder = list(list(field = "__feature__")))),
        list(name = "samples", path = "samples", format = "parquet", dimension = "sample",
             layout = "data_frame", schema = list(fields = f(c("__sample__", "integer"), c("__name__", "string")),
             primaryKey = "__name__", sortOrder = list(list(field = "__sample__")))),
        list(name = "panels", path = "panels", format = "parquet", dimension = "unbound",
             layout = "data_frame", schema = list(fields = f(c("panel", "integer"), c("gene", "string")))))
    res <- lapply(res, function(r) { r$mediatype <- "application/vnd.apache.parquet"; r })
    good <- list(list(fields = "gene", reference = list(resource = "features", fields = "__name__")))
    res[[3L]] <- addForeignKeys(res[[3L]], good)
    writeDatapackage("summarized_experiment", res, tf)
    msgs <- function(deep) {
        chk <- checkParquet(tf, deep = deep)
        as.character(chk[["problems"]][["message"]])
    }
    expect_false(any(grepl("foreign key", msgs(FALSE))))
    expect_true(any(grepl("'gene' holds 1 value\\(s\\) that '__name__' of 'features' does not hold", msgs(TRUE))))

    res[[3L]][["schema"]][["fields"]] <- c(res[[3L]][["schema"]][["fields"]], f(c("genes", "array")))
    res[[3L]][["schema"]][["foreignKeys"]] <- list(
        list(fields = "genes", reference = list(resource = "features", fields = "__feature__")),
        list(fields = "gene", reference = list(resource = "features", fields = "nope")),
        list(fields = "panel_x", reference = list(resource = "features", fields = "__name__")))
    writeDatapackage("summarized_experiment", res, tf)
    m <- msgs(FALSE)
    expect_true(any(grepl("holds a list for each row", m)))
    expect_true(any(grepl("refers to the field 'nope' of 'features'", m)))
    expect_true(any(grepl("names the field 'panel_x'", m)))
})

test_that("strict_rows turns a streamed total that is not expected_rows into an error that leaves the marker", {
    tf <- tempfile(); on.exit(unlink(tf, recursive = TRUE), add = TRUE)
    blocks <- blocks_of(list(data.frame(v = 1:3)))
    expect_warning(
        writeStreamingResource(blocks, path = file.path(tf, "w"), dimension = "unbound",
                               keycol = NULL, index_max = 5, expected_rows = 5), "expected")
    e <- expect_error(
        writeStreamingResource(blocks, path = file.path(tf, "e"), dimension = "unbound",
                               keycol = NULL, index_max = 5, expected_rows = 5, strict_rows = TRUE),
        "streamed 3 rows but 5 were expected \\(-2\\)", class = "biocduckdb_lossy_error")
    expect_true(file.exists(file.path(tf, "e", "_INCOMPLETE")))
    expect_error(DuckDBDataFrame::DuckDBDataFrame(file.path(tf, "e"), keycol = "__index__"),
                 "marked incomplete")
    # a total that is the expected one is no error, and strict_rows is a flag
    expect_no_error(writeStreamingResource(blocks, path = file.path(tf, "ok"), dimension = "unbound",
                                           keycol = NULL, index_max = 3, expected_rows = 3, strict_rows = TRUE))
    expect_false(file.exists(file.path(tf, "ok", "_INCOMPLETE")))
    expect_error(writeStreamingResource(blocks, path = file.path(tf, "x"), dimension = "unbound",
                                        keycol = NULL, strict_rows = NA), "'strict_rows' must be TRUE or FALSE")
})
