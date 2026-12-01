# A raster is referred to by the metadata.json in its directory. What it says is
# read on the word of the package, so a reference can only name a place inside
# the directory of the raster, as a path in the manifest can only name a place
# inside the package. A Zarr store is the exception, and is read only if it is one.

.ref_dir <- function(meta = NULL, text = NULL) {
    d <- tempfile("raster")
    dir.create(d)
    if (!is.null(meta))
        jsonlite::write_json(meta, file.path(d, "metadata.json"), auto_unbox = TRUE)
    if (!is.null(text))
        writeLines(text, file.path(d, "metadata.json"))
    d
}

.ref_read <- function(d) .readParquetRasterRef(d, list(name = "r", path = basename(d)))

.ref_png <- function(d, name = "image.png") {
    f <- file.path(d, name)
    grDevices::png(f, width = 8, height = 8)
    graphics::par(mar = c(0, 0, 0, 0))
    graphics::plot.new()
    grDevices::dev.off()
    f
}

test_that("a directory with no metadata.json is returned as it is", {
    d <- .ref_dir()
    on.exit(unlink(d, recursive = TRUE))
    res <- .ref_read(d)
    expect_identical(res$path, d)
})

test_that("an image that is inside the directory of the raster is read", {
    skip_if_not_installed("SpatialExperiment")
    d <- .ref_dir(list(name = "r", type = "image", file_path = "image.png"))
    on.exit(unlink(d, recursive = TRUE))
    .ref_png(d)
    expect_s4_class(.ref_read(d), "StoredSpatialImage")
})

test_that("a file_path that leaves the directory, is absolute or is a URL is refused", {
    skip_if_not_installed("SpatialExperiment")
    for (fp in c("/etc/hosts", "../../../../etc/hosts", "sub/../../x.png",
                 "https://example.org/x.png", "C:/Windows/x.png", "~/x.png",
                 "file:///etc/hosts", "\\\\server\\share\\x.png")) {
        d <- .ref_dir(list(name = "r", type = "image", file_path = fp))
        err <- tryCatch(.ref_read(d), error = function(e) e)
        expect_s3_class(err, "biocduckdb_resource_error")
        expect_match(conditionMessage(err), "resource 'r'", info = fp)
        expect_match(conditionMessage(err), "not a path inside the directory of the raster",
                     info = fp)
        unlink(d, recursive = TRUE)
    }
})

test_that("a relative path is a place in the directory of the raster, and not in the working directory", {
    skip_if_not_installed("SpatialExperiment")
    d <- .ref_dir(list(name = "r", type = "image", file_path = "elsewhere.png"))
    other <- tempfile("cwd")
    dir.create(other)
    on.exit(unlink(c(d, other), recursive = TRUE))
    .ref_png(other, "elsewhere.png")        # in the working directory, not in the raster
    old <- setwd(other)
    on.exit(setwd(old), add = TRUE, after = FALSE)
    w <- tryCatch(.ref_read(d), warning = function(w) w)
    expect_s3_class(w, "warning")
    expect_match(conditionMessage(w), "raster 'r' is left out: its image file")
    expect_match(conditionMessage(w), "does not exist")
})

test_that("a zarr_path that leaves the directory is refused", {
    for (zp in c("../store.zarr", "sub/../../store.zarr", "https://example.org/s.zarr")) {
        d <- .ref_dir(list(name = "r", type = "label", zarr_path = zp))
        err <- tryCatch(.ref_read(d), error = function(e) e)
        expect_s3_class(err, "biocduckdb_resource_error")
        expect_match(conditionMessage(err), "not a path inside the directory of the raster",
                     info = zp)
        unlink(d, recursive = TRUE)
    }
})

test_that("an absolute zarr_path, which the writer records, is read only if it is a Zarr store", {
    notstore <- tempfile("notstore")
    dir.create(notstore)
    on.exit(unlink(notstore, recursive = TRUE))
    d <- .ref_dir(list(name = "r", type = "label", zarr_path = notstore))
    w <- tryCatch(.ref_read(d), warning = function(w) w)
    expect_match(conditionMessage(w), "is not a Zarr store")
    unlink(d, recursive = TRUE)

    d <- .ref_dir(list(name = "r", type = "label", zarr_path = file.path(notstore, "nope")))
    w <- tryCatch(.ref_read(d), warning = function(w) w)
    expect_match(conditionMessage(w), "does not exist")
    unlink(d, recursive = TRUE)

    # a file is not a store, whatever it is called
    hosts <- tempfile("file")
    writeLines("x", hosts)
    d <- .ref_dir(list(name = "r", type = "label", zarr_path = hosts))
    w <- tryCatch(.ref_read(d), warning = function(w) w)
    expect_match(conditionMessage(w), "is not a Zarr store")
    unlink(c(d, hosts), recursive = TRUE)
})

test_that("a store that looks like Zarr and cannot be opened without ZarrArray says so", {
    skip_if(requireNamespace("ZarrArray", quietly = TRUE), "ZarrArray is installed")
    store <- tempfile("store")
    dir.create(store)
    writeLines("{}", file.path(store, ".zarray"))
    on.exit(unlink(store, recursive = TRUE))
    d <- .ref_dir(list(name = "r", type = "label", zarr_path = store))
    w <- tryCatch(.ref_read(d), warning = function(w) w)
    expect_match(conditionMessage(w), "needs the ZarrArray package")
    unlink(d, recursive = TRUE)
})

test_that("a metadata.json that is empty, a directory or not JSON is a classed error", {
    d <- .ref_dir()
    file.create(file.path(d, "metadata.json"))      # no bytes at all
    err <- tryCatch(.ref_read(d), error = function(e) e)
    expect_s3_class(err, "biocduckdb_resource_error")
    expect_match(conditionMessage(err), "empty, or is not a regular file")
    unlink(d, recursive = TRUE)

    d <- .ref_dir()
    dir.create(file.path(d, "metadata.json"))
    err <- tryCatch(.ref_read(d), error = function(e) e)
    expect_s3_class(err, "biocduckdb_resource_error")
    unlink(d, recursive = TRUE)

    d <- .ref_dir(text = "{not json")
    err <- tryCatch(.ref_read(d), error = function(e) e)
    expect_s3_class(err, "biocduckdb_manifest_error")
    expect_match(conditionMessage(err), "metadata.json")
    unlink(d, recursive = TRUE)
})

test_that("a reference that is not a path is an error", {
    for (fp in list(1, TRUE, c("a.png", "b.png"), "")) {
        d <- .ref_dir(list(name = "r", type = "image", file_path = fp))
        err <- tryCatch(.ref_read(d), error = function(e) e)
        expect_s3_class(err, "biocduckdb_resource_error")
        expect_match(conditionMessage(err), "'file_path' that is not a path")
        unlink(d, recursive = TRUE)
    }
})

test_that("a raster that records nothing to refer to is left out with a warning", {
    d <- .ref_dir(list(name = "r", type = "image"))
    on.exit(unlink(d, recursive = TRUE))
    w <- tryCatch(.ref_read(d), warning = function(w) w)
    expect_match(conditionMessage(w), "records no file or Zarr store")
})

test_that("an image that was written is read back as it was", {
    skip_if_not_installed("SpatialExperiment")
    src <- tempfile("src")
    dir.create(src)
    on.exit(unlink(src, recursive = TRUE))
    png <- .ref_png(src, "pic.png")
    out <- tempfile("raster")
    on.exit(unlink(out, recursive = TRUE), add = TRUE)
    meta <- .writeRasterRef(SpatialExperiment::SpatialImage(png), out, "pic", type = "image")
    expect_identical(meta$file_path, "pic.png")
    expect_s4_class(.readParquetRasterRef(out, list(name = "pic", path = "pic")),
                    "StoredSpatialImage")
})
