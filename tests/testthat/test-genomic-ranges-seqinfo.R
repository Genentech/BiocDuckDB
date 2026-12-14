# The sequence information of ranges (the levels in their order, with the length,
# the circularity and the genome of each) and their coordinates survive a write
# and a read. The order of the levels decides how ranges sort, so a change of it
# changes order().

.seqinfo5 <- function() {
    Seqinfo::Seqinfo(c("chr2", "chr10", "chr1", "chrM", "chrUnused"),
                     seqlengths = c(1000L, 2000L, 3000L, 16569L, 50L),
                     isCircular = c(FALSE, FALSE, FALSE, TRUE, FALSE), genome = "hg38")
}

.ranges4 <- function(seqinfo = .seqinfo5()) {
    GenomicRanges::GRanges(c("chr2", "chr10", "chr1", "chrM"),
                           IRanges::IRanges(c(5L, 10L, 3L, 1L), width = 5L), "*",
                           seqinfo = seqinfo)
}

.write_ranges <- function(gr) {
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(seq_along(gr), length(gr), 1L)), rowRanges = gr)
    path <- tempfile("ranges-")
    writeParquet(se, path)
    path
}

.ranges_schema <- function(path) {
    manifest <- jsonlite::read_json(file.path(path, "datapackage.json"))
    Filter(function(r) identical(r$layout, "genomic_ranges"), manifest$resources)[[1L]]$schema
}

test_that("ranges keep their levels, lengths, circularity and genome", {
    gr <- .ranges4()
    path <- .write_ranges(gr)
    on.exit(unlink(path, recursive = TRUE))
    got <- SummarizedExperiment::rowRanges(readParquet(path))
    expect_s4_class(got, "DuckDBGRanges")
    expect_identical(Seqinfo::seqlevels(got), Seqinfo::seqlevels(gr))
    expect_identical(unname(Seqinfo::seqlengths(got)), unname(Seqinfo::seqlengths(gr)))
    expect_identical(unname(Seqinfo::isCircular(got)), unname(Seqinfo::isCircular(gr)))
    expect_identical(unname(Seqinfo::genome(got)), unname(Seqinfo::genome(gr)))
    # the levels sort the ranges
    expect_identical(order(got), order(gr))
    expect_identical(order(got), 1:4)
})

test_that("a seqinfo that a reader would derive is not written, and one that it would not is", {
    inuse <- c("chr1", "chr10", "chr2")
    mk <- function(seqinfo, seqnames = inuse) {
        gr <- GenomicRanges::GRanges(seqnames, IRanges::IRanges(1:3, width = 5L), "*",
                                     seqinfo = seqinfo)
        .ranges_schema(.write_ranges(gr))
    }
    # the names that are in use, in sorted order, and nothing else is known
    expect_null(mk(Seqinfo::Seqinfo(inuse))[["seqinfo"]])
    # another order, a level that no range uses, a length: each is written
    expect_false(is.null(mk(Seqinfo::Seqinfo(c("chr2", "chr10", "chr1")))[["seqinfo"]]))
    expect_false(is.null(mk(Seqinfo::Seqinfo(c(inuse, "chrUnused")))[["seqinfo"]]))
    withlength <- mk(Seqinfo::Seqinfo(inuse, seqlengths = c(NA, 20L, NA)))[["seqinfo"]]
    expect_identical(vapply(withlength, function(r) r$seqname, ""), inuse)
    # what is not known is left out of a record, and read back as NA
    expect_identical(names(withlength[[1L]]), "seqname")
    expect_identical(withlength[[2L]]$seqlength, 20L)
})

test_that("the levels of a package without records are the categories of the names", {
    path <- .write_ranges(.ranges4())
    on.exit(unlink(path, recursive = TRUE))
    file <- file.path(path, "datapackage.json")
    manifest <- jsonlite::fromJSON(file, simplifyVector = FALSE)
    for (i in seq_along(manifest$resources)) {
        if (identical(manifest$resources[[i]]$layout, "genomic_ranges")) {
            manifest$resources[[i]]$schema$seqinfo <- NULL
        }
    }
    jsonlite::write_json(manifest, file, auto_unbox = TRUE, pretty = TRUE)
    got <- SummarizedExperiment::rowRanges(readParquet(path))
    expect_identical(Seqinfo::seqlevels(got), Seqinfo::seqlevels(.ranges4()))
    expect_true(all(is.na(Seqinfo::seqlengths(got))))
    expect_identical(order(got), 1:4)
})

test_that("a DuckDBGRanges is written with its sequence information", {
    si <- .seqinfo5()
    path <- tempfile(fileext = ".parquet")
    on.exit(unlink(path))
    arrow::write_parquet(data.frame(id = letters[1:4], seqnames = c("chr2", "chr10", "chr1", "chrM"),
                                    start = c(5L, 10L, 3L, 1L), end = c(9L, 14L, 7L, 5L),
                                    strand = "*"), path)
    dg <- DuckDBGRanges::DuckDBGRanges(path, seqnames = "seqnames", start = "start", end = "end",
                                       strand = "strand", keycol = "id", seqinfo = si)
    out <- tempfile("dg-")
    on.exit(unlink(out, recursive = TRUE), add = TRUE)
    resources <- writeParquet(dg, out)
    schema <- resources[[length(resources)]][["schema"]]
    got <- BiocDuckDB:::.schema_seqinfo(schema)
    expect_identical(Seqinfo::seqlevels(got), Seqinfo::seqlevels(si))
    expect_identical(unname(Seqinfo::seqlengths(got)), unname(Seqinfo::seqlengths(si)))
    expect_identical(unname(Seqinfo::isCircular(got)), unname(Seqinfo::isCircular(si)))
    expect_identical(unname(Seqinfo::genome(got)), unname(Seqinfo::genome(si)))
    # the levels that the data use, sorted, are not recorded
    dg2 <- DuckDBGRanges::DuckDBGRanges(path, seqnames = "seqnames", start = "start", end = "end",
                                        strand = "strand", keycol = "id")
    schema2 <- writeParquet(dg2, tempfile("dg2-"))
    expect_null(schema2[[length(schema2)]][["schema"]][["seqinfo"]])
})

test_that("a range of no width and a coordinate below 1 are written as they are", {
    gr <- GenomicRanges::GRanges(c("chr1", "chr1", "chr1"),
                                 IRanges::IRanges(c(1L, 5L, -3L), c(0L, 9L, 2L)), c("+", "*", "-"))
    path <- .write_ranges(gr)
    on.exit(unlink(path, recursive = TRUE))
    fields <- .ranges_schema(path)$fields
    for (f in fields) {
        if (f$name %in% c("start", "end")) {
            expect_null(f$constraints$minimum, info = f$name)
            expect_true(isTRUE(f$constraints$required), info = f$name)
        }
    }
    got <- as(SummarizedExperiment::rowRanges(readParquet(path)), "GRanges")
    expect_identical(GenomicRanges::start(got), GenomicRanges::start(gr))
    expect_identical(GenomicRanges::end(got), GenomicRanges::end(gr))
    expect_identical(GenomicRanges::width(got), c(0L, 5L, 6L))
    expect_true(checkParquet(path)$ok)
})

test_that("a package of ranges that scibis wrote is read with its sequence information", {
    # written by scibis 0.1.0: unsorted levels, a level no range uses, lengths, a
    # circular sequence, a genome and a range of no width (chrM, 1 to 0)
    path <- testthat::test_path("interop", "ranges")
    expect_true(checkParquet(path)$ok)
    got <- readParquet(path)[[1L]]
    expect_s4_class(got, "DuckDBGRanges")
    expect_identical(Seqinfo::seqlevels(got), c("chr2", "chr10", "chr1", "chrM", "chrUnused"))
    expect_identical(unname(Seqinfo::seqlengths(got)), c(1000L, 2000L, 3000L, 16569L, 50L))
    expect_identical(unname(Seqinfo::isCircular(got)), c(FALSE, FALSE, FALSE, TRUE, FALSE))
    expect_identical(unique(unname(Seqinfo::genome(got))), "hg38")
    gr <- as(got, "GRanges")
    expect_identical(GenomicRanges::start(gr), c(5L, 10L, 3L, 1L, 40L))
    expect_identical(GenomicRanges::end(gr), c(9L, 14L, 7L, 0L, 48L))
    expect_identical(GenomicRanges::width(gr), c(5L, 5L, 5L, 0L, 9L))
    expect_identical(S4Vectors::mcols(gr)[["score"]], c(1.5, 2.5, 3.5, 4.5, 5.5))
})
