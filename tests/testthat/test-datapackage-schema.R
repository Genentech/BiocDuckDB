# Conformance: datapackage.json emitted by writeParquet() must validate against
# the bundled BiocDuckDB Frictionless profile (inst/schema/biocduckdb-profile.json),
# which extends the unmodified Frictionless Data Package v2.0 base spec. AJV
# resolves the relative $ref to the sibling datapackage.json offline.
# Run: library(BiocDuckDB); library(testthat); source("setup.R"); source("test-datapackage-schema.R")

library(SingleCellExperiment)
library(MultiAssayExperiment)

.profileValidator <- function() {
    skip_if_not_installed("jsonvalidate")
    profile <- system.file("schema", "biocduckdb-profile.json", package = "BiocDuckDB")
    if (!nzchar(profile) || !file.exists(profile)) {
        skip("bundled schema profile not found (package not installed with inst/schema)")
    }
    jsonvalidate::json_schema$new(profile, engine = "ajv")
}

.validateDataPackage <- function(validator, dir) {
    dp <- file.path(dir, "datapackage.json")
    expect_true(file.exists(dp))
    json <- paste(readLines(dp, warn = FALSE), collapse = "\n")
    validator$validate(json)
}

test_that("SummarizedExperiment datapackage.json conforms to the profile", {
    validator <- .profileValidator()

    set.seed(200)
    ngenes <- 40L
    ncells <- 20L
    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    se <- SummarizedExperiment(
        assays = list(counts = counts),
        rowData = DataFrame(gene_type = sample(c("protein_coding", "lncRNA"),
                                               ngenes, replace = TRUE)),
        colData = DataFrame(batch = sample(c("A", "B"), ncells, replace = TRUE))
    )

    tmpdir <- tempfile()
    writeParquet(se, tmpdir)
    expect_true(.validateDataPackage(validator, tmpdir))
    unlink(tmpdir, recursive = TRUE)
})

test_that("SingleCellExperiment with embeddings conforms (fixed-length array field)", {
    validator <- .profileValidator()

    set.seed(201)
    ngenes <- 40L
    ncells <- 20L
    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    sce <- SingleCellExperiment(assays = list(counts = counts))
    reducedDim(sce, "PCA") <- matrix(rnorm(ncells * 5L), nrow = ncells, ncol = 5L)
    reducedDim(sce, "UMAP") <- matrix(rnorm(ncells * 2L), nrow = ncells, ncol = 2L)

    tmpdir <- tempfile()
    writeParquet(sce, tmpdir)

    # The embedding tables carry array-typed fields with equal min/max length;
    # this exercises the only field-level extension (arrayItem) under the profile.
    expect_true(.validateDataPackage(validator, tmpdir))
    unlink(tmpdir, recursive = TRUE)
})

test_that("reducedDim embedding + colPairs graph declare their dimension foreign keys (#104)", {
    # The datapackage must losslessly serialize the object model's relational
    # structure: a reducedDim embedding is an OUTRIGGER off the sample dimension,
    # and a colPairs neighbor graph is a role-playing self-reference (from/to both
    # into the sample dimension). Both must declare foreign keys, like the assay.
    set.seed(204)
    ngenes <- 12L
    ncells <- 8L
    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    sce <- SingleCellExperiment(assays = list(counts = counts))
    reducedDim(sce, "PCA") <- matrix(rnorm(ncells * 3L), nrow = ncells, ncol = 3L)
    colPair(sce, "knn") <- SelfHits(c(1L, 2L, 3L), c(2L, 3L, 1L), nnode = ncells)

    tmpdir <- tempfile()
    writeParquet(sce, tmpdir)
    dp <- jsonlite::fromJSON(file.path(tmpdir, "datapackage.json"),
                             simplifyVector = FALSE)
    by_layout <- function(lay) Filter(function(r) identical(r[["layout"]], lay),
                                      dp[["resources"]])

    emb <- by_layout("embedding_table")[[1L]]
    efks <- emb[["schema"]][["foreignKeys"]]
    expect_equal(length(efks), 1L)
    expect_identical(efks[[1L]][["fields"]], "__sample__")
    expect_identical(efks[[1L]][["reference"]][["resource"]], "samples")
    expect_identical(efks[[1L]][["reference"]][["fields"]], "__sample__")

    graph <- by_layout("graph_edges")[[1L]]
    gfks <- graph[["schema"]][["foreignKeys"]]
    expect_equal(length(gfks), 2L)
    endpoints <- vapply(gfks, `[[`, character(1L), "fields")
    expect_setequal(endpoints, c("from", "to"))
    for (fk in gfks) {
        expect_identical(fk[["reference"]][["resource"]], "samples")
        expect_identical(fk[["reference"]][["fields"]], "__sample__")
    }

    unlink(tmpdir, recursive = TRUE)
})

test_that("MultiAssayExperiment datapackage.json conforms to the profile", {
    validator <- .profileValidator()

    set.seed(202)
    ngenes <- 30L
    ncells <- 15L
    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))
    se <- SummarizedExperiment(assays = list(counts = counts))

    mae <- MultiAssayExperiment(experiments = ExperimentList(rna = se))

    tmpdir <- tempfile()
    writeParquet(mae, tmpdir)
    expect_true(.validateDataPackage(validator, tmpdir))
    unlink(tmpdir, recursive = TRUE)
})

test_that("MultiAssayExperiment sample_map declares the primary -> subjects foreign key (ADR-053)", {
    set.seed(203)
    ngenes <- 10L
    ncells <- 6L
    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))
    se <- SummarizedExperiment(assays = list(counts = counts))
    mae <- MultiAssayExperiment(experiments = ExperimentList(rna = se))

    tmpdir <- tempfile()
    writeParquet(mae, tmpdir)
    dp <- jsonlite::fromJSON(file.path(tmpdir, "datapackage.json"),
                             simplifyVector = FALSE)
    get_res <- function(nm) Find(function(r) identical(r[["name"]], nm),
                                 dp[["resources"]])
    sm <- get_res("sample_map")
    subj <- get_res("subjects")
    expect_false(is.null(sm))
    expect_false(is.null(subj))

    fks <- sm[["schema"]][["foreignKeys"]]
    expect_equal(length(fks), 1L)
    expect_identical(fks[[1L]][["fields"]], "primary")
    expect_identical(fks[[1L]][["reference"]][["resource"]], "subjects")
    # the FK targets whatever key column 'subjects' actually emitted
    expect_identical(fks[[1L]][["reference"]][["fields"]],
                     subj[["schema"]][["primaryKey"]])

    unlink(tmpdir, recursive = TRUE)
})

test_that("MASE conforms spatialMap via an spatial_element_registry + monomorphic bridge (ADR-067)", {
    skip_if_not_installed("MultiAssaySpatialExperiment")
    validator <- .profileValidator()
    suppressPackageStartupMessages(library(MultiAssaySpatialExperiment))

    mat <- matrix(rpois(20, 5), 5, 4,
                  dimnames = list(paste0("G", 1:5), paste0("obs", 1:4)))
    pts <- S4Vectors::DataFrame(x = 1:4, y = 1:4, instance_id = paste0("obs", 1:4))
    mase <- MultiAssaySpatialExperiment(
        experiments = ExperimentList(rna = mat),
        colData = S4Vectors::DataFrame(tissue = c("core", "margin"),
                                       row.names = c("specimen_A", "specimen_B")),
        sampleMap = S4Vectors::DataFrame(
            assay = factor(rep("rna", 4), "rna"),
            primary = rep(c("specimen_A", "specimen_B"), each = 2),
            colname = paste0("obs", 1:4)),
        points = PointsLayerList(coords = pts),
        spatialMap = S4Vectors::DataFrame(
            assay = factor(rep("rna", 4), "rna"),
            colname = paste0("obs", 1:4), element_type = "points",
            region = "coords", instance_id = paste0("obs", 1:4)))

    tmpdir <- tempfile()
    writeParquet(mase, tmpdir)

    # Conforms to the profile (new spatial_element_registry layout + composite FK).
    expect_true(.validateDataPackage(validator, tmpdir))

    dp <- jsonlite::fromJSON(file.path(tmpdir, "datapackage.json"),
                             simplifyVector = FALSE)
    get_res <- function(nm) Find(function(r) identical(r[["name"]], nm),
                                 dp[["resources"]])
    fk_map <- function(res) {
        fks <- res[["schema"]][["foreignKeys"]]
        stats::setNames(lapply(fks, function(k)
            c(resource = k[["reference"]][["resource"]],
              fields = paste(unlist(k[["reference"]][["fields"]]), collapse = "+"))),
            vapply(fks, function(k) paste(unlist(k[["fields"]]), collapse = "+"), ""))
    }

    # The conformed registry dimension.
    reg <- get_res("spatial_element_registry")
    expect_false(is.null(reg))
    expect_identical(reg[["layout"]], "spatial_element_registry")
    expect_true(all(c("__element__", "element_type", "region", "instance_id") %in%
                    vapply(reg[["schema"]][["fields"]], `[[`, "", "name")))

    # The typed layer foreign-keys the registry's integer spine.
    coords_fk <- fk_map(get_res("coords"))
    expect_identical(coords_fk[["__element__"]][["resource"]], "spatial_element_registry")

    # The bridge carries both single-target FKs.
    sm_fk <- fk_map(get_res("spatial_map"))
    expect_identical(sm_fk[["__element__"]][["resource"]], "spatial_element_registry")
    expect_identical(sm_fk[["assay+colname"]][["resource"]], "sample_map")
    expect_identical(sm_fk[["assay+colname"]][["fields"]], "assay+colname")

    # Round-trip: the internal spine does not leak back into the object model.
    m2 <- readParquet(tmpdir)
    expect_true(validObject(m2))
    sm2 <- MultiAssaySpatialExperiment::spatialMap(m2)
    expect_false(any(c("__element__", "__index__") %in% colnames(sm2)))
    expect_true(all(c("assay", "colname", "element_type", "region",
                      "instance_id") %in% colnames(sm2)))
    layer2 <- as.data.frame(
        MultiAssaySpatialExperiment::spatialPoints(m2)[["coords"]])
    expect_false("__element__" %in% colnames(layer2))

    unlink(tmpdir, recursive = TRUE)
})

test_that("the profile checks the metadata stubs", {
    validator <- .profileValidator()
    pkg <- function(annotations) {
        jsonlite::toJSON(list(
            resources = list(list(name = "r", path = "r.parquet")),
            annotations = annotations), auto_unbox = TRUE)
    }
    ok <- list(g = list(`__type__` = "nested_mapping", children = list(
        t = list(`__type__` = "parquet_ref", resource = "r"),
        `__type__` = "free text")))
    expect_true(validator$validate(pkg(ok)))
    expect_false(validator$validate(pkg(
        list(g = list(`__type__` = "parquet_ref")))))
    expect_false(validator$validate(pkg(
        list(g = list(`__type__` = "nested_mapping", a = 1)))))
})

test_that("the profile accepts the arrowType values that writers record, and refuses others", {
    validator <- .profileValidator()
    manifest <- function(arrow) {
        sprintf(paste0('{"resources": [{"name": "t", "path": "t", "schema": {"fields": ',
                       '[{"name": "a", "type": "number", "arrowType": "%s"}]}}]}'), arrow)
    }
    ok <- c("int8", "uint64", "halffloat", "float", "double", "date32[day]", "date64[ms]",
            "time32[s]", "time64[us]", "timestamp[ns]", "timestamp[us,UTC]", "duration[ms]")
    for (x in ok)
        expect_true(validator$validate(manifest(x)), info = x)
    for (x in c("int128", "float32", "Double", "timestamp[]", "timestamp[ns", "time32[us]", ""))
        expect_false(validator$validate(manifest(x)), info = x)
})

test_that("a ranges package with seqinfo conforms, and the profile checks the records", {
    validator <- .profileValidator()
    skip_if_not_installed("GenomicRanges")
    gr <- GenomicRanges::GRanges(
        c("chr2", "chr10", "chr1"), IRanges::IRanges(c(5, 10, 3), c(9, 14, 7)),
        seqinfo = Seqinfo::Seqinfo(c("chr2", "chr10", "chr1", "chrUnused"),
                                         seqlengths = c(1000, 2000, 3000, 50),
                                         isCircular = c(FALSE, FALSE, TRUE, FALSE),
                                         genome = "hg38"))
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(1:6, 3, 2, dimnames = list(NULL, c("a", "b")))), rowRanges = gr)
    tmpdir <- tempfile()
    on.exit(unlink(tmpdir, recursive = TRUE))
    writeParquet(se, tmpdir)
    expect_true(.validateDataPackage(validator, tmpdir))
    dp <- jsonlite::read_json(file.path(tmpdir, "datapackage.json"))
    ranges <- Filter(function(r) identical(r$layout, "genomic_ranges"), dp$resources)[[1L]]
    expect_length(ranges$schema$seqinfo, 4L)

    # a record needs its name, and the lengths are integers of no sign below 0
    broken <- function(FUN) {
        dp2 <- dp
        i <- which(vapply(dp2$resources, function(r) identical(r$layout, "genomic_ranges"), NA))
        dp2$resources[[i]]$schema$seqinfo <- FUN(dp2$resources[[i]]$schema$seqinfo)
        validator$validate(jsonlite::toJSON(dp2, auto_unbox = TRUE, null = "null", digits = NA))
    }
    expect_false(broken(function(s) { s[[1L]]$seqname <- NULL; s }))
    expect_false(broken(function(s) { s[[1L]]$seqlength <- -1L; s }))
    expect_false(broken(function(s) { s[[1L]]$isCircular <- "no"; s }))
})

test_that("the layout description lists what each layout is read as", {
    profile <- jsonlite::read_json(system.file("schema", "biocduckdb-profile.json", package = "BiocDuckDB"))
    layout <- profile[["$defs"]][["biocduckdb_resource"]][["properties"]][["layout"]]
    desc <- layout[["description"]]
    for (l in unlist(layout[["enum"]]))
        if (!l %in% c("transposed_data_frame", "spatial_element_registry"))
            expect_true(grepl(l, desc, fixed = TRUE), info = l)
    expect_false(grepl("storage patterns documentation", desc, fixed = TRUE))
})
