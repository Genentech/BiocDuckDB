# Comprehensive tests for writeParquet/readParquet round-trip functionality
# library(BiocDuckDB); library(testthat); source("setup.R"); source("test-parquet-roundtrip.R")

library(SingleCellExperiment)
library(MultiAssayExperiment)

# ==============================================================================
# SummarizedExperiment Tests
# ==============================================================================

test_that("SummarizedExperiment basic round-trip works", {
    set.seed(100)
    ncells <- 50L
    ngenes <- 100L

    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    logcounts <- log1p(counts)

    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    se <- SummarizedExperiment(
        assays = list(counts = counts, logcounts = logcounts),
        rowData = DataFrame(
            gene_type = sample(c("protein_coding", "lncRNA"), ngenes, replace = TRUE),
            chromosome = sample(paste0("chr", 1:22), ngenes, replace = TRUE)
        ),
        colData = DataFrame(
            sample_id = paste0("S", 1:ncells),
            batch = sample(c("A", "B", "C"), ncells, replace = TRUE),
            n_genes = rpois(ncells, 500)
        ),
        metadata = list(
            version = "1.0",
            date = "2026-03-24",
            description = "Test dataset"
        )
    )

    # Round-trip
    tmpdir <- tempfile()
    writeParquet(se, tmpdir)
    se2 <- readParquet(tmpdir)

    # Check structure
    expect_s4_class(se2, "SummarizedExperiment")
    expect_identical(dim(se2), dim(se))
    expect_identical(assayNames(se2), assayNames(se))

    # Check assays (add names(dimnames) since DuckDBMatrix adds them)
    counts_expected <- assay(se, "counts")
    logcounts_expected <- assay(se, "logcounts")
    names(dimnames(counts_expected)) <- c("__feature__", "__sample__")
    names(dimnames(logcounts_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(assay(se2, "counts"), counts_expected)
    checkDuckDBMatrix(assay(se2, "logcounts"), logcounts_expected)

    # Check row/col data (convert expected to data.frame)
    checkDuckDBDataFrame(rowData(se2), as.data.frame(rowData(se)))
    checkDuckDBDataFrame(colData(se2), as.data.frame(colData(se)))

    # Check metadata
    expect_identical(metadata(se2), metadata(se))

    unlink(tmpdir, recursive = TRUE)
})

test_that("RangedSummarizedExperiment with GenomicRanges works", {
    set.seed(101)
    ncells <- 30L
    ngenes <- 50L

    counts <- matrix(rpois(ngenes * ncells, 10), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    gr <- GRanges(
        seqnames = sample(paste0("chr", 1:5), ngenes, replace = TRUE),
        ranges = IRanges(
            start = sample(1:1000000, ngenes),
            width = sample(1000:5000, ngenes)
        ),
        strand = sample(c("+", "-"), ngenes, replace = TRUE),
        gene_id = paste0("ENSG", sprintf("%011d", 1:ngenes)),
        gene_name = paste0("Gene", seq_len(ngenes))
    )
    names(gr) <- rownames(counts)

    rse <- SummarizedExperiment(
        assays = list(counts = counts),
        rowRanges = gr,
        colData = DataFrame(cell_type = sample(c("A", "B"), ncells, replace = TRUE))
    )

    # Round-trip
    tmpdir <- tempfile()
    writeParquet(rse, tmpdir)
    rse2 <- readParquet(tmpdir)

    # Check structure
    expect_s4_class(rse2, "RangedSummarizedExperiment")
    expect_identical(dim(rse2), dim(rse))

    # Check assays (add names(dimnames) since DuckDBMatrix adds them)
    counts_expected <- assay(rse, "counts")
    names(dimnames(counts_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(assay(rse2, "counts"), counts_expected)

    # Check rowRanges
    checkDuckDBGRanges(rowRanges(rse2), gr)

    # Check colData
    checkDuckDBDataFrame(colData(rse2), as.data.frame(colData(rse)))

    unlink(tmpdir, recursive = TRUE)
})

test_that("SingleCellExperiment with only rowData (no rowRanges) preserves rowData", {
    set.seed(102)
    ncells <- 20L
    ngenes <- 15L

    counts <- matrix(rpois(ngenes * ncells, 8), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    sce <- SingleCellExperiment(
        assays = list(counts = counts),
        rowData = DataFrame(
            ensemblID = paste0("ENSG", sprintf("%011d", seq_len(ngenes))),
            biotype = sample(c("protein_coding", "lncRNA"), ngenes, replace = TRUE)
        )
    )

    expect_true(is(sce, "RangedSummarizedExperiment"))
    expect_true(all(elementNROWS(rowRanges(sce)) == 0L))

    tmpdir <- tempfile()
    writeParquet(sce, tmpdir)

    # features must be data_frame, not genomic_ranges_list -- checked against
    # datapackage.json directly, not just the round-tripped object.
    pkg <- jsonlite::fromJSON(file.path(tmpdir, "datapackage.json"), simplifyVector = FALSE)
    features_resource <- Find(function(r) identical(r$name, "features"), pkg$resources)
    expect_identical(features_resource$layout, "data_frame")

    sce2 <- readParquet(tmpdir)
    expect_s4_class(sce2, "SingleCellExperiment")
    checkDuckDBDataFrame(rowData(sce2), as.data.frame(rowData(sce)))
    expect_identical(rownames(sce2), rownames(sce))

    unlink(tmpdir, recursive = TRUE)
})

# ==============================================================================
# SingleCellExperiment Tests
# ==============================================================================

test_that("SingleCellExperiment with reducedDims round-trip works", {
    set.seed(102)
    ncells <- 40L
    ngenes <- 80L

    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    pca_mat <- matrix(rnorm(ncells * 10), ncol = 10)
    rownames(pca_mat) <- colnames(counts)

    umap_mat <- matrix(rnorm(ncells * 2), ncol = 2)
    rownames(umap_mat) <- colnames(counts)

    sce <- SingleCellExperiment(
        assays = list(counts = counts),
        colData = DataFrame(cluster = sample(1:3, ncells, replace = TRUE)),
        reducedDims = list(PCA = pca_mat, UMAP = umap_mat)
    )

    # Round-trip
    tmpdir <- tempfile()
    writeParquet(sce, tmpdir)
    sce2 <- readParquet(tmpdir)

    # Check structure
    expect_s4_class(sce2, "SingleCellExperiment")
    expect_identical(dim(sce2), dim(sce))

    # Check assays (add names(dimnames) since DuckDBMatrix adds them)
    counts_expected <- assay(sce, "counts")
    names(dimnames(counts_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(assay(sce2, "counts"), counts_expected)

    # Check colData
    checkDuckDBDataFrame(colData(sce2), as.data.frame(colData(sce)))

    # Check reducedDims
    expect_identical(reducedDimNames(sce2), c("PCA", "UMAP"))
    checkDuckDBEmbeddings(reducedDim(sce2, "PCA"), pca_mat)
    checkDuckDBEmbeddings(reducedDim(sce2, "UMAP"), umap_mat)

    unlink(tmpdir, recursive = TRUE)
})

test_that("SingleCellExperiment with altExps (nested_experiment) works", {
    set.seed(103)
    ncells <- 30L
    ngenes_rna <- 50L
    ngenes_adt <- 20L

    # Main experiment (RNA)
    counts_rna <- matrix(rpois(ngenes_rna * ncells, 5), nrow = ngenes_rna, ncol = ncells)
    rownames(counts_rna) <- paste0("Gene", seq_len(ngenes_rna))
    colnames(counts_rna) <- paste0("Cell", seq_len(ncells))

    # ADT experiment
    counts_adt <- matrix(rpois(ngenes_adt * ncells, 100), nrow = ngenes_adt, ncol = ncells)
    rownames(counts_adt) <- paste0("Protein", seq_len(ngenes_adt))
    colnames(counts_adt) <- paste0("Cell", seq_len(ncells))

    adt_sce <- SingleCellExperiment(
        assays = list(counts = counts_adt),
        rowData = DataFrame(protein_id = paste0("P", 1:ngenes_adt))
    )

    sce <- SingleCellExperiment(
        assays = list(counts = counts_rna),
        colData = DataFrame(cell_type = sample(c("A", "B"), ncells, replace = TRUE)),
        altExps = list(ADT = adt_sce)
    )

    # Round-trip
    tmpdir <- tempfile()
    writeParquet(sce, tmpdir)
    sce2 <- readParquet(tmpdir)

    # Check structure
    expect_s4_class(sce2, "SingleCellExperiment")
    expect_identical(dim(sce2), dim(sce))

    # Check main assays (add names(dimnames) since DuckDBMatrix adds them)
    counts_rna_expected <- assay(sce, "counts")
    names(dimnames(counts_rna_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(assay(sce2, "counts"), counts_rna_expected)

    # Check colData
    checkDuckDBDataFrame(colData(sce2), as.data.frame(colData(sce)))

    # Check altExps
    expect_identical(altExpNames(sce2), "ADT")
    adt2 <- altExp(sce2, "ADT")
    expect_s4_class(adt2, "SingleCellExperiment")
    counts_adt_expected <- assay(altExp(sce, "ADT"), "counts")
    names(dimnames(counts_adt_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(assay(adt2, "counts"), counts_adt_expected)
    checkDuckDBDataFrame(rowData(adt2), as.data.frame(rowData(adt_sce)))

    unlink(tmpdir, recursive = TRUE)
})

test_that("SingleCellExperiment with colTables works", {
    set.seed(104)
    ncells <- 25L
    ngenes <- 40L

    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    sce <- SingleCellExperiment(
        assays = list(counts = counts),
        colData = DataFrame(sample_id = paste0("S", 1:ncells))
    )

    # Add nested sample table with rownames
    disease_df <- DataFrame(
        disease_id = paste0("MONDO:", sample(100000:999999, ncells, replace = TRUE)),
        disease_label = paste0("Disease_", 1:ncells)
    )
    rownames(disease_df) <- colnames(counts)
    colTable(sce, "diseases") <- disease_df

    # Round-trip
    tmpdir <- tempfile()
    writeParquet(sce, tmpdir)
    sce2 <- readParquet(tmpdir)

    # Check structure
    expect_s4_class(sce2, "SingleCellExperiment")
    expect_identical(dim(sce2), dim(sce))

    # Check assays (add names(dimnames) since DuckDBMatrix adds them)
    counts_expected <- assay(sce, "counts")
    names(dimnames(counts_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(assay(sce2, "counts"), counts_expected)

    # Check colData
    checkDuckDBDataFrame(colData(sce2), as.data.frame(colData(sce)))

    # Check colTables
    expect_identical(colTableNames(sce2), "diseases")
    checkDuckDBDataFrame(colTable(sce2, "diseases"), as.data.frame(disease_df))

    unlink(tmpdir, recursive = TRUE)
})

test_that("SingleCellExperiment with colPairs (graph_edges) works", {
    set.seed(105)
    ncells <- 20L
    ngenes <- 30L

    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    sce <- SingleCellExperiment(
        assays = list(counts = counts),
        colData = DataFrame(cluster = sample(1:3, ncells, replace = TRUE))
    )

    # Add KNN graph
    knn_edges <- sample(1:ncells, ncells * 3, replace = TRUE)
    knn_hits <- SelfHits(
        from = rep(1:ncells, each = 3),
        to = knn_edges,
        nnode = ncells
    )
    colPair(sce, "knn") <- knn_hits

    # Round-trip
    tmpdir <- tempfile()
    writeParquet(sce, tmpdir)
    sce2 <- readParquet(tmpdir)

    # Check structure
    expect_s4_class(sce2, "SingleCellExperiment")
    expect_identical(dim(sce2), dim(sce))

    # Check assays (add names(dimnames) since DuckDBMatrix adds them)
    counts_expected <- assay(sce, "counts")
    names(dimnames(counts_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(assay(sce2, "counts"), counts_expected)

    # Check colData
    checkDuckDBDataFrame(colData(sce2), as.data.frame(colData(sce)))

    # Check colPairs
    expect_identical(names(colPairs(sce2)), "knn")
    checkDuckDBSelfHits(colPair(sce2, "knn"), colPair(sce, "knn"))

    # The graph must reconstruct with a row_number key
    expect_true(DuckDBDataFrame::has_row_number(colPair(sce2, "knn")))

    unlink(tmpdir, recursive = TRUE)
})

test_that("weighted colPairs (graph_edges) round-trip their weight mcol", {
    set.seed(106)
    ncells <- 15L
    ngenes <- 10L

    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    sce <- SingleCellExperiment(assays = list(counts = counts))

    knn_hits <- SelfHits(
        from = rep(1:ncells, each = 3),
        to = sample(1:ncells, ncells * 3, replace = TRUE),
        nnode = ncells
    )
    mcols(knn_hits)$weight <- runif(length(knn_hits))
    colPair(sce, "knn") <- knn_hits

    tmpdir <- tempfile()
    writeParquet(sce, tmpdir)

    pkg <- jsonlite::fromJSON(file.path(tmpdir, "datapackage.json"), simplifyVector = FALSE)
    graph_resource <- Find(function(r) !is.null(r$schema$graphEdges), pkg$resources)
    expect_false(is.null(graph_resource))
    expect_identical(graph_resource$schema$graphEdges$weight, "weight")

    sce2 <- readParquet(tmpdir)
    roundtripped <- colPair(sce2, "knn")
    expect_true("weight" %in% colnames(mcols(roundtripped)))
    checkDuckDBSelfHits(roundtripped, colPair(sce, "knn"))

    unlink(tmpdir, recursive = TRUE)
})

test_that("a re-written DuckDBSelfHits (not just the original in-memory SelfHits) keeps its weight mcol", {
    set.seed(107)
    ncells <- 12L
    ngenes <- 8L

    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    sce <- SingleCellExperiment(assays = list(counts = counts))

    knn_hits <- SelfHits(
        from = rep(1:ncells, each = 3),
        to = sample(1:ncells, ncells * 3, replace = TRUE),
        nnode = ncells
    )
    mcols(knn_hits)$weight <- runif(length(knn_hits))
    colPair(sce, "knn") <- knn_hits

    tmpdir1 <- tempfile()
    writeParquet(sce, tmpdir1)
    sce2 <- readParquet(tmpdir1)

    graph_lazy <- colPair(sce2, "knn")
    expect_s4_class(graph_lazy, "DuckDBSelfHits")
    expect_true("weight" %in% colnames(mcols(graph_lazy)))

    tmpdir2 <- tempfile()
    writeParquet(sce2, tmpdir2)

    pkg2 <- jsonlite::fromJSON(file.path(tmpdir2, "datapackage.json"), simplifyVector = FALSE)
    graph_resource2 <- Find(function(r) !is.null(r$schema$graphEdges), pkg2$resources)
    expect_false(is.null(graph_resource2))
    expect_identical(graph_resource2$schema$graphEdges$weight, "weight")

    sce3 <- readParquet(tmpdir2)
    roundtripped2 <- colPair(sce3, "knn")
    expect_true("weight" %in% colnames(mcols(roundtripped2)))
    checkDuckDBSelfHits(roundtripped2, colPair(sce, "knn"))

    unlink(tmpdir1, recursive = TRUE)
    unlink(tmpdir2, recursive = TRUE)
})

# ==============================================================================
# MultiAssayExperiment Tests
# ==============================================================================

test_that("MultiAssayExperiment with nested experiments works", {
    set.seed(106)
    ncells <- 20L
    ngenes_rna <- 30L
    ngenes_protein <- 40L

    # Two separate experiments with proper structure
    counts_rna <- matrix(rpois(ngenes_rna * ncells, 5), nrow = ngenes_rna, ncol = ncells)
    rownames(counts_rna) <- paste0("Gene", seq_len(ngenes_rna))
    colnames(counts_rna) <- paste0("Cell", seq_len(ncells))

    counts_protein <- matrix(rpois(ngenes_protein * ncells, 5), nrow = ngenes_protein, ncol = ncells)
    rownames(counts_protein) <- paste0("Protein", seq_len(ngenes_protein))
    colnames(counts_protein) <- paste0("Cell", seq_len(ncells))

    sce1 <- SingleCellExperiment(assays = list(counts = counts_rna))
    sce2 <- SingleCellExperiment(assays = list(counts = counts_protein))

    # Create MAE with proper sample mapping
    mae <- MultiAssayExperiment(
        experiments = ExperimentList(RNA = sce1, Protein = sce2)
    )

    # Round-trip
    tmpdir <- tempfile()
    writeParquet(mae, tmpdir)
    mae2 <- readParquet(tmpdir)

    # Check structure
    expect_s4_class(mae2, "MultiAssayExperiment")
    expect_true(validObject(mae2))
    expect_identical(names(experiments(mae2)), c("RNA", "Protein"))
    expect_identical(length(experiments(mae2)), 2L)

    # Check each experiment
    expect_s4_class(mae2[["RNA"]], "SingleCellExperiment")
    expect_s4_class(mae2[["Protein"]], "SingleCellExperiment")

    # Check RNA experiment
    rna_expected <- assay(mae[["RNA"]], "counts")
    names(dimnames(rna_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(assay(mae2[["RNA"]], "counts"), rna_expected)

    # Check Protein experiment
    protein_expected <- assay(mae[["Protein"]], "counts")
    names(dimnames(protein_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(assay(mae2[["Protein"]], "counts"), protein_expected)

    unlink(tmpdir, recursive = TRUE)
})

test_that("readParquet tolerates a multi_assay_experiment with no sample_map resource", {
    exp1 <- SummarizedExperiment(assays = list(counts = matrix(1:6, nrow = 2, ncol = 3,
        dimnames = list(c("g1", "g2"), c("s1", "s2", "s3")))))
    mae <- MultiAssayExperiment(experiments = ExperimentList(exp1 = exp1),
                                colData = DataFrame(row.names = c("s1", "s2", "s3")))

    tmpdir <- tempfile()
    writeParquet(mae, tmpdir)
    on.exit(unlink(tmpdir, recursive = TRUE), add = TRUE)

    pkg <- jsonlite::read_json(file.path(tmpdir, "datapackage.json"))
    resnames <- vapply(pkg$resources, `[[`, character(1L), "name")
    pkg$resources <- pkg$resources[resnames != "sample_map"]
    jsonlite::write_json(pkg, file.path(tmpdir, "datapackage.json"), auto_unbox = TRUE)

    mae2 <- readParquet(tmpdir)
    expect_s4_class(mae2, "MultiAssayExperiment")
    expect_true(validObject(mae2))

    expected_map <- as.data.frame(sampleMap(mae2))
    expect_identical(colnames(expected_map), c("assay", "primary", "colname"))
    expect_identical(as.character(expected_map$assay), rep("exp1", 3L))
    expect_setequal(expected_map$primary, c("s1", "s2", "s3"))
    expect_identical(expected_map$primary, expected_map$colname)
})

test_that("readParquet gives a clear error for a multi_assay_experiment with no subjects resource", {
    exp1 <- SummarizedExperiment(assays = list(counts = matrix(1:6, nrow = 2, ncol = 3,
        dimnames = list(c("g1", "g2"), c("s1", "s2", "s3")))))
    mae <- MultiAssayExperiment(experiments = ExperimentList(exp1 = exp1),
                                colData = DataFrame(row.names = c("s1", "s2", "s3")))

    tmpdir <- tempfile()
    writeParquet(mae, tmpdir)
    on.exit(unlink(tmpdir, recursive = TRUE), add = TRUE)

    pkg <- jsonlite::read_json(file.path(tmpdir, "datapackage.json"))
    resnames <- vapply(pkg$resources, `[[`, character(1L), "name")
    pkg$resources <- pkg$resources[resnames != "subjects"]
    jsonlite::write_json(pkg, file.path(tmpdir, "datapackage.json"), auto_unbox = TRUE)

    expect_error(readParquet(tmpdir), "needs a resource named 'subjects'")
})

test_that("MultiAssayExperiment with flat array-like objects works", {
    set.seed(107)

    # Array-like objects (not SE)
    mat1 <- matrix(rnorm(50 * 20), nrow = 50, ncol = 20)
    mat2 <- matrix(rpois(60 * 20, 10), nrow = 60, ncol = 20)

    rownames(mat1) <- paste0("Feature1_", 1:50)
    rownames(mat2) <- paste0("Feature2_", 1:60)
    colnames(mat1) <- colnames(mat2) <- paste0("Sample", 1:20)

    mae <- MultiAssayExperiment(
        experiments = ExperimentList(Dataset1 = mat1, Dataset2 = mat2)
    )

    # Round-trip
    tmpdir <- tempfile()
    writeParquet(mae, tmpdir)
    mae2 <- readParquet(tmpdir)

    # Check structure
    expect_s4_class(mae2, "MultiAssayExperiment")
    expect_true(validObject(mae2))
    expect_identical(names(experiments(mae2)), c("Dataset1", "Dataset2"))
    expect_identical(length(experiments(mae2)), 2L)

    # Array-like objects come back as DuckDBMatrix
    expect_s4_class(mae2[["Dataset1"]], "DuckDBMatrix")
    expect_s4_class(mae2[["Dataset2"]], "DuckDBMatrix")

    # Check matrices with proper dimnames names
    mat1_expected <- mat1
    names(dimnames(mat1_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(mae2[["Dataset1"]], mat1_expected)

    mat2_expected <- mat2
    names(dimnames(mat2_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(mae2[["Dataset2"]], mat2_expected)

    unlink(tmpdir, recursive = TRUE)
})

# ==============================================================================
# Unbound Metadata Tests
# ==============================================================================

test_that("Unbound metadata with serializable S4 objects works", {
    set.seed(108)
    ncells <- 20L
    ngenes <- 30L

    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    qc_df <- DataFrame(
        metric = c("n_genes", "n_counts"),
        threshold = c(200, 1000)
    )

    # Create SE with complex metadata
    se <- SummarizedExperiment(
        assays = list(counts = counts),
        colData = DataFrame(cluster = sample(1:2, ncells, replace = TRUE)),
        metadata = list(
            version = "1.0",
            qc_stats = qc_df
        )
    )

    # Round-trip
    tmpdir <- tempfile()
    writeParquet(se, tmpdir)
    se2 <- readParquet(tmpdir)

    # Check structure
    expect_identical(dim(se2), dim(se))
    counts_expected <- assay(se, "counts")
    names(dimnames(counts_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(assay(se2, "counts"), counts_expected)
    checkDuckDBDataFrame(colData(se2), as.data.frame(colData(se)))

    # Check metadata
    expect_identical(metadata(se2)$version, "1.0")
    expect_s4_class(metadata(se2)$qc_stats, "DuckDBDataFrame")
    checkDuckDBDataFrame(metadata(se2)$qc_stats, as.data.frame(qc_df))

    unlink(tmpdir, recursive = TRUE)
})

test_that("Nested metadata serializes JSON leaves and tabular sidecars", {
    set.seed(110)
    ncells <- 20L
    ngenes <- 30L

    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    se <- SummarizedExperiment(
        assays = list(counts = counts),
        colData = DataFrame(cluster = sample(1:2, ncells, replace = TRUE)),
        metadata = list(
            bulk_labels_colors = array(rep("#FF0000", 10L)),
            louvain = list(params = list(resolution = 1.0)),
            pca = list(variance = rnorm(50L), variance_ratio = rnorm(50L)),
            rank_genes_groups = list(
                names = matrix(letters[1:20], 10L, 2L),
                scores = matrix(rnorm(20L), 10L, 2L),
                params = list(groupby = "bulk_labels")
            ),
            qc_stats = DataFrame(metric = "n_genes", threshold = 200L)
        )
    )

    tmpdir <- tempfile()
    writeParquet(se, tmpdir)
    pkg <- jsonlite::fromJSON(file.path(tmpdir, "datapackage.json"),
                              simplifyVector = FALSE)

    expect_type(pkg$annotations$bulk_labels_colors, "list")
    expect_null(pkg$annotations$bulk_labels_colors$`__type__`)
    expect_equal(pkg$annotations$louvain$params$resolution, 1.0)
    expect_length(pkg$annotations$pca$variance, 50L)
    rgg <- pkg$annotations$rank_genes_groups
    expect_identical(rgg$`__type__`, "nested_mapping")
    expect_named(rgg, c("__type__", "children"))
    expect_identical(rgg$children$names$`__type__`, "parquet_ref")
    expect_identical(rgg$children$params$groupby,
                     "bulk_labels")
    expect_identical(pkg$annotations$qc_stats$`__type__`, "parquet_ref")

    unbound_names <- vapply(
        Filter(function(r) identical(r$dimension, "unbound"), pkg$resources),
        function(r) r$name,
        character(1L)
    )
    expect_true("rank_genes_groups__names" %in% unbound_names)
    expect_true("rank_genes_groups__scores" %in% unbound_names)
    expect_true("qc_stats" %in% unbound_names)
    expect_false("bulk_labels_colors" %in% unbound_names)
    expect_true(file.exists(file.path(tmpdir, "unbound_rank_genes_groups__names",
                                      "part-0.parquet")))

    se2 <- readParquet(tmpdir)
    expect_equal(metadata(se2)$bulk_labels_colors,
                 as.vector(metadata(se)$bulk_labels_colors))
    expect_equal(metadata(se2)$louvain, metadata(se)$louvain)
    expect_equal(as.numeric(metadata(se2)$pca$variance),
                 as.numeric(metadata(se)$pca$variance), tolerance = 1e-4)
    expect_identical(metadata(se2)$rank_genes_groups$params,
                     metadata(se)$rank_genes_groups$params)
    expect_s4_class(metadata(se2)$rank_genes_groups$names, "DuckDBDataFrame")
    checkDuckDBDataFrame(metadata(se2)$rank_genes_groups$names,
                         as.data.frame(metadata(se)$rank_genes_groups$names))
    checkDuckDBDataFrame(metadata(se2)$rank_genes_groups$scores,
                         as.data.frame(metadata(se)$rank_genes_groups$scores))
    expect_s4_class(metadata(se2)$qc_stats, "DuckDBDataFrame")
    checkDuckDBDataFrame(metadata(se2)$qc_stats,
                         as.data.frame(metadata(se)$qc_stats))

    unlink(tmpdir, recursive = TRUE)
})

test_that("Metadata with package_version and POSIXt serializes to JSON", {
    set.seed(111)
    se <- SummarizedExperiment(
        assays = list(counts = matrix(1:12, 3, 4)),
        metadata = list(
            package_version = packageVersion("BiocDuckDB"),
            creation_date = as.POSIXct("2026-01-01 12:00:00", tz = "UTC")
        )
    )
    tmpdir <- tempfile()
    expect_silent(writeParquet(se, tmpdir))
    pkg <- jsonlite::fromJSON(file.path(tmpdir, "datapackage.json"))
    expect_type(pkg$annotations$package_version, "character")
    expect_type(pkg$annotations$creation_date, "character")
    se2 <- readParquet(tmpdir)
    expect_equal(metadata(se2)$package_version, as.character(packageVersion("BiocDuckDB")))
    unlink(tmpdir, recursive = TRUE)
})

test_that("Unbound metadata with non-serializable objects is skipped with warning", {
    skip_if_not_installed("airway")

    # Load airway which has MIAME metadata
    data(airway, package = "airway")

    # Check that MIAME metadata exists
    expect_s4_class(metadata(airway)[[1]], "MIAME")

    # Round-trip should succeed (not error) but MIAME is skipped
    tmpdir <- tempfile()
    expect_warning(writeParquet(airway, tmpdir), "Skipping unsupported metadata")

    airway2 <- readParquet(tmpdir)

    # MIAME should not be in reconstructed object (silently dropped)
    expect_false("MIAME" %in% vapply(metadata(airway2), function(x) class(x)[1], character(1L)))

    # But the rest of the object should be intact
    expect_identical(dim(airway2), dim(airway))
    airway_counts_expected <- assay(airway, "counts")
    names(dimnames(airway_counts_expected)) <- c("__feature__", "__sample__")
    checkDuckDBMatrix(assay(airway2, "counts"), airway_counts_expected)

    # colData factors now round-trip, so compare factor-vs-factor
    coldata_expected <- as.data.frame(colData(airway), stringsAsFactors = FALSE)
    checkDuckDBDataFrame(colData(airway2), coldata_expected)

    # Check rowRanges (basic structure only - GRangesList metadata has known limitations)
    expect_s4_class(rowRanges(airway2), "DuckDBGRangesList")
    expect_identical(length(rowRanges(airway2)), length(rowRanges(airway)))
    expect_identical(names(rowRanges(airway2)), names(rowRanges(airway)))

    unlink(tmpdir, recursive = TRUE)
})

test_that("factor and ordered factor colData columns survive round-trip", {
    ncells <- 12L
    counts <- matrix(rpois(20L * ncells, 5), nrow = 20L)
    rownames(counts) <- paste0("Gene", seq_len(20L))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    se <- SummarizedExperiment(
        assays = list(counts = counts),
        colData = DataFrame(
            group = factor(rep(c("ctrl", "treat", "ctrl"), length.out = ncells),
                           levels = c("ctrl", "treat")),
            dose = factor(rep(c("low", "high", "mid"), length.out = ncells),
                          levels = c("low", "mid", "high"), ordered = TRUE),
            label = rep(c("x", "y"), length.out = ncells)  # plain character
        )
    )

    tmpdir <- tempfile()
    on.exit(unlink(tmpdir, recursive = TRUE), add = TRUE)
    writeParquet(se, tmpdir)
    se2 <- readParquet(tmpdir)

    cd <- as.data.frame(colData(se2))
    expect_true(is.factor(cd$group))
    expect_false(is.ordered(cd$group))
    expect_identical(levels(cd$group), c("ctrl", "treat"))

    expect_true(is.ordered(cd$dose))
    expect_identical(levels(cd$dose), c("low", "mid", "high"))

    expect_type(cd$label, "character")

    # single-column materialization path (as.vector,DuckDBColumn)
    expect_true(is.ordered(as.vector(colData(se2)[["dose"]])))
})

# ==============================================================================
# Model Dispatch Tests
# ==============================================================================

test_that("NULL model returns SimpleList", {
    set.seed(109)

    # Create a minimal datapackage.json with no model field
    tmpdir <- tempfile()
    dir.create(tmpdir)

    # Write a simple DataFrame resource
    df <- DataFrame(x = 1:10, y = letters[1:10])
    df_path <- file.path(tmpdir, "data")
    writeParquet(df, df_path, dimension = "unbound")

    # Manually create datapackage.json without model field
    pkg <- list(
        resources = list(
            list(
                name = "data",
                path = "data",
                dimension = "unbound",
                layout = "data_frame",
                format = "parquet",
                mediatype = "application/vnd.apache.parquet"
            )
        )
    )
    jsonlite::write_json(pkg, file.path(tmpdir, "datapackage.json"), 
                        auto_unbox = TRUE)

    # Read without model
    result <- readParquet(tmpdir)

    # Should return SimpleList
    expect_s4_class(result, "SimpleList")
    expect_identical(names(result), "data")
    expect_s4_class(result[[1]], "DuckDBDataFrame")

    unlink(tmpdir, recursive = TRUE)
})

test_that("Model dispatch routes to correct readers", {
    # SummarizedExperiment
    se <- SummarizedExperiment(assays = list(counts = matrix(1:12, 3, 4)))
    tmpdir1 <- tempfile()
    writeParquet(se, tmpdir1)
    pkg1 <- jsonlite::read_json(file.path(tmpdir1, "datapackage.json"))
    expect_identical(pkg1$model, "summarized_experiment")
    se2 <- readParquet(tmpdir1)
    expect_s4_class(se2, "SummarizedExperiment")
    unlink(tmpdir1, recursive = TRUE)

    # SingleCellExperiment
    sce <- SingleCellExperiment(assays = list(counts = matrix(1:12, 3, 4)))
    tmpdir2 <- tempfile()
    writeParquet(sce, tmpdir2)
    pkg2 <- jsonlite::read_json(file.path(tmpdir2, "datapackage.json"))
    expect_identical(pkg2$model, "single_cell_experiment")
    sce2 <- readParquet(tmpdir2)
    expect_s4_class(sce2, "SingleCellExperiment")
    unlink(tmpdir2, recursive = TRUE)

    # Note: ExperimentList tests skipped - List serialization needs explicit layout
})

# ==============================================================================
# Dimension and Layout Tests
# ==============================================================================

test_that("Dimension and layout fields are correctly written", {
    set.seed(110)
    ncells <- 15L
    ngenes <- 20L

    counts <- matrix(rpois(ngenes * ncells, 5), nrow = ngenes, ncol = ncells)
    rownames(counts) <- paste0("Gene", seq_len(ngenes))
    colnames(counts) <- paste0("Cell", seq_len(ncells))

    sce <- SingleCellExperiment(
        assays = list(counts = counts),
        rowData = DataFrame(gene_type = sample(c("A", "B"), ngenes, replace = TRUE)),
        colData = DataFrame(cluster = sample(1:2, ncells, replace = TRUE))
    )

    tmpdir <- tempfile()
    writeParquet(sce, tmpdir)

    # Read datapackage.json
    pkg <- jsonlite::read_json(file.path(tmpdir, "datapackage.json"),
                              simplifyVector = TRUE)

    # Check model
    expect_identical(pkg$model, "single_cell_experiment")

    # Check resource dimensions and layouts
    resources <- pkg$resources
    if (nrow(resources) > 0) {
        # resources is a data.frame when simplifyVector = TRUE
        rownames(resources) <- resources$name

        # Check that dimension and layout fields exist and are non-empty
        expect_true("features" %in% resources$name)
        expect_true(!is.na(resources["features", "dimension"]))
        expect_true(!is.na(resources["features", "layout"]))
        expect_identical(resources["features", "dimension"], "feature")

        expect_true("samples" %in% resources$name)
        expect_identical(resources["samples", "dimension"], "sample")
        expect_identical(resources["samples", "layout"], "data_frame")

        expect_true("counts" %in% resources$name)
        expect_identical(resources["counts", "dimension"], "crossed")
        expect_identical(resources["counts", "layout"], "coord_array")
    }

    unlink(tmpdir, recursive = TRUE)
})

test_that("readParquet reads a model='experiment_list' package", {
    # writeParquet,ExperimentList returns resources without writing a
    # manifest, so the envelope is assembled explicitly here. The reader
    # previously handed the whole manifest to .readParquetExps(), which
    # expects the resource list, so it iterated '$schema' and failed with
    # "subscript out of bounds": this model was unreadable.
    se1 <- SummarizedExperiment(
        assays = list(counts = matrix(1:6, 3, 2)),
        colData = DataFrame(s = c("x", "y")))
    se2 <- SummarizedExperiment(assays = list(counts = matrix(7:12, 3, 2)))
    el <- ExperimentList(list(a = se1, b = se2))

    tmpdir <- tempfile()
    on.exit(unlink(tmpdir, recursive = TRUE), add = TRUE)
    resources <- writeParquet(el, tmpdir)
    writeDatapackage(model = "experiment_list", resources = resources,
                     path = tmpdir)

    out <- readParquet(tmpdir)
    expect_s4_class(out, "ExperimentList")
    expect_identical(names(out), c("a", "b"))
    expect_identical(dim(out[["a"]]), c(3L, 2L))
    expect_identical(unname(as.matrix(assay(out[["a"]], "counts"))),
                     matrix(1:6, 3, 2))
    expect_identical(unname(as.matrix(assay(out[["b"]], "counts"))),
                     matrix(7:12, 3, 2))
})

cat("All readParquet/writeParquet tests defined.\n")


test_that("a nested metadata list keeps a member named __type__ or children", {
    se <- SummarizedExperiment(
        assays = list(counts = matrix(1:6, 3L, 2L,
                                      dimnames = list(letters[1:3], LETTERS[1:2]))),
        metadata = list(grp = list(
            tbl = DataFrame(a = 1:2),
            `__type__` = "user value",
            children = "also a member"))
    )
    tmpdir <- tempfile()
    writeParquet(se, tmpdir)
    back <- metadata(readParquet(tmpdir))$grp
    expect_identical(back[["__type__"]], "user value")
    expect_identical(back$children, "also a member")
    expect_equal(as.data.frame(back$tbl)$a, 1:2)
})

test_that("a package written with members beside __type__ still reads", {
    se <- SummarizedExperiment(
        assays = list(counts = matrix(1:6, 3L, 2L,
                                      dimnames = list(letters[1:3], LETTERS[1:2]))),
        metadata = list(grp = list(tbl = DataFrame(a = 1:2), note = "x"))
    )
    tmpdir <- tempfile()
    writeParquet(se, tmpdir)
    f <- file.path(tmpdir, "datapackage.json")
    pkg <- jsonlite::fromJSON(f, simplifyVector = FALSE)
    kids <- pkg$annotations$grp$children
    pkg$annotations$grp <- c(list(`__type__` = "nested_mapping"), kids)
    writeLines(jsonlite::toJSON(pkg, auto_unbox = TRUE, null = "null"), f)
    back <- metadata(readParquet(tmpdir))$grp
    expect_identical(back$note, "x")
    expect_equal(as.data.frame(back$tbl)$a, 1:2)

    # an old-layout member that is itself called "children" is not unwrapped
    pkg$annotations$grp <- list(`__type__` = "nested_mapping",
                                children = "plain", tbl = kids$tbl)
    writeLines(jsonlite::toJSON(pkg, auto_unbox = TRUE, null = "null"), f)
    back <- metadata(readParquet(tmpdir))$grp
    expect_identical(back$children, "plain")
    expect_equal(as.data.frame(back$tbl)$a, 1:2)
})

test_that("an experiment that is read lazily and written again keeps its sample order and names", {
    # The second write goes through the lazy path. The sample names are the names
    # of an aliased key there, and they used to be lost (the samples came back
    # numbered 1, 2, 3, ...); the index was also numbered in the order of the file.
    cells <- c("cell_c", "cell_a", "cell_d", "cell_b")
    counts <- matrix(c(5L, 1L, 7L, 2L, 9L, 3L, 4L, 8L, 6L, 0L, 2L, 5L, 1L, 3L, 7L, 4L, 6L, 9L, 8L, 2L),
                     nrow = 5L, dimnames = list(paste0("g", 1:5), cells))
    se <- SummarizedExperiment(list(counts = counts),
                               colData = DataFrame(n = c(30, 10, 40, 20), row.names = cells))

    d1 <- tempfile()
    d2 <- tempfile()
    on.exit(unlink(c(d1, d2), recursive = TRUE), add = TRUE)
    writeParquet(se, d1)
    r1 <- readParquet(d1)
    writeParquet(r1, d2)
    r2 <- readParquet(d2)

    expect_identical(colnames(r1), cells)
    expect_identical(colnames(r2), cells)
    expect_identical(as.vector(colData(r2)$n), as.vector(colData(r1)$n))
    m1 <- as.matrix(assay(r1, "counts"))
    m2 <- as.matrix(assay(r2, "counts"))
    expect_equal(unname(m2), unname(m1))
    expect_equal(m2[, cells], counts[, cells], check.attributes = FALSE)
})

# ==============================================================================
# Rewriting a lazy package
# ==============================================================================

test_that("an assay of a rewritten lazy package states no labels, and a standalone matrix keeps them", {
    set.seed(11)
    counts <- matrix(rpois(30, 3), 5, 6, dimnames = list(paste0("g", 1:5), paste0("c", 1:6)))
    sce <- SingleCellExperiment(assays = list(counts = counts))
    src <- tempfile(); out <- tempfile()
    on.exit(unlink(c(src, out), recursive = TRUE))
    writeParquet(sce, src)
    lz <- readParquet(src)
    writeParquet(lz, out)
    fields <- function(dir) {
        dp <- jsonlite::read_json(file.path(dir, "datapackage.json"))
        r <- dp$resources[[which(vapply(dp$resources, `[[`, "", "layout") == "coord_array")]]
        r$schema$fields
    }
    # the in-memory writer and the lazy writer give the same descriptor of the assay
    expect_identical(fields(out), fields(src))
    expect_null(fields(out)[[1L]]$categories)
    again <- readParquet(out)
    expect_identical(dimnames(again), dimnames(sce))
    expect_equal(unname(as.matrix(counts(again))), unname(counts))

    # labels on a standalone matrix are still part of the descriptor
    res <- writeParquet(counts, tempfile(), indexcols = c("i", "j"))
    expect_identical(vapply(res[[1L]]$schema$fields[[1L]]$categories, `[[`, "", "label"), rownames(counts))
    # and a failed rewrite leaves the switch off
    expect_true(isTRUE(BiocDuckDB:::.assayWriteState$labels))
})

test_that("embeddings are written in row groups of 65,536 rows, other tables in larger ones", {
    n <- 70000L
    m <- Matrix::sparseMatrix(i = c(1L, 2L), j = c(1L, n), x = c(1, 2), dims = c(2L, n),
                      dimnames = list(c("a", "b"), sprintf("c%05d", seq_len(n))))
    sce <- SingleCellExperiment(assays = list(counts = m))
    reducedDim(sce, "PCA") <- matrix(seq_len(n * 2L) / 7, n, 2L)
    out <- tempfile()
    on.exit(unlink(out, recursive = TRUE))
    writeParquet(sce, out)
    groups <- function(res) {
        f <- list.files(file.path(out, res), pattern = "[.]parquet$", full.names = TRUE)
        sum(vapply(f, function(x) arrow::ParquetFileReader$create(x)$num_row_groups, 1L))
    }
    expect_identical(groups("sample_embeddings"), 2L)
    expect_identical(groups("samples"), 1L)
    expect_equal(unname(as.matrix(reducedDim(readParquet(out), "PCA"))), unname(reducedDim(sce, "PCA")))
})
