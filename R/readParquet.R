#' Read Parquet Representation of a Bioconductor Object
#'
#' @description
#' Reads a parquet representation of various Bioconductor objects from disk
#' using the Frictionless Data Package metadata model, reconstructing them as
#' DuckDB-backed objects. This function is the counterpart to
#' \code{\link{writeParquet}} and supports reading \code{SummarizedExperiment},
#' \code{RangedSummarizedExperiment}, \code{SingleCellExperiment}, and
#' \code{MultiAssayExperiment} objects that have been written to parquet format
#' with comprehensive metadata.
#'
#' @param path A character string specifying the path to the directory
#' containing the parquet files. The directory must contain a
#' \code{datapackage.json} file written by \code{\link{writeParquet}}.
#' @param package A list containing the parsed \code{datapackage.json}
#' contents. Defaults to reading \code{file.path(path, "datapackage.json")}.
#' Contains the package-level \code{model} field and a \code{resources} list
#' describing each parquet dataset.
#' @param model A character string identifying the package schema — which
#' container class to reconstruct. Defaults to \code{package[["model"]]}.
#' Supported values: \code{"summarized_experiment"},
#' \code{"ranged_summarized_experiment"}, \code{"single_cell_experiment"},
#' \code{"experiment_list"}, \code{"multi_assay_experiment"},
#' \code{"multi_assay_spatial_experiment"}. When \code{NULL} (absent from the
#' package JSON), or a string that is not one of these, all resources are
#' returned as a \code{SimpleList} with no imposed schema. A \code{model} that
#' is not a string is an error.
#' @param ... Additional arguments passed to internal helper functions.
#'
#' @return
#' A Bioconductor object of the appropriate class, reconstructed using DuckDB
#' backend classes:
#' \itemize{
#'   \item \code{\link[DuckDBArray:DuckDBMatrix-class]{DuckDBMatrix}} objects for assay data
#'   \item \code{\link[DuckDBDataFrame:DuckDBDataFrame-class]{DuckDBDataFrame}} objects for row and column metadata
#'   \item \code{\link[DuckDBGRanges:DuckDBGRanges-class]{DuckDBGRanges}} objects for genomic ranges
#'   \item \code{\link[DuckDBGRanges:DuckDBGRangesList-class]{DuckDBGRangesList}} objects for grouped genomic ranges
#'   \item \code{\link[DuckDBDataFrame:DuckDBSelfHits-class]{DuckDBSelfHits}} objects for graph edge lists
#'   \item \code{\linkS4class{DuckDBDualSubset}} objects for pairwise graphs (wrapping \code{DuckDBSelfHits})
#' }
#'
#' @details
#' This function reads parquet files that were created by
#' \code{\link{writeParquet}} using the Frictionless Data Package metadata model
#' and reconstructs the original Bioconductor object structure. This function
#' supports different object types through a switch statement that routes to
#' appropriate helper functions:
#'
#' \strong{\code{SummarizedExperiment} objects:} Reads feature data, sample data,
#' and assay data from separate parquet files, reconstructing the object with
#' DuckDB-backed components. For ranged experiments, genomic coordinates are
#' reconstructed as \code{DuckDBGRanges} objects.
#'
#' \strong{\code{SingleCellExperiment} objects:} Extends \code{SummarizedExperiment}
#' functionality by also reading reduced dimensions, loadings, alternative
#' experiments, row / column tables, and row / column pairings from their
#' respective parquet files.
#'
#' \strong{\code{MultiAssayExperiment} objects:} Reads multiple experiments
#' along with sample data and sample mapping information, reconstructing the
#' multi-experiment structure.
#'
#' This function uses the Frictionless Data Package metadata to understand the
#' structure of the data, including resource schemas with field definitions,
#' primary keys, and semantic meanings (sequence_name, start, end, strand for
#' genomic data) encoded in the \code{datapackage.json} file.
#'
#' @section Quick start:
#' \preformatted{
#' x <- readParquet("path/to/package")
#' counts <- SummarizedExperiment::assay(x, "counts")  # a DuckDBMatrix, genes x cells
#' counts[1:5, 1:3]                                    # a DelayedMatrix, nothing read yet
#' as.matrix(counts[1:5, 1:3])                         # the values of the block
#' colSums(counts)                                     # computed in DuckDB
#' }
#' Nothing is read into memory until a value is asked for. A matrix of whole
#' numbers that was written as a double is a double here, and one written as an
#' integer is an integer, whatever width the file stores it in.
#'
#' @section Stamps:
#' A package that was written with revision 2 or later of the profile records,
#' for each Parquet resource, the number of Parquet files it had (\code{parts})
#' and the number of their rows (\code{rows}). \code{readParquet} compares the
#' number of files with the files that it finds, since a file that was deleted,
#' copied into the resource or added changes what every computation reads, with
#' nothing in the data to show it: a missing entry of a sparse assay is the same
#' as a zero. A difference is an error of class \code{biocduckdb_stamp_error},
#' which names the files that do not look like the parts of a write. Set
#' \code{options(BiocDuckDB.check_stamps = "warn")} to read the package with a
#' warning, or \code{"off"} to read it as it is. The default is \code{"error"}.
#' A package without stamps is read as before, and \code{\link{checkParquet}}
#' checks the rows as well and reports every problem of a package. Packages on a
#' remote path are not checked.
#'
#' @section What a package must hold:
#' The index columns of an assay are named by the \code{foreignKeys} of its
#' resource, and the column of its values is the one that is not an index, or
#' the one named \code{value}. The keys of the \code{features} and
#' \code{samples} tables are the integers 1 to n, each once, since the assay
#' finds the row of an entry by its key. A package that does not meet these is
#' refused with an error of class \code{biocduckdb_manifest_error} or
#' \code{biocduckdb_resource_error}, which names the resource.
#'
#' @section How the reader finds what it reads:
#' These rules are not written anywhere else, and a package that is written by
#' another tool needs them.
#' \itemize{
#'   \item The tables of the dimensions are the resources named
#'     \code{features} and \code{samples}: found by name, not by layout. Each
#'     needs a \code{sortOrder} whose first field is its key column, the
#'     integers 1 to n that the assays refer to. The \code{primaryKey} is the
#'     column of the names of its rows, and without one the rows have no names.
#'   \item The key column of any other resource is the first field of its
#'     \code{sortOrder}; without one, its \code{primaryKey}; without that, the
#'     fields of its \code{foreignKeys}. An \code{embedding_table} needs a
#'     \code{sortOrder} and a \code{primaryKey}, and an array (a
#'     \code{coord_array}) needs \code{foreignKeys} or a \code{sortOrder}.
#'   \item One embedding of each dimension is read: the first
#'     \code{embedding_table} of the samples is the \code{reducedDims} and the
#'     first of the features the \code{rowLoadings}. A resource that no step of
#'     reading a \code{summarized_experiment},
#'     \code{ranged_summarized_experiment} or \code{single_cell_experiment} uses
#'     (a second embedding, a table with no dimension that nothing refers to) is
#'     left out of the object, with a \code{biocduckdb_lossy_warning} that names
#'     it. Tables that \code{writeParquet()} wrote for the metadata are read.
#'   \item A column of a table that the manifest gives \code{categories}, and
#'     the type \code{string}, is a factor. The categories of a column of
#'     another type are the values that it may hold, and it is read as it is.
#'   \item The names of the columns that hold a partition are the writer's
#'     choice; the manifest lists them under \code{partitioning}.
#' }
#'
#' @section Conditions:
#' Every condition that BiocDuckDB signals on purpose has a specific class, then
#' one of two roots, so that one handler can catch them all
#' (\code{tryCatch(..., biocduckdb_error = ...)}).
#' \describe{
#'   \item{\code{biocduckdb_manifest_error}}{The \code{datapackage.json} is
#'     missing, is not JSON, is not the shape that the reader walks, or
#'     contradicts itself (a key names a field or a resource that is not there,
#'     a model that needs resources that are not there). \code{checkParquet}
#'     lists the same problems.}
#'   \item{\code{biocduckdb_resource_error}}{A resource is not in the package,
#'     cannot be read, or leads outside the package (a link). Names the
#'     resource.}
#'   \item{\code{biocduckdb_stamp_error}}{A resource has another number of
#'     Parquet files than it was written with. A resource error. As a warning,
#'     \code{biocduckdb_stamp_warning}, with \code{BiocDuckDB.check_stamps =
#'     "warn"}.}
#'   \item{\code{biocduckdb_overwrite_error}}{\code{writeParquet(overwrite =
#'     TRUE)} of an object that reads from the package it would replace.}
#'   \item{\code{biocduckdb_format_warning}}{The package follows a newer
#'     revision of the profile than this version knows, or names another version
#'     of the Data Package profile.}
#'   \item{\code{biocduckdb_lossy_warning}}{A write left something out: a
#'     metadata item, an image, rows that a stream did not deliver.}
#' }
#' The errors have the root \code{biocduckdb_error}, the warnings
#' \code{biocduckdb_warning}.
#'
#' @section Troubleshooting:
#' \describe{
#'   \item{"it has 3 Parquet files and was written with 1"}{Something was added to
#'     or removed from a resource after the package was written. Find the file
#'     that the message names. \code{checkParquet(path)} lists every difference.}
#'   \item{"is a link that leads outside the package"}{A resource is a symbolic
#'     link to a place that is not inside the package. Copy the data into the
#'     package. A link to another place inside the package is read.}
#'   \item{"is not replaced because the object being written reads from it"}{You
#'     are writing an object that was read from \code{path} over \code{path}.
#'     Write it to a new path and rename that.}
#'   \item{a count that is wrong, with no message}{An array that holds a coordinate
#'     twice counts it twice. \code{checkParquet(path, deep = TRUE)} looks for
#'     that, and for keys that are not the integers 1 to n.}
#'   \item{"names ... which is not in the fields"}{The manifest was edited, or
#'     written by another tool: a key names a field or resource that it does not
#'     have. Fix \code{datapackage.json}, or write the package again.}
#' }
#'
#' @section Things that can surprise:
#' \itemize{
#'   \item The names of the dimensions of an assay (\code{names(dimnames(x))})
#'     are the names of its index columns, \code{__feature__} and
#'     \code{__sample__}.
#'   \item The rows of a \code{SingleCellExperiment} that was read can be subset
#'     (\code{sce[1:5, ]}, in any order, by a logical or by names) with
#'     DuckDBDataFrame 1.0.7 or later, and the assays and the row data stay
#'     lazy. Before that it stopped with "'mcols(x)' cannot have row names": a
#'     \code{SingleCellExperiment} keeps its row data as the \code{mcols} of its
#'     \code{rowRanges}, and \code{GenomicRanges} does not allow \code{mcols}
#'     that have row names, which a table with keys always had. The way round it
#'     was to bring the row data into memory,
#'     \code{rowData(sce) <- as(rowData(sce), "DFrame")}, which is still
#'     allowed.
#'   \item \code{sum()}, \code{min()}, \code{max()} and \code{range()} of an
#'     assay need DuckDBArray 1.0.3 or later. Before that they returned the
#'     value for an empty array (a sum of 0, a maximum of \code{-Inf}) with no
#'     message, and \code{colSums()} and \code{rowSums()} were right.
#'   \item DuckDB keeps downloaded extensions and secrets in \code{~/.duckdb}
#'     and says so when it first starts. The notice is not shown, and the
#'     directory is not used, when \code{options(duckdb.home = <directory>)} or
#'     the environment variable \code{DUCKDB_R_HOME} is set.
#' }
#'
#' @section Supported Object Types:
#' \describe{
#'   \item{\code{GenomicRanges}}{
#'     Read with genomic coordinates (\code{seqnames}, \code{start},
#'     \code{end}, \code{strand}) and optional metadata columns.
#'   }
#'   \item{\code{GenomicRangesList}}{
#'     Read with genomic coordinates and metadata columns.
#'   }
#'   \item{\code{DuckDBSelfHits}}{
#'     Graph edge lists with \code{from}, \code{to} columns and optional
#'     metadata. Node count (\code{nnode}) is stored in the schema
#'     \code{graphEdges} property.
#'   }
#'   \item{\code{SummarizedExperiment}}{
#'     Feature metadata from \code{features/}, sample metadata from
#'     \code{samples/}, and assays from flat \code{assay_<name>/} directories.
#'     Any complex objects stored in \code{metadata()} are written to
#'     \code{unbound_<name>/} directories and restored on read. When the
#'     assay is hive-partitioned, \code{features/} and \code{samples/} each
#'     carry a matching \code{__feature__group__}/\code{__sample__group__}
#'     column (a \code{dimtbl}, from the same grid the assay is partitioned
#'     by) so a reader can prune the dimension tables in step with the fact
#'     table. The assay's own partition nesting is
#'     \code{__sample__group__=.../__feature__group__=...} (sample outer,
#'     feature inner) -- see \code{?writeParquet}'s \code{Assays} objects
#'     section for why.
#'   }
#'   \item{\code{RangedSummarizedExperiment}}{
#'     As \code{SummarizedExperiment}, with \code{rowRanges} reconstructed as a
#'     \code{DuckDBGRanges} from \code{features/}.
#'   }
#'   \item{\code{SingleCellExperiment}}{
#'     Extends \code{SummarizedExperiment} with: reduced dimensions from
#'     \code{sample_embeddings/}; row loadings from \code{feature_embeddings/};
#'     alternative experiments from \code{experiment_<name>/} directories;
#'     row/column tables from flat \code{feature_table_<name>/} and
#'     \code{sample_table_<name>/} directories; row/column pairwise graphs from
#'     flat \code{feature_graph_<name>/} and \code{sample_graph_<name>/}
#'     directories. Unlike \code{features/}/\code{samples/},
#'     \code{sample_embeddings/} and \code{feature_embeddings/} never carry a
#'     \code{__sample__group__}/\code{__feature__group__} \code{dimtbl}
#'     column -- that partitioning-alignment metadata lives on the dimension
#'     tables alone, not duplicated onto the embeddings.
#'   }
#'   \item{\code{MultiAssayExperiment}}{
#'     Experiments written directly to root as \code{experiment_<name>/}
#'     directories (flattened). Each \code{SummarizedExperiment} has its own
#'     \code{datapackage.json} (\code{layout = "nested_experiment"}).
#'     Also includes \code{subjects} (subject metadata) and \code{sample_map}
#'     (subject-to-sample mapping) as \code{unbound} resources.
#'   }
#'   \item{\code{MultiAssaySpatialExperiment}}{
#'     Extends \code{MultiAssayExperiment} with spatial points from flat
#'     \code{sample_points_<name>/} directories, shapes from flat
#'     \code{sample_shapes_<name>/} directories, image metadata from
#'     \code{img_data/}, and spatial mapping from \code{spatial_map/}.
#'     Requires the \code{MultiAssaySpatialExperiment} package.
#'   }
#' }
#'
#' @section Frictionless Data Package Metadata:
#' This function reads data packages that follow the Frictionless Data Package
#' specification (extended by the BiocDuckDB profile), parsing the
#' \code{datapackage.json} metadata file. Dispatch operates at two levels:
#'
#' \strong{Package level} (root \code{datapackage.json}):
#' \itemize{
#'   \item \code{model} — which container class to reconstruct; absent means
#'     \code{SimpleList} fallback.
#'   \item \code{annotations} — non-relational metadata from \code{metadata(x)}
#'     (scalars, vectors, 1-D arrays, JSON-safe nested lists). Tabular items
#'     are referenced via \code{parquet_ref} stubs pointing at \code{unbound}
#'     Parquet sidecars; mixed nested lists use a \code{nested_mapping} wrapper
#'     whose members sit under a \code{children} key.
#' }
#'
#' \strong{Resource level} (entries in \code{resources} array):
#' \itemize{
#'   \item \code{dimension} — biological axis (\code{"feature"},
#'     \code{"sample"}, \code{"crossed"}, \code{"unbound"}).
#'   \item \code{layout} — physical storage pattern (e.g.,
#'     \code{"data_frame"}, \code{"coord_array"}, \code{"graph_edges"},
#'     \code{"nested_experiment"}); routes each resource to the
#'     appropriate low-level reader via \code{.readParquetResource}.
#'   \item \code{schema} — field definitions, primary keys, and BiocDuckDB
#'     annotations (\code{genomicCoords}, \code{seqinfo}, \code{graphEdges},
#'     \code{arrayItem}). A resource of ranges is read with its \code{seqinfo}
#'     (the levels in order, with lengths, circularity and genome); a package
#'     that records none gives the levels of the sequence names, and a package
#'     that records neither gives the names that its data use, sorted.
#' }
#'
#' @author Patrick Aboyoun
#'
#' @seealso
#' \itemize{
#'   \item \code{\link{writeParquet}} for writing Bioconductor objects to parquet
#'   \item \code{\link[DuckDBArray:DuckDBMatrix-class]{DuckDBMatrix}} for matrix storage
#'   \item \code{\link[DuckDBDataFrame:DuckDBDataFrame-class]{DuckDBDataFrame}} for metadata storage
#'   \item \code{\link[DuckDBGRanges:DuckDBGRanges-class]{DuckDBGRanges}} for genomic ranges
#'   \item \code{\link[DuckDBGRanges:DuckDBGRangesList-class]{DuckDBGRangesList}} for grouped genomic ranges
#'   \item \code{\link[DuckDBDataFrame:DuckDBSelfHits-class]{DuckDBSelfHits}} for graph edge lists
#' }
#'
#' @examples
#' se <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(counts = matrix(rpois(500, 5), 25, 20)),
#'     colData = S4Vectors::DataFrame(sample = rep(c("A", "B"), each = 10)))
#' tmpdir <- tempfile()
#' writeParquet(se, tmpdir)
#' se2 <- readParquet(tmpdir)
#' class(se2)
#' dim(se2)
#' unlink(tmpdir, recursive = TRUE)
#'
#' @include fieldtypes.R
#'
#' @export
#' @rdname readParquet
readParquet <-
function(path,
         package = .readDatapackage(path),
         model = package[["model"]],
         ...)
{
    .validateDatapackage(package)
    .warnManifest(package)
    previous <- .readState[["writer"]]
    .readState[["writer"]] <- package[["writer"]]
    on.exit(.readState[["writer"]] <- previous, add = TRUE)
    if (!is.null(model) && (!is.character(model) || length(model) != 1L || is.na(model)))
        .manifestError("'model' must be a string")
    if (is.null(model) || !(model %in% .READABLE_MODELS))
        return(.readParquetSimpleList(path, package, ...))
    switch(model,
           "summarized_experiment"          =,
           "ranged_summarized_experiment"   =,
           "single_cell_experiment"         = .readParquetSE(path, package, ...),
           "experiment_list"                = .readParquetExps(path, package[["resources"]], ...),
           "multi_assay_experiment"         = .readParquetMAE(path, package, ...),
           "multi_assay_spatial_experiment" = .readParquetMASE(path, package, ...))
}

.READABLE_MODELS <- c("summarized_experiment", "ranged_summarized_experiment",
                      "single_cell_experiment", "experiment_list",
                      "multi_assay_experiment", "multi_assay_spatial_experiment")

.LAYOUTS <- c("coord_array", "data_frame", "transposed_data_frame", "embedding_table",
              "genomic_ranges", "genomic_ranges_list", "graph_edges", "spatial_points",
              "spatial_shapes", "spatial_raster_ref", "spatial_label_coord",
              "spatial_element_registry", "nested_data_frame", "nested_experiment")

.JSON_STUBS <- c("NA", "NaN", "Inf", "-Inf")

.simplifyParsed <- function(x, state) {
    if (!is.list(x) || !length(x))
        return(x)
    nms <- names(x)
    if (is.null(nms)) {
        if (any(vapply(x, is.null, NA))) {
            state$unsure <- TRUE
            return(x)
        }
        if (!any(vapply(x, is.list, NA))) {
            out <- unlist(x, recursive = FALSE, use.names = FALSE)
            if (is.character(out) && any(out %in% .JSON_STUBS))
                state$unsure <- TRUE
            return(out)
        }
        out <- lapply(x, .simplifyParsed, state = state)
        empty <- vapply(out, identical, NA, list())
        if (any(empty) && !all(empty))
            state$unsure <- TRUE
        out
    } else {
        if ("$date" %in% nms)
            state$unsure <- TRUE
        nested <- vapply(x, is.list, NA)
        if (any(nested))
            x[nested] <- lapply(x[nested], .simplifyParsed, state = state)
        x
    }
}

#' @importFrom jsonlite fromJSON parse_json
.fromManifestJSON <- function(text) {
    state <- new.env(parent = emptyenv())
    state$unsure <- FALSE
    out <- .simplifyParsed(parse_json(text), state)
    if (state$unsure)
        out <- fromJSON(text, simplifyVector = TRUE, simplifyDataFrame = FALSE,
                        simplifyMatrix = FALSE)
    out
}

.parseManifest <- function(text, where) {
    tryCatch(.fromManifestJSON(text),
             error = function(e)
                 .manifestError("'", where, "' is not valid JSON: ",
                                sub("\n.*$", "", conditionMessage(e))))
}

#' @importFrom DBI dbGetQuery
#' @importFrom DuckDBDataFrame acquireDuckDBConn configureCloud redactSecrets
.readDatapackage <- function(path) {
    dp <- file.path(path, "datapackage.json")
    remote <- is.character(path) && length(path) == 1L && !is.na(path) &&
        grepl("^(s3|gs|gcs|az|azure|abfss|r2|http|https)://", path)
    if (remote) {
        shown <- redactSecrets(dp)
        res <- tryCatch({
            conn <- acquireDuckDBConn()
            configureCloud(conn)
            dbGetQuery(conn, sprintf(
                "SELECT content FROM read_text('%s')", gsub("'", "''", dp)))
        }, error = function(e) {
            stop("could not read remote datapackage.json at '", shown, "': ",
                 sub("\n.*$", "", redactSecrets(conditionMessage(e))), call. = FALSE)
        })
        if (nrow(res) == 0L || is.na(res[["content"]][[1L]])) {
            stop("could not read remote datapackage.json at '", shown, "'")
        }
        return(.parseManifest(res[["content"]][[1L]], shown))
    }
    if (!file.exists(dp))
        .manifestError("there is no datapackage.json at '", dp, "'")
    info <- file.info(dp, extra_cols = FALSE)
    if (isTRUE(info[["isdir"]]))
        .manifestError("'", dp, "' is a directory")
    size <- info[["size"]]
    if (is.na(size) || size == 0)
        .manifestError("'", dp, "' is empty, or is not a regular file")
    text <- readChar(dp, size, useBytes = TRUE)
    Encoding(text) <- "UTF-8"
    .parseManifest(text, dp)
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Safety of what is read
###
### A package is read on the word of its datapackage.json, which can have been
### written by another tool, or edited. The manifest has to be the shape that
### the reader walks, and a resource can only name a place inside the package.
###

.manifestError <- function(...) {
    .stopSuite("biocduckdb_manifest_error", "invalid datapackage.json: ", ...)
}

.validateDatapackage <- function(package) {
    if (!is.list(package) || is.data.frame(package))
        .manifestError("it must be a JSON object")
    if (length(package) == 0L)
        .manifestError("it is empty")
    model <- package[["model"]]
    if (!is.null(model) && !(is.character(model) && length(model) == 1L && !is.na(model)))
        .manifestError("'model' must be a string")
    resources <- package[["resources"]]
    if (is.null(resources)) {
        .raiseManifestProblems(package)
        return(invisible(package))
    }
    if (!is.list(resources))
        .manifestError("'resources' must be an array")
    for (i in seq_along(resources)) {
        r <- resources[[i]]
        if (!is.list(r))
            .manifestError("resource ", i, " must be an object")
        for (field in c("name", "path")) {
            v <- r[[field]]
            if (!is.character(v) || length(v) != 1L || is.na(v) || !nzchar(v))
                .manifestError("resource ", i, " needs a '", field, "' that is a non-empty string")
        }
        .checkResourcePath(r[["path"]], i)
        layout <- r[["layout"]]
        if (!is.null(layout) &&
            !(is.character(layout) && length(layout) == 1L && layout %in% .LAYOUTS))
            .manifestError("resource '", r[["name"]], "' has a layout that is not one of: ",
                           paste(.LAYOUTS, collapse = ", "))
    }
    paths <- vapply(resources, `[[`, character(1L), "path")
    dup <- unique(paths[duplicated(paths)])
    if (length(dup))
        .manifestError("these resources have the same path: ",
                       paste(sprintf("'%s'", head(dup, 5L)), collapse = ", "))
    nms <- vapply(resources, `[[`, character(1L), "name")
    dup <- unique(nms[duplicated(nms)])
    if (length(dup))
        .manifestError("these resources have the same name: ",
                       paste(sprintf("'%s'", head(dup, 5L)), collapse = ", "))
    .raiseManifestProblems(package)
    invisible(package)
}

.manifestProblem <- function(resource, level, check, message) {
    list(resource = if (is.null(resource)) NA_character_ else resource,
         level = level, check = check, message = message)
}

.isString <- function(x) is.character(x) && length(x) == 1L && !is.na(x)

.revisionStatus <- function(package) {
    problems <- list()
    add <- function(level, message)
        problems[[length(problems) + 1L]] <<- .manifestProblem(NULL, level, "revision", message)
    writer <- package[["writer"]]
    revision <- NULL
    if (!is.null(writer) && !(is.list(writer) && !is.data.frame(writer))) {
        add("error", "'writer' must be an object")
    } else {
        revision <- writer[["format_revision"]]
        if (is.null(revision)) {
            add("info", "the manifest has no writer block, so the package follows revision 1, before stamps")
        } else if (!is.numeric(revision) || length(revision) != 1L || is.na(revision)) {
            add("error", "'writer$format_revision' is not a number")
            revision <- NULL
        } else if (revision > .FORMAT_REVISION) {
            add("warning",
                sprintf("the package follows revision %d of the profile, which this version of BiocDuckDB (revision %d) does not know, so it may hold something that is not read as it was meant",
                        as.integer(revision), .FORMAT_REVISION))
        }
    }
    list(revision = revision, problems = problems)
}

.SE_MODELS <- c("summarized_experiment", "ranged_summarized_experiment",
                "single_cell_experiment")

.manifestProblems <- function(package) {
    out <- .revisionStatus(package)[["problems"]]
    add <- function(resource, level, check, message)
        out[[length(out) + 1L]] <<- .manifestProblem(resource, level, check, message)

    model <- package[["model"]]
    if (.isString(model) && !(model %in% .READABLE_MODELS)) {
        # information, not a warning: a model of one's own is supported, and reads as a list
        add(NULL, "info", "model",
            sprintf("the model '%s' is not one that readParquet() builds an object for (%s), so the package is read as a list of its resources. That is as intended for a model of your own, and what a misspelt one of these names gets",
                    model, paste(.READABLE_MODELS, collapse = ", ")))
    }
    profile <- package[["$schema"]]
    if (.isString(profile)) {
        major <- regmatches(profile, regexec("/profiles/([0-9]+)[.]", profile))[[1L]]
        if (length(major) == 2L && as.integer(major[2L]) != 2L) {
            add(NULL, "warning", "profile",
                sprintf("'$schema' names version %s of the Data Package profile, and BiocDuckDB writes and reads version 2",
                        major[2L]))
        }
    }

    resources <- package[["resources"]]
    known <- if (is.list(resources))
        vapply(resources, function(r) if (is.list(r) && .isString(r[["name"]])) r[["name"]] else NA_character_,
               character(1L)) else character()

    # What the model needs, said before what a missing resource leaves behind (a
    # key that names it): the missing resource is the cause, the key the effect.
    if (.isString(model)) {
        needed <- switch(model,
                         "summarized_experiment"        =,
                         "ranged_summarized_experiment" =,
                         "single_cell_experiment"       = c("features", "samples"),
                         "multi_assay_experiment"       = "subjects",
                         character())
        absent <- setdiff(needed, known)
        if (length(absent)) {
            add(NULL, "error", "manifest",
                if (identical(model, "multi_assay_experiment")) {
                    paste0("a multi_assay_experiment needs a resource named 'subjects' for the ",
                           "subject data, and this has: ",
                           paste(sprintf("'%s'", known[!is.na(known)]), collapse = ", "))
                } else {
                    paste0("a ", model, " needs resources named 'features' and 'samples', and ",
                           "this has no ", paste(sprintf("'%s'", absent), collapse = " or "))
                })
        }
    }
    if (!is.list(resources)) return(out)
    for (name in .unreadResources(package)) {
        add(name, "warning", "unread",
            "is not read: nothing in a package of this model uses a resource like it, so it is left out of the object")
    }
    for (r in resources) {
        if (!is.list(r) || !.isString(r[["name"]])) next
        name <- r[["name"]]
        schema <- r[["schema"]]
        if (is.null(schema)) next
        if (!is.list(schema) || is.data.frame(schema)) {
            add(name, "error", "manifest", "'schema' must be an object")
            next
        }
        fields <- schema[["fields"]]
        fieldnames <- NULL
        if (!is.null(fields)) {
            ok <- is.list(fields) && !is.data.frame(fields) &&
                all(vapply(fields, function(f) is.list(f) && .isString(f[["name"]]), logical(1L)))
            if (ok) {
                fieldnames <- vapply(fields, `[[`, character(1L), "name")
            } else {
                add(name, "error", "manifest",
                    "'schema$fields' must be an array of objects that each have a 'name' that is a string")
            }
        }
        pkey <- schema[["primaryKey"]]
        if (!is.null(pkey)) {
            if (!is.character(pkey) || length(pkey) == 0L || anyNA(pkey)) {
                add(name, "error", "manifest", "'schema$primaryKey' must be a string or an array of strings")
            } else if (!is.null(fieldnames) && !all(pkey %in% fieldnames)) {
                add(name, "error", "manifest",
                    sprintf("'schema$primaryKey' names %s, which %s not in the fields of the resource",
                            paste(sprintf("'%s'", setdiff(pkey, fieldnames)), collapse = ", "),
                            if (length(setdiff(pkey, fieldnames)) == 1L) "is" else "are"))
            }
        }
        sortOrder <- schema[["sortOrder"]]
        if (!is.null(sortOrder) &&
            !(is.list(sortOrder) && !is.data.frame(sortOrder) && length(sortOrder) > 0L &&
              all(vapply(sortOrder, function(o) is.list(o) && .isString(o[["field"]]), logical(1L))))) {
            add(name, "error", "manifest",
                "'schema$sortOrder' must be a non-empty array of objects that each have a 'field' that is a string")
        }
        fks <- schema[["foreignKeys"]]
        if (!is.null(fks)) {
            ok <- is.list(fks) && !is.data.frame(fks) &&
                all(vapply(fks, function(k) {
                    is.list(k) && is.character(k[["fields"]]) && length(k[["fields"]]) > 0L &&
                        (is.null(k[["reference"]]) || is.list(k[["reference"]]))
                }, logical(1L)))
            if (!ok) {
                add(name, "error", "manifest",
                    "'schema$foreignKeys' must be an array of objects that each have 'fields' and, if they have one, a 'reference' that is an object")
            } else {
                ftypes <- if (!is.null(fieldnames))
                    setNames(lapply(fields, function(f) f[["type"]]), fieldnames) else list()
                for (k in fks) {
                    target <- k[["reference"]][["resource"]]
                    if (.isString(target) && nzchar(target) && !(target %in% known)) {
                        add(name, "error", "manifest",
                            sprintf("a foreign key names the resource '%s', which is not in the package", target))
                    }
                    # Warnings, not errors: a package with such a key still reads
                    local <- k[["fields"]]
                    if (!is.null(fieldnames) && !all(local %in% fieldnames)) {
                        add(name, "warning", "foreign key",
                            sprintf("a foreign key names the field %s, which is not in the fields of the resource",
                                    paste(sprintf("'%s'", setdiff(local, fieldnames)), collapse = ", ")))
                    }
                    for (f in intersect(local, names(ftypes))) {
                        if (identical(ftypes[[f]], "array")) {
                            add(name, "warning", "foreign key",
                                sprintf("the foreign key on '%s' is on a field that holds a list for each row, which a Frictionless foreign key cannot reference; hold one row for each (row, value) pair in a long table and key that",
                                        f))
                        }
                    }
                    tfields <- k[["reference"]][["fields"]]
                    if (.isString(target) && target %in% known && is.character(tfields)) {
                        tres <- resources[[match(target, known)]]
                        tnames <- tres[["schema"]][["fields"]]
                        if (is.list(tnames) && length(tnames) &&
                            all(vapply(tnames, function(f) is.list(f) && .isString(f[["name"]]), logical(1L)))) {
                            tnames <- vapply(tnames, `[[`, character(1L), "name")
                            if (!all(tfields %in% tnames)) {
                                add(name, "warning", "foreign key",
                                    sprintf("a foreign key refers to the field %s of '%s', which is not in the fields of that resource",
                                            paste(sprintf("'%s'", setdiff(tfields, tnames)), collapse = ", "), target))
                            }
                        }
                    }
                }
            }
        }

        layout <- r[["layout"]]
        required <- character()
        if (.isString(model) && model %in% .SE_MODELS && name %in% c("features", "samples")) {
            if (is.null(schema[["sortOrder"]]))
                add(name, "error", "manifest",
                    "has no 'schema$sortOrder' that names its key column, the integers that the assays refer to")
        } else if (identical(layout, "embedding_table")) {
            lacking <- setdiff(c("sortOrder", "primaryKey"), names(schema))
            if (length(lacking))
                add(name, "error", "manifest",
                    sprintf("an embedding_table needs %s in its schema: the sortOrder names the key column and the primaryKey the names of the rows",
                            paste(sprintf("'%s'", lacking), collapse = " and ")))
        } else if (identical(layout, "coord_array") && length(.schema_keycols(schema)) == 0L) {
            add(name, "error", "manifest",
                "has no foreignKeys or sortOrder that name its index columns")
        }
    }
    out
}

.problemText <- function(p) {
    if (is.na(p[["resource"]])) p[["message"]] else
        sprintf("resource '%s': %s", p[["resource"]], p[["message"]])
}

.raiseManifestProblems <- function(package) {
    errs <- Filter(function(p) identical(p[["level"]], "error"), .manifestProblems(package))
    if (length(errs)) {
        .manifestError(paste(vapply(head(errs, 5L), .problemText, character(1L)), collapse = "; "),
                       if (length(errs) > 5L) paste0("; and ", length(errs) - 5L, " more"))
    }
    invisible(NULL)
}

.warnManifest <- function(package) {
    for (p in .manifestProblems(package)) {
        if (identical(p[["level"]], "warning"))
            .warnSuite(if (identical(p[["check"]], "unread")) "biocduckdb_lossy_warning"
                       else "biocduckdb_format_warning",
                       .problemText(p))
    }
    invisible(NULL)
}

.unreadResources <- function(package) {
    model <- package[["model"]]
    resources <- package[["resources"]]
    if (!.isString(model) || !(model %in% .SE_MODELS) || !is.list(resources))
        return(character())
    resources <- Filter(function(r) is.list(r) && .isString(r[["name"]]), resources)
    used <- character()
    take <- function(dimension, layout = NULL, first = FALSE) {
        found <- .filterResources(resources, dimension, layout)
        if (first) found <- head(found, 1L)
        used <<- c(used, vapply(found, `[[`, character(1L), "name"))
    }
    used <- c("features", "samples")
    take("crossed", c("coord_array", "data_frame", "transposed_data_frame"))
    if (identical(model, "single_cell_experiment")) {
        take("sample", "embedding_table", first = TRUE)
        take("feature", "embedding_table", first = TRUE)
        take("crossed", "nested_experiment")
        take(c("feature", "sample"), "nested_data_frame")
        take(c("feature", "sample"), "graph_edges")
    }
    referenced <- .referencedMetadataResources(package[["annotations"]] %||% list())
    for (r in .filterResources(resources, "unbound")) {
        if (startsWith(as.character(r[["path"]]), "unbound_"))
            used <- c(used, r[["name"]])
    }
    names <- vapply(resources, `[[`, character(1L), "name")
    setdiff(names, c(used, referenced))
}

.checkResourcePath <- function(relpath, index = NULL) {
    where <- if (is.null(index)) "" else paste0("resource ", index, ": ")
    if (grepl("^([A-Za-z][A-Za-z0-9+.-]*://|/|\\\\|~|[A-Za-z]:)", relpath))
        .manifestError(where, "the path '", relpath, "' is not relative to the package")
    parts <- strsplit(relpath, "[/\\\\]")[[1L]]
    if (any(parts == ".."))
        .manifestError(where, "the path '", relpath, "' leaves the package")
    if (grepl("[[:cntrl:]]", relpath))
        .manifestError(where, "the path has a control character")
    invisible(relpath)
}

.resourcePath <- function(path, relpath) {
    .checkResourcePath(relpath)
    full <- file.path(path, relpath)
    .checkInsidePackage(path, full, relpath)
    full
}

.checkInsidePackage <- function(path, full, relpath) {
    if (!is.character(path) || length(path) != 1L || is.na(path) ||
        .isRemoteTarget(path) || !file.exists(full)) {
        return(invisible(NULL))
    }
    root <- normalizePath(path, winslash = "/", mustWork = FALSE)
    real <- normalizePath(full, winslash = "/", mustWork = FALSE)
    if (!(identical(real, root) || startsWith(real, paste0(sub("/$", "", root), "/")))) {
        .stopSuite("biocduckdb_resource_error",
                   "the path '", relpath, "' is a link that leads outside the package, to '",
                   real, "'. A package is read from its own directory only")
    }
    if (dir.exists(full)) {
        entries <- list.files(full, recursive = TRUE, all.files = TRUE, no.. = TRUE,
                              include.dirs = TRUE, full.names = TRUE)
        links <- entries[nzchar(Sys.readlink(entries))]
        for (entry in links) {
            target <- normalizePath(entry, winslash = "/", mustWork = FALSE)
            if (!startsWith(target, paste0(sub("/$", "", root), "/"))) {
                .stopSuite("biocduckdb_resource_error",
                           "'", substring(entry, nchar(file.path(path, "")) + 1L),
                           "', inside the resource '", relpath, "', is a link that leads outside ",
                           "the package, to '", target, "'. A package is read from its own ",
                           "directory only")
            }
        }
    }
    invisible(NULL)
}

#' @importFrom DuckDBDataFrame readParquetSchema
.checkSchemaDrift <- function(fullpath, resource) {
    if (grepl("^[A-Za-z][A-Za-z0-9+.-]*://", fullpath) || !file.exists(fullpath))
        return(invisible(NULL))
    schema <- resource[["schema"]]
    listed <- vapply(schema[["fields"]], `[[`, character(1L), "name")
    actual <- tryCatch(names(readParquetSchema(fullpath)), error = function(e) NULL)
    if (is.null(actual) || length(listed) == 0L)
        return(invisible(NULL))
    partitions <- .schema_partitions(schema)
    missing <- setdiff(listed, c(actual, partitions))
    if (length(missing))
        stop("the file of resource '", resource[["name"]], "' has no column for ",
             paste(sprintf("'%s'", head(missing, 5L)), collapse = ", "),
             if (length(missing) > 5L) ", ...",
             ", which datapackage.json lists. The package is not complete.",
             call. = FALSE)
    extra <- setdiff(actual, c(listed, partitions))
    if (length(extra))
        warning("the file of resource '", resource[["name"]], "' has columns that ",
                "datapackage.json does not list, which are not read: ",
                paste(sprintf("'%s'", head(extra, 5L)), collapse = ", "),
                if (length(extra) > 5L) ", ...", call. = FALSE)
    invisible(NULL)
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Helper functions
###

.schema_keycols <- function(schema) {
    keycol <- schema[["sortOrder"]][[1L]][["field"]] %||% schema[["primaryKey"]]
    if (is.null(keycol)) {
        keycol <- unlist(lapply(schema[["foreignKeys"]], `[[`, "fields"))
    }
    keycol
}

.schema_datacols <- function(schema) {
    all_fields <- vapply(schema[["fields"]], `[[`, character(1L), "name")
    keycol <- .schema_keycols(schema)
    pkey <- schema[["primaryKey"]]
    graph_structural <- unlist(schema[["graphEdges"]][c("from", "to")])
    exclude <- c(keycol,
                 "__element__",
                 if (!is.null(pkey) && !identical(pkey, keycol)) pkey,
                 .schema_partitions(schema),
                 unlist(schema[["genomicCoords"]]),
                 graph_structural)
    setdiff(all_fields, exclude)
}

## Factor levels recorded for the given data columns, in DuckDBTable's
## 'collevels' shape (named list of list(levels, ordered)). Only the flat-table
## factor shape (categories = character vector of levels, from
## fieldtypes.R:.fieldtype.factor) is restored here; the array/keycol shape
## (categories = list of {value, label} structs) is left to the array reader.
.schema_collevels <- function(schema, datacols) {
    fields <- schema[["fields"]]
    if (length(fields) == 0L) {
        return(NULL)
    }
    names(fields) <- vapply(fields, `[[`, character(1L), "name")
    out <- list()
    for (nm in intersect(datacols, names(fields))) {
        cats <- fields[[nm]][["categories"]]
        if (is.null(cats) || length(cats) == 0L) {
            next
        }
        ftype <- fields[[nm]][["type"]]
        if (!is.null(ftype) && !identical(ftype, "string")) {
            next
        }
        first <- cats[[1L]]
        if (is.list(first) && !is.null(first[["value"]])) {
            next  # array/keycol {value,label} shape, not a flat factor
        }
        out[[nm]] <- list(levels = as.character(unlist(cats)),
                          ordered = isTRUE(fields[[nm]][["categoriesOrdered"]]))
    }
    if (length(out) == 0L) NULL else out
}

.schema_genomic <- function(schema, role) {
    schema[["genomicCoords"]][[role]]
}

#' @importFrom Seqinfo Seqinfo
.schema_seqinfo <- function(schema) {
    records <- schema[["seqinfo"]]
    if (is.list(records) && length(records) > 0L) {
        one <- function(key, type, na) {
            vapply(records, function(r) {
                v <- r[[key]]
                if (is.null(v)) na else v
            }, type)
        }
        return(Seqinfo(one("seqname", "", NA_character_),
                       one("seqlength", 0, NA_real_),
                       one("isCircular", NA, NA),
                       one("genome", "", NA_character_)))
    }
    name <- .schema_genomic(schema, "seqname")
    for (field in schema[["fields"]]) {
        if (!identical(field[["name"]], name)) next
        cats <- field[["categories"]]
        if (length(cats) > 0L && !is.list(cats[[1L]])) {
            return(Seqinfo(as.character(unlist(cats))))
        }
    }
    NULL
}

.schema_graph <- function(schema, role) {
    schema[["graphEdges"]][[role]]
}

.schema_partitions <- function(schema) {
    schema[["partitioning"]]
}

.isMetadataStub <- function(x) {
    is.list(x) && !is.null(x[["__type__"]]) && is.character(x[["__type__"]])
}

.decodeNonfinite <- function(stub) {
    switch(as.character(stub[["value"]])[1L],
           nan = NaN, inf = Inf, "-inf" = -Inf, stub)
}

.decodeEmptyArray <- function(stub) {
    dtype <- as.character(stub[["dtype"]])[1L]
    if (is.na(dtype)) return(stub)
    if (grepl("^(float|double)", dtype)) numeric()
    else if (grepl("^u?int", dtype)) integer()
    else if (grepl("^bool", dtype)) logical()
    else character()
}

.nestedMappingChildren <- function(x) {
    nms <- setdiff(names(x), "__type__")
    if (identical(nms, "children") && is.list(x[["children"]]))
        return(x[["children"]])
    x[nms]
}

.referencedMetadataResources <- function(annotations) {
    .collectRefs <- function(x) {
        if (!.isMetadataStub(x)) {
            if (is.list(x) && !is.data.frame(x))
                return(unlist(lapply(x, .collectRefs), use.names = FALSE))
            return(character(0L))
        }
        if (identical(x[["__type__"]], "parquet_ref"))
            return(x[["resource"]])
        if (identical(x[["__type__"]], "nested_mapping")) {
            return(unlist(lapply(.nestedMappingChildren(x), .collectRefs),
                          use.names = FALSE))
        }
        character(0L)
    }
    unique(unlist(lapply(annotations, .collectRefs), use.names = FALSE))
}

.deserializeMetadataValue <- function(value, resources_by_name, path, ...) {
    if (!.isMetadataStub(value)) {
        if (is.list(value) && !is.data.frame(value)) {
            if (any(vapply(value, .isMetadataStub, logical(1L)))) {
                return(lapply(value, .deserializeMetadataValue,
                              resources_by_name = resources_by_name,
                              path = path, ...))
            }
        }
        return(value)
    }
    switch(value[["__type__"]],
           parquet_ref = {
               res <- resources_by_name[[value[["resource"]]]]
               if (is.null(res)) {
                   stop("Metadata resource '", value[["resource"]],
                        "' not found in datapackage.json")
               }
               .readParquetResource(path, res, ...)
           },
           nested_mapping = {
               children <- .nestedMappingChildren(value)
               lapply(children, .deserializeMetadataValue,
                      resources_by_name = resources_by_name,
                      path = path, ...)
           },
           nonfinite_float = .decodeNonfinite(value),
           empty_array = .decodeEmptyArray(value),
           value)
}

.deserializeMetadata <- function(annotations, resources, path, ...) {
    annotations <- annotations %||% list()
    resources_by_name <- setNames(resources,
                                  vapply(resources, `[[`, character(1L), "name"))
    metadata <- lapply(annotations, .deserializeMetadataValue,
                       resources_by_name = resources_by_name,
                       path = path, ...)
    referenced <- .referencedMetadataResources(annotations)
    for (res in .filterResources(resources, "unbound")) {
        nm <- res[["name"]]
        path_nm <- res[["path"]]
        if (is.null(metadata[[nm]]) && !(nm %in% referenced) &&
            startsWith(path_nm, "unbound_")) {
            metadata[[nm]] <- .readParquetResource(path, res, ...)
        }
    }
    metadata
}

.filterResources <- function(resources, dimension, layout = NULL) {
    if (is.null(layout)) {
        fun <- function(x) isTRUE(x[["dimension"]] %in% dimension)
    } else {
        fun <- function(x) {
            isTRUE(x[["dimension"]] %in% dimension) &&
            isTRUE(x[["layout"]] %in% layout)
        }
    }
    Filter(fun, resources)
}

#' @importFrom S4Vectors SimpleList
.readParquetSimpleList <- function(path, package, ...) {
    resources <- package[["resources"]]
    out <- lapply(resources, function(r) .readParquetResource(path, r, ...))
    names(out) <- vapply(resources, `[[`, character(1L), "name")
    SimpleList(out)
}

.resourceError <- function(resource, ..., parent = NULL, class = NULL) {
    classes <- if (is.null(parent)) character() else
        setdiff(class(parent), c("error", "condition", "biocduckdb_resource_error", "biocduckdb_error"))
    .stopSuite(c(class, "biocduckdb_resource_error", classes),
               "resource '", resource[["name"]], "' (", resource[["path"]], "): ", ...,
               fields = list(parent = parent))
}

.readParquetResource <- function(path, resource, ...) {
    layout <- resource[["layout"]]
    if (!(is.character(layout) && length(layout) == 1L && !is.na(layout)))
        .resourceError(resource, "has no 'layout', so it cannot be read")
    fullpath <- .resourceFullPath(path, resource)
    if (isTRUE(layout %in% c("data_frame", "embedding_table", "nested_data_frame")))
        .checkSchemaDrift(fullpath, resource)
    tryCatch(.readParquetLayout(fullpath, resource, ...),
             error = function(e) {
                 if (inherits(e, c("biocduckdb_manifest_error", "biocduckdb_resource_error")))
                     stop(e)
                 .resourceError(resource, conditionMessage(e), parent = e)
             })
}

.resourceFullPath <- function(path, resource) {
    fullpath <- .resourcePath(path, resource[["path"]])
    if (!.isRemoteTarget(fullpath) && !file.exists(fullpath))
        .resourceError(resource, "it is not in the package")
    if (!.isRemoteTarget(fullpath)) {
        markers <- .incompleteMarkers(fullpath, nested_only = TRUE)
        if (length(markers)) {
            .resourceError(resource, .markerText(markers), " ",
                           if (length(markers) == 1L) "is" else "are",
                           " marked incomplete: '", .INCOMPLETE, "' is present, so the resource ",
                           "was still being written. Re-run the writer, or delete the marker if ",
                           "the write is known to have completed.")
        }
    }
    .checkStamps(fullpath, resource)
    fullpath
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Stamps: what a resource held when it was written
###

.readState <- new.env(parent = emptyenv())

.isUsualPartName <- function(files) {
    grepl("^(part|data)[-_]?[0-9]*[.](parquet|pq|parq)$", basename(files),
          ignore.case = TRUE)
}

.checkStampsMode <- function() {
    mode <- getOption("BiocDuckDB.check_stamps", "error")
    if (!(is.character(mode) && length(mode) == 1L && !is.na(mode) &&
          mode %in% c("error", "warn", "off"))) {
        stop("option 'BiocDuckDB.check_stamps' must be \"error\", \"warn\" or \"off\"",
             call. = FALSE)
    }
    mode
}

.stampMessage <- function(fullpath, resource, found, hint = TRUE) {
    stamped <- resource[["parts"]]
    msg <- sprintf("it has %d Parquet file%s and was written with %d, so the package changed after it was written",
                   length(found), if (length(found) == 1L) "" else "s", as.integer(stamped))
    if (length(found) < stamped) {
        msg <- paste0(msg, " (a file was deleted, or was not copied)")
    } else {
        rel <- substring(found, nchar(fullpath) + 2L)
        odd <- rel[!.isUsualPartName(found)]
        msg <- paste0(msg, " (a file was added or copied",
                      if (length(odd))
                          paste0(": ", paste(sprintf("'%s'", head(odd, 5L)), collapse = ", "),
                                 if (length(odd) > 5L) ", ..."),
                      ")")
    }
    w <- .readState[["writer"]]
    if (is.list(w) && !is.null(w[["name"]])) {
        msg <- paste0(msg, ". The package was last written by ", w[["name"]],
                      if (!is.null(w[["version"]])) paste0(" ", w[["version"]]))
    }
    if (hint) {
        msg <- paste0(msg, ". Set options(BiocDuckDB.check_stamps = \"off\") to read it as it is")
    }
    msg
}

#' @importFrom DuckDBDataFrame parquetPartFiles
.checkStamps <- function(fullpath, resource) {
    mode <- .checkStampsMode()
    if (mode == "off" || .isRemoteTarget(fullpath) ||
        !identical(resource[["format"]], "parquet")) {
        return(invisible(NULL))
    }
    stamped <- resource[["parts"]]
    if (is.null(stamped)) {
        return(invisible(NULL))   # a package without stamps: an older writer
    }
    if (!(is.numeric(stamped) && length(stamped) == 1L && !is.na(stamped) && stamped >= 0)) {
        .manifestError("resource '", resource[["name"]], "' has a 'parts' that is not a ",
                       "non-negative number")
    }
    found <- parquetPartFiles(fullpath)
    if (length(found) == stamped) {
        return(invisible(NULL))
    }
    msg <- .stampMessage(fullpath, resource, found)
    if (mode == "warn") {
        .warnSuite("biocduckdb_stamp_warning", "resource '", resource[["name"]], "' (",
                   resource[["path"]], "): ", msg)
        return(invisible(NULL))
    }
    .resourceError(resource, msg, class = "biocduckdb_stamp_error")
}

.readParquetLayout <- function(fullpath, resource, ...) {
    switch(resource[["layout"]],
           "data_frame"            =,
           "embedding_table"       =,
           "nested_data_frame"     =,
           "spatial_points"        =,
           "spatial_shapes"        = .readParquetSpatialDataFrame(fullpath, resource, ...),
           "transposed_data_frame" = .readParquetTransposedDataFrame(fullpath, resource, ...),
           "coord_array"           = .readParquetArray(fullpath, resource, ...),
           "genomic_ranges"        = .readParquetGenomicRanges(fullpath, resource, ...),
           "genomic_ranges_list"   = .readParquetGenomicRangesList(fullpath, resource, ...),
           "spatial_raster_ref"    = .readParquetRasterRef(fullpath, resource, ...),
           "spatial_label_coord"   = .readParquetArray(fullpath, resource, ...),
           "graph_edges"           = .readParquetGraphEdges(fullpath, resource, ...),
           stop("the layout '", resource[["layout"]], "' cannot be read as a resource"))
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### DataFrame objects
###

#' @importFrom DuckDBDataFrame DuckDBDataFrame
.readParquetDataFrame <-
function(path,
         resource,
         datacols = .schema_datacols(resource[["schema"]]),
         keycol = .schema_keycols(resource[["schema"]]),
         ...)
{
    if (length(keycol) > 1L) {
        keycol <- keycol[1L]
    }
    DuckDBDataFrame(path, datacols = datacols, keycol = keycol,
                    collevels = .schema_collevels(resource[["schema"]], datacols))
}

#' @importFrom DuckDBDataFrame DuckDBDataFrame acquireDuckDBConn
.readParquetSpatialDataFrame <-
function(path,
         resource,
         datacols = .schema_datacols(resource[["schema"]]),
         keycol = .schema_keycols(resource[["schema"]]),
         ...)
{
    if (resource[["layout"]] == "spatial_shapes" &&
        requireNamespace("DuckDBSpatial", quietly = TRUE)) {
        DuckDBSpatial::enableGeoParquetConversion(acquireDuckDBConn())
    }
    if (length(keycol) > 1L)
        keycol <- keycol[1L]
    DuckDBDataFrame(path, datacols = datacols, keycol = keycol,
                    collevels = .schema_collevels(resource[["schema"]], datacols))
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### TransposedDataFrame objects
###

#' @importFrom DuckDBDataFrame DuckDBDataFrame
.readParquetTransposedDataFrame <-
function(path,
         resource,
         datacols = .schema_datacols(resource[["schema"]]),
         keycol = .schema_keycols(resource[["schema"]]),
         ...)
{
    if (length(keycol) > 1L) {
        keycol <- keycol[1L]
    }
    t(DuckDBDataFrame(path, datacols = datacols, keycol = keycol))
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### GenomicRanges objects
###

#' @importFrom DuckDBGRanges DuckDBGRanges
.readParquetGenomicRanges <-
function(path,
         resource,
         datacols = .schema_datacols(resource[["schema"]]),
         keycol = .schema_keycols(resource[["schema"]]),
         ...)
{
    schema <- resource[["schema"]]
    DuckDBGRanges(path,
                  seqnames = .schema_genomic(schema, "seqname"),
                  start    = .schema_genomic(schema, "start"),
                  end      = .schema_genomic(schema, "end"),
                  strand   = .schema_genomic(schema, "strand"),
                  mcols    = datacols,
                  keycol   = keycol,
                  seqinfo  = .schema_seqinfo(schema))
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### GenomicRangesList objects
###

#' @importFrom DuckDBGRanges DuckDBGRangesList
#' @importFrom S4Vectors mcols mcols<-
.readParquetGenomicRangesList <-
function(path,
         resource,
         datacols = .schema_datacols(resource[["schema"]]),
         keycol = .schema_keycols(resource[["schema"]]),
         ...)
{
    schema <- resource[["schema"]]
    DuckDBGRangesList(path,
                      seqnames = .schema_genomic(schema, "seqname"),
                      start    = .schema_genomic(schema, "start"),
                      end      = .schema_genomic(schema, "end"),
                      strand   = .schema_genomic(schema, "strand"),
                      mcols    = datacols,
                      keycol   = keycol,
                      seqinfo  = .schema_seqinfo(schema))
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Graph edges (SelfHits) objects
###

#' @importFrom DuckDBDataFrame DuckDBSelfHits
.readParquetGraphEdges <-
function(path,
         resource,
         datacols = .schema_datacols(resource[["schema"]]),
         keycol = NULL,
         ...)
{
    # Graph edges are order-immaterial. Use keycol = NULL.
    schema <- resource[["schema"]]
    DuckDBSelfHits(path,
                   from = .schema_graph(schema, "from"),
                   to = .schema_graph(schema, "to"),
                   nnode = .schema_graph(schema, "nnode"),
                   mcols = datacols,
                   keycol = keycol)
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Array objects
###

.arrayDatacol <- function(resource) {
    candidates <- .schema_datacols(resource[["schema"]])
    if (length(candidates) == 1L)
        return(candidates)
    if ("value" %in% candidates)
        return("value")
    if (length(candidates) == 0L)
        .resourceError(resource, "lists no column for its values")
    .resourceError(resource, "lists these columns that could hold its values and none is ",
                   "named 'value': ", paste(sprintf("'%s'", candidates), collapse = ", "))
}

.zeroFill <- function(type) {
    switch(type, boolean = FALSE, integer = 0L, number = 0, string = "")
}

.fillProblem <- function(resource) {
    if (!("fillValue" %in% names(resource)))
        return(NULL)
    fill <- resource[["fillValue"]]
    if (is.null(fill))
        return(paste0("'fillValue' is null, an NA fill, which is declared but not read: ",
                      "this version reads only the zero fill of the type of the values"))
    if (!(is.atomic(fill) && length(fill) == 1L && !is.na(fill)))
        return("'fillValue' must be a single boolean, integer, number or string, or null")
    datacol <- tryCatch(.arrayDatacol(resource), error = function(e) NULL)
    if (is.null(datacol))
        return(NULL)
    fields <- resource[["schema"]][["fields"]]
    names(fields) <- vapply(fields, `[[`, character(1L), "name")
    type <- fields[[datacol]][["type"]]
    zero <- .zeroFill(if (isSingleString(type)) type else "")
    if (is.null(zero))
        return(sprintf("'fillValue' is declared for the values '%s' of type '%s', which has no fill",
                       datacol, format(type)))
    ok <- switch(type, boolean = is.logical(fill), integer = is.numeric(fill) && fill == round(fill),
                 number = is.numeric(fill), string = is.character(fill))
    if (!ok)
        return(sprintf("'fillValue' is %s, but the values '%s' have type '%s'",
                       format(fill), datacol, type))
    if (!identical(unname(fill == zero), TRUE))
        return(sprintf("'fillValue' is %s, which is declared but not read: this version reads only %s, the zero fill of the type '%s'",
                       encodeString(format(fill), quote = if (is.character(fill)) "\"" else ""),
                       encodeString(format(zero), quote = if (is.character(zero)) "\"" else ""),
                       type))
    NULL
}

#' @importFrom DuckDBDataFrame readParquetSchema
.arrayValueType <- function(fullpath, resource, datacol) {
    fields <- resource[["schema"]][["fields"]]
    names(fields) <- vapply(fields, `[[`, character(1L), "name")
    field_type <- fields[[datacol]][["type"]]
    if (identical(field_type, "number"))
        return("double")
    if (identical(field_type, "integer")) {
        stored <- tryCatch(readParquetSchema(fullpath)[[datacol]]$ToString(),
                           error = function(e) NA_character_)
        if (!is.na(stored) && grepl("^(u?int8|u?int16|int32)$", stored))
            return("integer")
    }
    NULL
}

#' @importFrom DuckDBArray DuckDBArray DuckDBMatrix
#' @importFrom stats setNames
.readParquetArray <-
function(path,
         resource,
         keycols = NULL,
         dimtbls = NULL, ...)
{
    schema <- resource[["schema"]]
    key_names <- .schema_keycols(schema)
    if (length(key_names) == 0L)
        .resourceError(resource, "has no foreignKeys or sortOrder that name its index columns")
    if (is.null(keycols)) {
        fields <- schema[["fields"]]
        names(fields) <- vapply(fields, `[[`, character(1L), "name")
        keycols <- lapply(fields[key_names], function(x) {
            if (is.null(x[["categories"]])) {
                NULL
            } else {
                cats <- x[["categories"]]
                vals <- lapply(cats, `[[`, "value")
                labs <- lapply(cats, `[[`, "label")
                if (length(cats) > 0L && all(lengths(vals) == 1L) && all(lengths(labs) == 1L) &&
                    !anyNA(unlist(vals))) {
                    setNames(unlist(vals), unlist(labs))
                } else {
                    sapply(cats, function(y) {
                        sort(setNames(y[["value"]], y[["label"]]))
                    })
                }
            }
        })
    }
    datacol <- .arrayDatacol(resource)
    problem <- .fillProblem(resource)
    if (!is.null(problem))
        .resourceError(resource, problem, class = "biocduckdb_fill_error")
    type <- .arrayValueType(path, resource, datacol)

    if (length(keycols) == 2L) {
        DuckDBMatrix(path, datacol = datacol, keycols = keycols, dimtbls = dimtbls,
                     type = type)
    } else {
        DuckDBArray(path, datacol = datacol, keycols = keycols, dimtbls = dimtbls,
                    type = type)
    }
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### SummarizedExperiment objects
###

#' @importFrom DBI dbGetQuery dbQuoteIdentifier
#' @importFrom DuckDBDataFrame acquireDuckDBConn
.checkDuplicateCoords <- function(fullpath, resource) {
    if (.isRemoteTarget(fullpath)) return(invisible(NULL))
    keys <- .schema_keycols(resource[["schema"]])
    if (length(keys) == 0L) return(invisible(NULL))
    dup <- tryCatch({
        conn <- acquireDuckDBConn()
        k <- vapply(keys, function(x) as.character(dbQuoteIdentifier(conn, x)), "")
        dbGetQuery(conn, sprintf(
            "SELECT %1$s, count(*) AS n_rows FROM %2$s GROUP BY %1$s HAVING count(*) > 1 LIMIT 1",
            paste(k, collapse = ", "), .parquetSource(fullpath)))
    }, error = function(e) {
        .noteSkipped(fullpath, e)
        NULL
    })
    if (is.null(dup) || nrow(dup) == 0L) return(invisible(NULL))
    where <- paste(sprintf("%s = %s", keys, vapply(keys, function(k) format(dup[[k]][[1L]]), "")),
                   collapse = ", ")
    .resourceError(resource, "the coordinate (", where, ") is held ",
                   format(dup[["n_rows"]][[1L]], scientific = FALSE),
                   " times, and there may be more. A coordinate is held once; a repeat is ",
                   "usually an append that was written with an 'offset' that overlapped ",
                   "the coordinates that were already there")
}

#' @importFrom DuckDBDataFrame parquetSource
.parquetSource <- function(fullpath) parquetSource(fullpath)

.checkDenseKeys <- function(fullpath, resource, keycol) {
    if (.isRemoteTarget(fullpath) || length(keycol) != 1L || is.na(keycol))
        return(invisible(NULL))
    st <- tryCatch({
        conn <- acquireDuckDBConn()
        k <- as.character(dbQuoteIdentifier(conn, keycol))
        dbGetQuery(conn, sprintf(
            "SELECT count(*) AS n, min(%1$s) AS lo, max(%1$s) AS hi, count(DISTINCT %1$s) AS \"distinct\", count(*) - count(%1$s) AS missing FROM %2$s",
            k, .parquetSource(fullpath)))
    }, error = function(e) {
        .noteSkipped(fullpath, e)
        NULL
    })
    if (is.null(st) || nrow(st) != 1L)
        return(invisible(NULL))
    n <- as.numeric(st[["n"]])
    if (n == 0)
        return(invisible(NULL))
    lo <- as.numeric(st[["lo"]])
    hi <- as.numeric(st[["hi"]])
    if (as.numeric(st[["missing"]]) > 0 || as.numeric(st[["distinct"]]) != n || lo != 1 || hi != n) {
        .resourceError(resource, "its key column '", keycol, "' must hold the integers 1 to ",
                       format(n, scientific = FALSE), ", each once, and it holds ",
                       if (as.numeric(st[["missing"]]) > 0) "a missing value"
                       else if (as.numeric(st[["distinct"]]) != n) "a repeated value"
                       else sprintf("values from %s to %s", format(lo, scientific = FALSE),
                                    format(hi, scientific = FALSE)),
                       ". The rows of the assays are found by these integers.")
    }
    invisible(NULL)
}

#' @importFrom DuckDBDataFrame DuckDBDataFrame
#' @importFrom IRanges DataFrameList
#' @importFrom S4Vectors endoapply
#' @importFrom SingleCellExperiment SingleCellExperiment colPair<- rowPair<-
#' @importFrom stats setNames
#' @importFrom SummarizedExperiment SummarizedExperiment
.readParquetSE <- function(path, package, ...) {
    resources <- package[["resources"]]
    names(resources) <- vapply(package[["resources"]], `[[`, character(1L), "name")

    # Dimension Resources
    feature_res <- resources[["features"]]
    sample_res <- resources[["samples"]]
    missing_res <- c(if (is.null(feature_res)) "features",
                     if (is.null(sample_res)) "samples")
    if (length(missing_res))
        .manifestError("a ", package[["model"]], " needs resources named 'features' and ",
                       "'samples', and this has no ",
                       paste(sprintf("'%s'", missing_res), collapse = " or "))

    # Dimension Tables
    fun <- function(res) {
        schema <- res[["schema"]]
        keycol <- .schema_keycols(schema)
        fullpath <- .resourceFullPath(path, res)
        .checkDenseKeys(fullpath, res, keycol[1L])
        pkey <- schema[["primaryKey"]]
        name <- if (!identical(pkey, keycol)) pkey else NULL
        partitions <- .schema_partitions(schema)
        df <- DuckDBDataFrame(fullpath,
                              datacols = c(name, partitions),
                              keycol = keycol)
        df <- as.data.frame(df, optional = TRUE)
        if (length(name) > 0L) {
            rownames(df) <- df[[1L]]
            df <- df[-1L]
        }
        setNames(list(df), keycol)
    }
    dimtbls <- new.env(parent = emptyenv())
    dimtbls[["dimtbls"]] <- as(c(fun(feature_res), fun(sample_res)), "DataFrameList")
    dimkeycols <- lapply(dimtbls[["dimtbls"]],
                         function(x) setNames(seq_len(nrow(x)), rownames(x)))
    dimtbls[["dimtbls"]] <- endoapply(dimtbls[["dimtbls"]], function(x) {
        rownames(x) <- NULL
        x
    })

    # Feature Data
    keycol <- dimkeycols[1L]
    feature_data <- NULL
    feature_ranges <- NULL
    if (isTRUE(feature_res[["layout"]] %in% c("genomic_ranges", "genomic_ranges_list"))) {
        feature_ranges <- .readParquetResource(path, feature_res, keycol = keycol)
    } else {
        feature_data <- .readParquetResource(path, feature_res, keycol = keycol)
    }

    # Sample Data
    keycol <- dimkeycols[2L]
    samples <- .readParquetResource(path, sample_res, keycol = keycol)

    # Assays
    assay_res <- .filterResources(resources, "crossed",
                                  c("coord_array", "data_frame",
                                    "transposed_data_frame"))
    assays <- lapply(assay_res, function(res) {
        # Assays are written transposed, so we need to transpose them back. The
        # resource is read first: an error inside the argument of t() comes back
        # as a plain error of the S4 dispatch, without its class.
        seed <- .readParquetResource(path, res, keycol = rev(dimkeycols),
                                     dimtbls = dimtbls)
        t(seed)
    })
    names(assays) <- vapply(assay_res, `[[`, character(1L), "name")

    # Metadata
    metadata <- .deserializeMetadata(package[["annotations"]], resources, path, ...)

    # SummarizedExperiment
    if (isTRUE(package[["model"]] %in% c("ranged_summarized_experiment", "summarized_experiment"))) {
        se <- SummarizedExperiment(assays,
                                   rowData = feature_data,
                                   rowRanges = feature_ranges,
                                   colData = samples,
                                   metadata = metadata)
    } else if (isTRUE(package[["model"]] == "single_cell_experiment")) {
        # Reduced Dimensions
        rdim_res <- .filterResources(resources, "sample", "embedding_table")
        rdims <- if (length(rdim_res)) {
            as.list(.readParquetResource(path, rdim_res[[1L]], keycol = dimkeycols[2L]))
        } else {
            list()
        }

        # Alternative Experiments
        altexp_res <- .filterResources(resources, "crossed",
                                       "nested_experiment")
        alts <- if (length(altexp_res)) {
            as.list(.readParquetExps(path, altexp_res, ...))
        } else {
            list()
        }

        # SingleCellExperiment
        se <- SingleCellExperiment(assays,
                                   rowData = feature_data,
                                   rowRanges = feature_ranges,
                                   colData = samples,
                                   reducedDims = rdims,
                                   altExps = alts,
                                   mainExpName = package[["main_exp_name"]],
                                   metadata = metadata)

        # Row Loadings
        load_res <- .filterResources(resources, "feature", "embedding_table")
        if (length(load_res)) {
            rowLoadings(se) <- as.list(.readParquetResource(path, load_res[[1L]],
                                                            keycol = dimkeycols[1L]))
        }

        # Row Tables
        for (res in .filterResources(resources, "feature", "nested_data_frame")) {
            rowTable(se, res[["name"]]) <- .readParquetResource(path, res,
                                                                keycol = dimkeycols[1L])
        }

        # Column Tables
        for (res in .filterResources(resources, "sample", "nested_data_frame")) {
            colTable(se, res[["name"]]) <- .readParquetResource(path, res,
                                                                keycol = dimkeycols[2L])
        }

        # Row Pairs
        for (res in .filterResources(resources, "feature", "graph_edges")) {
            rowPair(se, res[["name"]]) <- .readParquetResource(path, res)
        }

        # Column Pairs
        for (res in .filterResources(resources, "sample", "graph_edges")) {
            colPair(se, res[["name"]]) <- .readParquetResource(path, res)
        }
    }

    se
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### ExperimentList objects
###

#' @importFrom MultiAssayExperiment ExperimentList
.readParquetExps <- function(path, resources, ...) {
    exps <- lapply(resources, function(res) {
        if (isTRUE(res[["layout"]] == "nested_experiment")) {
            readParquet(.resourcePath(path, res[["path"]]), ...)
        } else { # array-like object
            .readParquetResource(path, res, ...)
        }
    })
    names(exps) <- vapply(resources, `[[`, character(1L), "name")
    ExperimentList(exps)
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### MultiAssayExperiment objects
###

# Vendored from MultiAssayExperiment:::.sampleMapFromData() (unexported; an
# R CMD check NOTE otherwise flags the ':::' call), which auto-derives a
# sampleMap from colData rownames and the ExperimentList's own colnames
# exactly as MultiAssayExperiment()'s own constructor does when no sampleMap
# is supplied. Kept identical to the original.
#' @importFrom BiocBaseUtils selectSome
#' @importFrom S4Vectors DataFrame isEmpty
.sampleMapFromData <- function(colData, experiments) {
    samps <- colnames(experiments)
    assay <- factor(rep(names(samps), lengths(samps)), levels = names(samps))
    colname <- unlist(samps, use.names = FALSE)
    matches <- match(colname, rownames(colData))
    if (length(matches) && all(is.na(matches)))
        stop("No way to map colData to ExperimentList")
    else if (!length(matches) && !isEmpty(experiments))
        stop("colData rownames and ExperimentList colnames are empty")
    primary <- rownames(colData)[matches]
    autoMap <- DataFrame(assay = assay, primary = primary, colname = colname)
    missingPrimary <- is.na(autoMap[["primary"]])
    if (nrow(autoMap) && any(missingPrimary)) {
        notFound <- autoMap[missingPrimary, ]
        warning("Data dropped from ExperimentList (element - column):",
                selectSome(paste("\n", notFound[["assay"]], "-",
                                 notFound[["colname"]])),
                "\nUnable to map to rows of colData", call. = FALSE)
        autoMap <- autoMap[!missingPrimary, ]
    }
    autoMap
}

#' @importClassesFrom MultiAssayExperiment MultiAssayExperiment
#' @importClassesFrom S4Vectors DataFrame
#' @importFrom MultiAssayExperiment ExperimentList
#' @importFrom S4Vectors new2
.newMAE <- function(experiments, colData, sampleMap = NULL, metadata = list()) {
    if (is.null(metadata)) {
        metadata <- list()
    }
    experiments <- ExperimentList(experiments)
    if (is.null(sampleMap)) {
        sampleMap <- .sampleMapFromData(colData, experiments)
    }
    new2("MultiAssayExperiment",
         ExperimentList = experiments,
         colData        = colData,
         sampleMap      = as(sampleMap, "DataFrame"),
         metadata       = metadata,
         check          = FALSE)
}

#' @importClassesFrom MultiAssaySpatialExperiment MultiAssaySpatialExperiment
#' @importClassesFrom MultiAssaySpatialExperiment RasterLayerList
#' @importClassesFrom MultiAssaySpatialExperiment PointsLayerList
#' @importClassesFrom MultiAssaySpatialExperiment ShapesLayerList
#' @importFrom S4Vectors new2
.newMASE <-
function(mae, images, labels, points, shapes, imgData, spatialMap)
{
    new2("MultiAssaySpatialExperiment",
         mae,
         images     = as(images, "RasterLayerList"),
         labels     = as(labels, "RasterLayerList"),
         points     = as(points, "PointsLayerList"),
         shapes     = as(shapes, "ShapesLayerList"),
         imgData    = imgData,
         spatialMap = spatialMap,
         check      = FALSE)
}

#' @importFrom MultiAssayExperiment MultiAssayExperiment
#' @importFrom stats setNames
.readParquetMAE <- function(path, package, ...) {
    resources <- package[["resources"]]
    names(resources) <- vapply(package[["resources"]], `[[`, character(1L), "name")

    # Experiments
    exps_res <- .filterResources(resources, dimension = "crossed")
    experiments <- .readParquetExps(path, exps_res, ...)

    # Subject Data
    subject_res <- resources[["subjects"]]
    if (is.null(subject_res)) {
        .manifestError("a multi_assay_experiment needs a resource named 'subjects' ",
                       "for the subject data, and this has: ",
                       paste(sprintf("'%s'", names(resources)), collapse = ", "))
    }
    subject_schema <- subject_res[["schema"]]
    index <- .schema_keycols(subject_schema)
    pkey <- subject_schema[["primaryKey"]]
    name <- if (!is.null(pkey) && !identical(pkey, index)) pkey else NULL
    fullpath <- .resourceFullPath(path, subject_res)
    keycol <- .readParquetDataFrame(fullpath, resource = subject_res,
                                    datacols = name, keycol = index)
    keycol <- as.list(as.data.frame(keycol, optional = TRUE))
    subjects <- .readParquetDataFrame(fullpath, resource = subject_res,
                                      keycol = keycol)

    # Sample Map
    sample_map_res <- resources[["sample_map"]]
    if (is.null(sample_map_res)) {
        sample_map <- NULL
    } else {
        index <- .schema_keycols(sample_map_res[["schema"]])
        fullpath <- .resourcePath(path, sample_map_res[["path"]])
        sample_map <- .readParquetDataFrame(fullpath, resource = sample_map_res,
                                            keycol = index)
        sample_map <- as.data.frame(sample_map, optional = TRUE)
        sample_map[[1L]] <- factor(sample_map[[1L]], levels = names(experiments))
    }

    # Metadata
    metadata <- .deserializeMetadata(package[["annotations"]], resources, path, ...)

    # MultiAssayExperiment
    .newMAE(experiments, colData = subjects, sampleMap = sample_map,
            metadata = metadata)
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### MultiAssaySpatialExperiment objects
### -------------------------------------------------------------------------

#' @importFrom jsonlite read_json
#' @importFrom S4Vectors DataFrame
.readParquetMASE <- function(path, package, ...) {
    if (!requireNamespace("MultiAssaySpatialExperiment", quietly = TRUE)) {
        stop("package 'MultiAssaySpatialExperiment' is required to read ",
             "multi_assay_spatial_experiment; install it with ",
             "BiocManager::install(\"MultiAssaySpatialExperiment\")")
    }
    resources <- package[["resources"]]
    names(resources) <- vapply(package[["resources"]], `[[`,
                               character(1L), "name")

    # Base MAE object
    mae <- .readParquetMAE(path, package, ...)

    # Points (optional) - keep lazy DuckDBDataFrame
    points_res <- .filterResources(resources, "sample", "spatial_points")
    if (length(points_res)) {
        points_list <- lapply(points_res, function(r) {
            .readParquetResource(path, r, ...)
        })
        names(points_list) <- sub("^sample_points_", "",
            vapply(points_res, `[[`, character(1L), "name"))
        points <- MultiAssaySpatialExperiment::PointsLayerList(points_list)
    } else {
        points <- MultiAssaySpatialExperiment::PointsLayerList()
    }

    # Shapes (optional) - keep lazy DuckDBDataFrame
    shapes_res <- .filterResources(resources, "sample", "spatial_shapes")
    if (length(shapes_res)) {
        shapes_list <- lapply(shapes_res, function(r) {
            .readParquetResource(path, r, ...)
        })
        names(shapes_list) <- sub("^sample_shapes_", "",
            vapply(shapes_res, `[[`, character(1L), "name"))
        shapes <- MultiAssaySpatialExperiment::ShapesLayerList(shapes_list)
    } else {
        shapes <- MultiAssaySpatialExperiment::ShapesLayerList()
    }

    # Images (optional) - raster path references
    images <- MultiAssaySpatialExperiment::RasterLayerList()
    img_res <- .filterResources(resources, "sample", "spatial_raster_ref")
    img_names <- vapply(img_res, `[[`, character(1L), "name")
    img_res <- img_res[grep("^sample_images_", img_names)]
    if (length(img_res)) {
        images_list <- lapply(img_res, function(r) {
            .readParquetRasterRef(.resourcePath(path, r[["path"]]), r, ...)
        })
        names(images_list) <- sub("^sample_images_", "",
            vapply(img_res, `[[`, character(1L), "name"))
        images_list <- Filter(Negate(is.null), images_list)
        if (length(images_list))
            images <- MultiAssaySpatialExperiment::RasterLayerList(images_list)
    } else if (!is.null(resources[["images"]])) {
        fullpath <- .resourcePath(path, resources[["images"]][["path"]])
        if (dir.exists(fullpath)) {
            subdirs <- list.dirs(fullpath, recursive = FALSE, full.names = TRUE)
            if (length(subdirs)) {
                images_list <- lapply(subdirs, function(d) {
                    .readParquetRasterRef(d, list(path = basename(d)), ...)
                })
                names(images_list) <- basename(subdirs)
                images_list <- Filter(Negate(is.null), images_list)
                if (length(images_list))
                    images <- MultiAssaySpatialExperiment::RasterLayerList(images_list)
            }
        }
    }

    # Labels (optional) - raster refs or COO coord arrays
    labels <- MultiAssaySpatialExperiment::RasterLayerList()
    lab_coord <- .filterResources(resources, "sample", "spatial_label_coord")
    lab_ref <- .filterResources(resources, "sample", "spatial_raster_ref")
    lab_names <- vapply(lab_ref, `[[`, character(1L), "name")
    lab_ref <- lab_ref[grep("^sample_labels_", lab_names)]
    if (length(lab_coord)) {
        labels_list <- lapply(lab_coord, function(r) {
            .readParquetArray(.resourcePath(path, r[["path"]]), r, ...)
        })
        names(labels_list) <- sub("^sample_labels_", "",
            vapply(lab_coord, `[[`, character(1L), "name"))
        labels <- MultiAssaySpatialExperiment::RasterLayerList(labels_list)
    }
    if (length(lab_ref)) {
        ref_list <- lapply(lab_ref, function(r) {
            .readParquetRasterRef(.resourcePath(path, r[["path"]]), r, ...)
        })
        names(ref_list) <- sub("^sample_labels_", "",
            vapply(lab_ref, `[[`, character(1L), "name"))
        ref_list <- Filter(Negate(is.null), ref_list)
        if (length(ref_list)) {
            if (length(labels))
                labels[names(ref_list)] <- ref_list
            else
                labels <- MultiAssaySpatialExperiment::RasterLayerList(ref_list)
        }
    }

    # imgData (optional) - must materialize
    img_data <- NULL
    if (!is.null(resources[["img_data"]])) {
        fullpath <- .resourcePath(path, resources[["img_data"]][["path"]])
        img_data <- .readParquetDataFrame(fullpath,
                                          resource = resources[["img_data"]],
                                          ...)
        img_data <- as(img_data, "DFrame")

        # Reconstruct data column with SpatialImage objects from materialized files
        if ("image_file" %in% colnames(img_data)) {
            # Reconstruct StoredSpatialImage objects from saved PNG files
            img_objs <- lapply(seq_len(nrow(img_data)), function(i) {
                img_relpath <- img_data[["image_file"]][i]

                if (is.na(img_relpath)) {
                    return(NULL)
                }

                # Convert relative path to absolute path
                img_fullpath <- .resourcePath(path, img_relpath)

                if (file.exists(img_fullpath)) {
                    # Create StoredSpatialImage pointing to the materialized PNG
                    if (requireNamespace("SpatialExperiment", quietly = TRUE)) {
                        SpatialExperiment::SpatialImage(img_fullpath)
                    } else {
                        # Fallback: store path as character
                        img_fullpath
                    }
                } else {
                    warning("Image file not found: ", img_fullpath)
                    NULL
                }
            })

            # Remove image_file column and add reconstructed data column
            img_data[["image_file"]] <- NULL
            img_data[["data"]] <- img_objs
        } else {
            # Add data column with NULL values for compatibility if missing
            if (!"data" %in% colnames(img_data)) {
                img_data[["data"]] <- rep(list(NULL), nrow(img_data))
            }
        }
    }

    # spatialMap (optional) - materialize for MASE validation
    spatial_map <- NULL
    if (!is.null(resources[["spatial_map"]])) {
        spatial_map_res <- resources[["spatial_map"]]
        index <- .schema_keycols(spatial_map_res[["schema"]])
        fullpath <- .resourcePath(path, spatial_map_res[["path"]])
        x <- .readParquetDataFrame(fullpath, resource = spatial_map_res,
                                   keycol = index, ...)
        spatial_map <- as.data.frame(x, optional = TRUE)
        drop_cols <- intersect(c("__index__", "__element__"),
                               colnames(spatial_map))
        if (length(drop_cols)) {
            spatial_map <- spatial_map[,
                setdiff(colnames(spatial_map), drop_cols), drop = FALSE]
        }
        spatial_map <- DataFrame(spatial_map, check.names = FALSE)
    }

    # MultiAssaySpatialExperiment
    .newMASE(mae, images = images, labels = labels, points = points,
             shapes = shapes, imgData = img_data, spatialMap = spatial_map)
}
