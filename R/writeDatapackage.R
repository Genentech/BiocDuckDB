### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Datapackage envelope assembler
###
### The public, source-agnostic seam between "write resources" and "write the
### manifest". The experiment-level writeParquet() methods accumulate a list of
### Frictionless resource descriptors and then assemble the datapackage.json
### envelope; this function is that envelope step, factored out so that (a) the
### SummarizedExperiment and MultiAssayExperiment methods single-source it and
### (b) producers that build resources piecemeal -- streaming a dataset too large
### to hold in memory, or promoting from a foreign store -- can emit a conformant
### datapackage.json without hand-rolling it. It is the write half of the
### ingest contract; the read half is readParquet() (container level) and the
### DuckDBMatrix()/DuckDBArray()/DuckDBTable() constructors (component level),
### which attach existing Parquet in place.

#' Write a Frictionless datapackage.json envelope
#'
#' Assembles and writes the top-level \code{datapackage.json} manifest from a
#' list of already-written Frictionless resource descriptors. This is the
#' envelope step shared by the experiment-level \code{\link{writeParquet}}
#' methods, exposed so that producers who accumulate resources incrementally
#' (streaming large datasets, or promoting from another store) can emit a
#' conformant manifest without reconstructing an in-memory Bioconductor object.
#'
#' Each entry of \code{resources} is a Frictionless resource descriptor -- a list
#' with \code{name}, \code{path}, \code{dimension}, \code{layout}, \code{format},
#' \code{mediatype}, and \code{schema} -- exactly as returned by the primitive
#' \code{\link{writeParquet}} methods (array, \code{data.frame}, \code{DataFrame},
#' \code{SelfHits}). \code{NULL} entries are dropped, so the \code{NULL} returned
#' by append/streaming parts (see \code{\link{writeParquet}}) can be accumulated
#' and passed straight through. Descriptors are written verbatim otherwise; strip
#' any private, non-Frictionless keys before calling.
#'
#' @param model Character(1) package-level schema identifier that selects the
#'   \code{\link{readParquet}} reader used to reconstruct the container (e.g.
#'   \code{"summarized_experiment"}, \code{"single_cell_experiment"},
#'   \code{"multi_assay_experiment"}). See the "Supported Object Types"
#'   section of \code{?readParquet} for the documented \code{model} values
#'   and their per-resource directory/\code{dimtbl}/partitioning conventions.
#' @param resources A list of Frictionless resource descriptors (each a list),
#'   as returned/accumulated from \code{\link{writeParquet}}. \code{NULL} entries
#'   are removed.
#' @param path Character(1) directory to write \code{datapackage.json} into;
#'   created recursively if it does not exist.
#' @param main_exp_name Optional character(1) naming the main experiment (used by
#'   the \code{single_cell_experiment} reader). Omitted from the manifest when
#'   \code{NULL}.
#' @param annotations Optional list of non-relational metadata elements (as
#'   produced during metadata serialization). Omitted when \code{NULL}.
#' @param descriptor Optional named list of top-level Frictionless Data Package
#'   properties to record: \code{name} (lower case letters, digits and
#'   \code{-_./}), \code{title}, \code{description}, \code{version},
#'   \code{homepage}, \code{created}, \code{id}, \code{image} (strings),
#'   \code{keywords} (a character vector), and \code{licenses},
#'   \code{contributors} and \code{sources} (lists of lists). Any other name is
#'   an error. These properties describe the package, and are not read back into
#'   an object.
#'
#' @details
#' \strong{Stamps.} For each resource whose \code{format} is \code{"parquet"}
#' and whose files are in \code{path}, the manifest records \code{parts}, the
#' number of Parquet files of the resource (see
#' \code{\link[DuckDBDataFrame]{parquetPartFiles}}), and \code{rows}, their
#' total number of rows from the Parquet footers. They are always computed from
#' the files on disk when the manifest is written, and are never copied from an
#' earlier manifest, so a resource that was appended to or replaced is counted
#' as it is. \code{\link{readParquet}} compares \code{parts} with the files that
#' it finds, and \code{\link{checkParquet}} compares both. A resource whose
#' directory holds a \code{_INCOMPLETE} marker, or no Parquet file, is an error,
#' and a resource whose files are not in \code{path} is written without stamps.
#'
#' The manifest also has a \code{writer} block, with the name and version of
#' this package and the \code{format_revision} of the profile that the package
#' follows (see the profile for what each revision adds).
#'
#' @return Invisibly, the assembled package list that was written.
#'
#' @examples
#' # Assemble a manifest from a hand-built resource descriptor.
#' tf <- tempfile()
#' resources <- list(list(
#'     name = "features", path = "features",
#'     dimension = "feature", layout = "data_frame",
#'     format = "parquet",
#'     mediatype = "application/vnd.apache.parquet",
#'     schema = list(fields = list(list(name = "id", type = "integer")))))
#' writeDatapackage("summarized_experiment", resources, tf)
#' cat(readLines(file.path(tf, "datapackage.json")), sep = "\n")
#'
#' @seealso \code{\link{writeParquet}} for writing resources,
#'   \code{\link{writeStreamingResource}} for streaming a flat resource from a
#'   block-producing callback when accumulating descriptors piecemeal, and
#'   \code{\link{readParquet}} for reading a written package (the
#'   \code{DuckDBMatrix}/\code{DuckDBArray}/\code{DuckDBTable} constructors attach
#'   an existing coord-array in place).
#'
#' @author Patrick Aboyoun
#'
#' @importFrom jsonlite write_json
#' @importFrom S4Vectors isSingleString
#' @export
writeDatapackage <-
function(model, resources, path, main_exp_name = NULL, annotations = NULL,
         descriptor = NULL)
{
    if (!isSingleString(model))
        stop("'model' must be a single non-NA string")
    if (!isSingleString(path))
        stop("'path' must be a single non-NA string")
    if (!is.list(resources))
        stop("'resources' must be a list of Frictionless resource descriptors")
    if (!is.null(main_exp_name) && !isSingleString(main_exp_name))
        stop("'main_exp_name' must be NULL or a single string")

    # Drop NULL descriptors (append/streaming parts return NULL).
    resources <- Filter(Negate(is.null), resources)

    # Fail fast at the write seam every producer funnels through, rather than
    # deferring a malformed manifest to a read-time error. Each resource must be
    # a named descriptor with a non-empty `name` and `path`, and names must be
    # unique (the reader indexes resources by `name`).
    for (i in seq_along(resources)) {
        r <- resources[[i]]
        if (!is.list(r) || !isSingleString(r[["name"]]) ||
            !isSingleString(r[["path"]])) {
            stop("resources[[", i, "]] must be a list with single-string ",
                 "'name' and 'path' fields")
        }
    }
    nms <- vapply(resources, `[[`, character(1L), "name")
    dup <- unique(nms[duplicated(nms)])
    if (length(dup)) {
        stop("resource 'name' must be unique; duplicated: ",
             paste(dup, collapse = ", "))
    }

    descriptor <- .checkDescriptor(descriptor)

    resources <- lapply(resources, .stampResource, path = path)

    package <- list(model = model, resources = resources)
    if (!is.null(main_exp_name))
        package[["main_exp_name"]] <- main_exp_name
    if (!is.null(annotations))
        package[["annotations"]] <- annotations

    # Declare the Frictionless profile as the leading key, and who wrote it.
    package <- c(list("$schema" = .BIOCDUCKDB_PROFILE, writer = .packageWriter()),
                 descriptor, package)

    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    manifest <- file.path(path, "datapackage.json")
    tmp <- tempfile(pattern = ".datapackage-", tmpdir = path, fileext = ".json")
    on.exit(unlink(tmp), add = TRUE)
    write_json(package, path = tmp, auto_unbox = TRUE, pretty = TRUE)
    if (!file.rename(tmp, manifest)) {
        stop("could not write '", manifest, "'", call. = FALSE)
    }

    invisible(package)
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### What a package says about who wrote it and what it holds
###

.INCOMPLETE <- "_INCOMPLETE"

.incompleteMarkers <- function(full, nested_only = FALSE) {
    if (!dir.exists(full)) return(character())
    top <- list.files(full, all.files = TRUE, no.. = TRUE, include.dirs = TRUE)
    found <- if (!nested_only && .INCOMPLETE %in% top) .INCOMPLETE else character()
    if (any(dir.exists(file.path(full, top)))) {
        deep <- list.files(full, pattern = paste0("^", .INCOMPLETE, "$"),
                           all.files = TRUE, recursive = TRUE)
        found <- c(found, setdiff(deep, .INCOMPLETE))
    }
    sort(found, method = "radix")
}

.markerText <- function(markers) {
    paste0(paste(sprintf("'%s'", head(markers, 3L)), collapse = ", "),
           if (length(markers) > 3L) sprintf(" and %d more", length(markers) - 3L))
}

.FORMAT_REVISION <- 2L

#' @importFrom utils packageVersion
.packageWriter <- function() {
    list(name = "BiocDuckDB",
         version = as.character(packageVersion("BiocDuckDB")),
         format_revision = .FORMAT_REVISION)
}

#' @importFrom DuckDBDataFrame resourceStamps
.stampResource <- function(resource, path) {
    resource[["parts"]] <- NULL
    resource[["rows"]] <- NULL
    resource[["n_rows"]] <- NULL
    if (!identical(resource[["format"]], "parquet")) {
        return(resource)
    }
    full <- file.path(path, resource[["path"]])
    if (!file.exists(full)) {
        return(resource)
    }
    markers <- .incompleteMarkers(full)
    if (length(markers)) {
        stop("resource '", resource[["name"]], "' (", resource[["path"]], ") is marked ",
             "incomplete: ", .markerText(markers), " ", if (length(markers) == 1L) "is" else "are",
             " present in it, so it was still being ",
             "written. Finish the write, or delete the marker if it completed.",
             call. = FALSE)
    }
    st <- resourceStamps(full)
    if (st[["parts"]] == 0L) {
        stop("resource '", resource[["name"]], "' (", resource[["path"]], ") has no ",
             "Parquet files to record", call. = FALSE)
    }
    resource[["parts"]] <- st[["parts"]]
    resource[["rows"]] <- st[["rows"]]
    resource
}

.DESCRIPTOR_STRINGS <- c("name", "title", "description", "version", "homepage",
                         "created", "id", "image")
.DESCRIPTOR_LISTS <- c("licenses", "contributors", "sources")
.DESCRIPTOR_FIELDS <- c(.DESCRIPTOR_STRINGS, "keywords", .DESCRIPTOR_LISTS)

#' @importFrom S4Vectors isSingleString
.checkDescriptor <- function(descriptor) {
    if (is.null(descriptor) || !length(descriptor)) {
        return(list())
    }
    if (!is.list(descriptor) || is.null(names(descriptor)) || anyNA(names(descriptor)) ||
        any(!nzchar(names(descriptor))) || anyDuplicated(names(descriptor))) {
        stop("'descriptor' must be NULL or a list with a name for each of its elements, ",
             "each of them once", call. = FALSE)
    }
    bad <- setdiff(names(descriptor), .DESCRIPTOR_FIELDS)
    if (length(bad)) {
        stop("'descriptor' has properties that are not recorded: ",
             paste(sprintf("'%s'", bad), collapse = ", "), ". The properties are ",
             paste(sprintf("'%s'", .DESCRIPTOR_FIELDS), collapse = ", "), call. = FALSE)
    }
    for (nm in names(descriptor)) {
        v <- descriptor[[nm]]
        if (nm %in% .DESCRIPTOR_STRINGS && !isSingleString(v)) {
            stop("'descriptor$", nm, "' must be a single string", call. = FALSE)
        } else if (nm == "keywords" && !(is.character(v) && !anyNA(v))) {
            stop("'descriptor$keywords' must be a character vector", call. = FALSE)
        } else if (nm %in% .DESCRIPTOR_LISTS &&
                   !(is.list(v) && all(vapply(v, is.list, NA)))) {
            stop("'descriptor$", nm, "' must be a list of lists", call. = FALSE)
        }
    }
    if ("name" %in% names(descriptor) &&
        !grepl("^[-a-z0-9._/]+$", descriptor[["name"]])) {
        stop("'descriptor$name' must have only lower case letters, digits and ",
             "'-', '_', '.' and '/'", call. = FALSE)
    }
    descriptor
}

.PACKAGE_ENTRIES <- c("model", "resources", "main_exp_name", "descriptor")

.checkPackageArg <- function(package) {
    if (!is.list(package)) {
        stop("'package' must be a list", call. = FALSE)
    }
    bad <- setdiff(names(package), .PACKAGE_ENTRIES)
    if (length(bad) || (length(package) && is.null(names(package)))) {
        stop("'package' has entries that are not used: ",
             paste(sprintf("'%s'", bad), collapse = ", "), ". The entries are ",
             paste(sprintf("'%s'", .PACKAGE_ENTRIES), collapse = ", "), call. = FALSE)
    }
    invisible(package)
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Atomic package writes
###
### A package is written into a directory of its own beside the target, and
### moved into place when every resource and the manifest are written. A write
### that fails, or is interrupted, leaves the target as it was, and never a
### package that has some of its resources. An existing package is replaced only
### when 'overwrite = TRUE', and only a directory that is a package of this
### format, whose entries are all in its manifest, is replaced.
###

.atomicState <- new.env(parent = emptyenv())
.atomicState$active <- FALSE

.isRemoteTarget <- function(path) {
    grepl("^[A-Za-z][A-Za-z0-9+.-]*://", path)
}

#' @importFrom jsonlite read_json
.whyNotReplaceable <- function(path) {
    manifest <- file.path(path, "datapackage.json")
    if (!file.exists(manifest))
        return("it has no datapackage.json, so it is not a package")
    dp <- tryCatch(read_json(manifest, simplifyVector = TRUE, simplifyDataFrame = FALSE,
                             simplifyMatrix = FALSE),
                   error = function(e) NULL)
    if (is.null(dp) || !is.list(dp))
        return("its datapackage.json cannot be read")
    listed <- vapply(dp[["resources"]] %||% list(), function(r) {
        strsplit(as.character(r[["path"]]), "[/\\\\]")[[1L]][1L]
    }, character(1L))
    entries <- list.files(path, all.files = TRUE, no.. = TRUE)
    unknown <- setdiff(entries, c("datapackage.json", .INCOMPLETE, listed))
    if (length(unknown))
        return(paste0("it has entries that its manifest does not list: ",
                      paste(sprintf("'%s'", head(unknown, 5L)), collapse = ", "),
                      if (length(unknown) > 5L) ", ..."))
    NULL
}

#' @importFrom dbplyr sql_render
.readsFrom <- function(x) {
    found <- character()
    nodes <- 0L
    walk <- function(o, depth) {
        nodes <<- nodes + 1L
        if (nodes > 20000L || depth > 12L) return(invisible(NULL))
        if (inherits(o, "tbl_lazy")) {
            sql <- tryCatch(as.character(sql_render(o)), error = function(e) "")
            found <<- c(found, .quotedPaths(sql))
        } else if (isS4(o)) {
            for (nm in slotNames(o)) {
                walk(tryCatch(slot(o, nm), error = function(e) NULL), depth + 1L)
            }
        } else if (is.list(o)) {
            for (el in o) walk(el, depth + 1L)
        }
        invisible(NULL)
    }
    walk(x, 0L)
    unique(found)
}

.quotedPaths <- function(sql) {
    if (!length(sql) || !nzchar(sql[1L])) return(character())
    pattern <- "read_parquet\\(\\s*(\\[\\s*(?:'(?:[^']|'')*'\\s*,?\\s*)+\\]|'(?:[^']|'')*')"
    calls <- regmatches(sql, gregexpr(pattern, sql, perl = TRUE))[[1L]]
    literals <- unlist(lapply(calls, function(cl)
        regmatches(cl, gregexpr("'(?:[^']|'')*'", cl, perl = TRUE))[[1L]]))
    if (!length(literals)) return(character())
    literals <- gsub("''", "'", substr(literals, 2L, nchar(literals) - 1L), fixed = TRUE)
    literals <- sub("[*].*$", "", literals)
    gsub("\\[(.)\\]", "\\1", literals)
}

.isUnder <- function(p, root) {
    p <- normalizePath(p, winslash = "/", mustWork = FALSE)
    identical(p, root) || startsWith(p, paste0(sub("/$", "", root), "/"))
}

.checkNotReadFrom <- function(x, path) {
    if (is.null(x)) return(invisible(NULL))
    root <- normalizePath(path, winslash = "/", mustWork = FALSE)
    hit <- Find(function(p) .isUnder(p, root), .readsFrom(x))
    if (!is.null(hit)) {
        .stopSuite("biocduckdb_overwrite_error",
                   "'", path, "' is not replaced because the object being written reads ",
                   "from it (it reads '", hit, "'). Replacing the files would change or ",
                   "lose the values of the object. Write to a new path, then rename it ",
                   "when the write is done.")
    }
    invisible(NULL)
}

.writePackage <- function(path, overwrite, write, x = NULL) {
    if (!isTRUE(overwrite) && !isFALSE(overwrite))
        stop("'overwrite' must be TRUE or FALSE", call. = FALSE)
    if (.atomicState$active || !is.character(path) || length(path) != 1L ||
        is.na(path) || .isRemoteTarget(path))
        return(write(path))

    existing <- file.exists(path)
    if (existing && !dir.exists(path))
        stop("'", path, "' exists and is not a directory", call. = FALSE)
    nonempty <- existing && length(list.files(path, all.files = TRUE, no.. = TRUE)) > 0L
    if (nonempty) {
        if (!overwrite)
            stop("'", path, "' already exists and is not empty. Write to another ",
                 "path, or use overwrite = TRUE to replace it, which is done only ",
                 "for a package that writeParquet() wrote.", call. = FALSE)
        why <- .whyNotReplaceable(path)
        if (!is.null(why))
            stop("'", path, "' is not replaced because ", why, ".", call. = FALSE)
        .checkNotReadFrom(x, path)
    }

    parent <- dirname(path)
    dir.create(parent, recursive = TRUE, showWarnings = FALSE)
    stage <- tempfile(pattern = paste0(".", basename(path), ".writing-"), tmpdir = parent)
    done <- FALSE
    on.exit(if (!done) unlink(stage, recursive = TRUE), add = TRUE)

    .atomicState$active <- TRUE
    on.exit(.atomicState$active <- FALSE, add = TRUE)
    res <- write(stage)
    .atomicState$active <- FALSE

    if (!file.exists(file.path(stage, "datapackage.json")))
        stop("the package was not written: no datapackage.json in '", stage, "'",
             call. = FALSE)

    aside <- NULL
    if (existing) {
        .checkNotReadFrom(x, path)   # the write can take long: look again before the swap
        aside <- tempfile(pattern = paste0(".", basename(path), ".old-"), tmpdir = parent)
        if (!file.rename(path, aside))
            stop("could not move '", path, "' aside; it is unchanged, and the new ",
                 "package is not written", call. = FALSE)
    }
    if (!file.rename(stage, path)) {
        if (!is.null(aside) && !file.rename(aside, path))
            stop("could not move the new package into '", path, "', and the old ",
                 "one could not be put back: it is at '", aside, "'", call. = FALSE)
        stop("could not move the new package into '", path, "'; ",
             if (existing) "the old one is back in place" else "nothing was written",
             call. = FALSE)
    }
    done <- TRUE
    if (!is.null(aside))
        unlink(aside, recursive = TRUE)
    res
}
