#' Check a Parquet Package Without Reading It Into Memory
#'
#' @description
#' Checks a package that \code{\link{writeParquet}} wrote, and reports what it
#' finds. It never raises an error for a problem of the package: every problem
#' is a row of the result. It reads the manifest, lists the files of each
#' resource and reads the footers of the Parquet files, which is metadata and
#' not data.
#'
#' @param path A character string, the directory of the package.
#' @param deep Logical. If \code{TRUE}, also reads the key column of the
#' \code{features} and \code{samples} tables to check that its values are the
#' integers 1 to n, each once, as \code{\link{readParquet}} does when it reads
#' the package, and the index columns of each array to check that no coordinate
#' is held twice. \code{FALSE} does not read any column.
#'
#' @details
#' The checks, and the \code{check} that names each:
#' \describe{
#'   \item{\code{manifest}}{\code{datapackage.json} can be read and is the shape
#'     that the readers walk, and it does not contradict itself: a
#'     \code{primaryKey} names a field of its resource, a foreign key names a
#'     resource that is in the package, and the lists of fields, keys and sort
#'     orders are lists of the right kind. \code{\link{readParquet}} refuses the
#'     same package with the same message.}
#'   \item{\code{incomplete}}{No \code{_INCOMPLETE} marker, in the package or in
#'     a resource: a write that was not finished.}
#'   \item{\code{unlisted}}{Every entry at the top of the directory is the
#'     manifest or a resource that the manifest lists.}
#'   \item{\code{revision}}{The \code{writer} block, and whether this package
#'     knows the \code{format_revision} that the package follows.}
#'   \item{\code{model}, \code{profile}}{The \code{model} is one that
#'     \code{\link{readParquet}} builds an object for (information when it is
#'     not: a model of one's own is read as a list of its resources, as does a
#'     misspelt one), and \code{$schema} names version 2 of the Data Package
#'     profile (a warning when it does not).}
#'   \item{\code{links}}{A resource directory is not a link that leads outside
#'     the package.}
#'   \item{\code{missing}}{Every resource that the manifest lists is in the
#'     package.}
#'   \item{\code{parts}, \code{rows}}{The number of Parquet files of a resource
#'     (see \code{\link[DuckDBDataFrame]{parquetPartFiles}}) and the number of
#'     their rows, from their footers, are what the manifest recorded when the
#'     package was written. A difference means that the package changed
#'     afterwards.}
#'   \item{\code{unreadable}}{A part that is not a Parquet file.}
#'   \item{\code{stamps}}{A resource that has no \code{parts} and \code{rows}:
#'     for a package written before revision 2 of the profile this is
#'     information, and for a package that says it follows revision 2 or later
#'     the stamps were removed, which is an error.}
#'   \item{\code{columns}}{The columns of a table are those that the manifest
#'     lists.}
#'   \item{\code{keys}}{With \code{deep = TRUE}, the keys of the \code{features}
#'     and \code{samples} tables.}
#'   \item{\code{fill}}{The \code{fillValue} of an array (an assay), when it has
#'     one, is a single value of the type of the values and is their zero, the
#'     only fill that \code{\link{readParquet}} reads.}
#'   \item{\code{duplicates}}{With \code{deep = TRUE}, no coordinate of an array
#'     (an assay) is held twice. Reads the index columns of the array.}
#' }
#' A nested experiment is checked as a package of its own, and its resources are
#' named \code{<experiment>/<resource>}. A package on a remote path
#' (\code{s3://}, \code{https://}) is not checked beyond its manifest.
#'
#' @return
#' An object of class \code{"checkParquet"}, a list with \code{path},
#' \code{ok} (\code{TRUE} when no problem has the level \code{"error"}) and
#' \code{problems}, a data frame with the columns \code{resource} (or \code{NA}
#' for the package), \code{level} (\code{"error"}, \code{"warning"} or
#' \code{"info"}), \code{check} and \code{message}.
#'
#' @author Patrick Aboyoun
#'
#' @seealso
#' \code{\link{readParquet}}, which checks the number of parts when it reads
#' (see \code{options(BiocDuckDB.check_stamps)}), and
#' \code{\link{writeDatapackage}}, which records them.
#'
#' @examples
#' se <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(counts = matrix(rpois(60, 5), 6, 10)))
#' tmpdir <- tempfile()
#' writeParquet(se, tmpdir)
#' checkParquet(tmpdir)
#'
#' # a file that was copied into a resource changes what the package holds
#' file.copy(file.path(tmpdir, "assay_counts", "part-0.parquet"),
#'           file.path(tmpdir, "assay_counts", "part-0-copy.parquet"))
#' checkParquet(tmpdir)
#' unlink(tmpdir, recursive = TRUE)
#'
#' @include readParquet.R
#' @include writeDatapackage.R
#'
#' @export
#' @importFrom S4Vectors isSingleString
checkParquet <- function(path, deep = FALSE) {
    if (!isSingleString(path))
        stop("'path' must be a single non-NA string")
    if (!isTRUE(deep) && !isFALSE(deep))
        stop("'deep' must be TRUE or FALSE")
    problems <- .checkPackage(path, deep = deep)
    problems <- if (length(problems)) {
        do.call(rbind,
                lapply(problems, as.data.frame, stringsAsFactors = FALSE))
    } else {
        data.frame(resource = character(), level = character(),
                   check = character(), message = character(),
                   stringsAsFactors = FALSE)
    }
    structure(list(path = path, ok = !any(problems[["level"]] == "error"),
                   problems = problems),
              class = "checkParquet")
}

#' @export
print.checkParquet <- function(x, ...) {
    p <- x[["problems"]]
    cat("Parquet package '", x[["path"]], "': ",
        if (x[["ok"]]) "no errors" else "errors found", "\n", sep = "")
    if (nrow(p)) {
        for (i in seq_len(nrow(p))) {
            cat(sprintf("  %-7s %-10s %s%s\n", p[["level"]][i], p[["check"]][i],
                        if (is.na(p[["resource"]][i])) "" else paste0("[", p[["resource"]][i], "] "),
                        p[["message"]][i]))
        }
    }
    invisible(x)
}

.problem <- function(resource, level, check, message) {
    list(resource = if (is.null(resource)) NA_character_ else resource,
         level = level, check = check, message = message)
}

# Everything that 'expr' signals, as problems, and nothing raised: an error is a
# problem of level "error", and a warning one of level "warning".
.conditionsOf <- function(expr, resource, check) {
    out <- list()
    withCallingHandlers(
        tryCatch({
            expr
        }, error = function(e) {
            out[[length(out) + 1L]] <<- .problem(resource, "error", check, conditionMessage(e))
        }),
        warning = function(w) {
            out[[length(out) + 1L]] <<- .problem(resource, "warning", check, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    out
}

#' @importFrom DuckDBDataFrame parquetPartFiles resourceStamps
.checkPackage <- function(path, deep) {
    out <- list()
    add <- function(...) out[[length(out) + 1L]] <<- .problem(...)

    if (.isRemoteTarget(path)) {
        pkg <- tryCatch(.readDatapackage(path), error = function(e) e)
        if (inherits(pkg, "error")) {
            return(list(.problem(NULL, "error", "manifest", conditionMessage(pkg))))
        }
        return(list(.problem(NULL, "info", "remote",
                             "a remote package is checked for its manifest only")))
    }
    if (!dir.exists(path)) {
        return(list(.problem(NULL, "error", "manifest",
                             paste0("'", path, "' is not a directory"))))
    }

    package <- tryCatch({
        pkg <- .readDatapackage(path)
        .validateDatapackage(pkg)
        pkg
    }, error = function(e) e)
    if (inherits(package, "error")) {
        return(list(.problem(NULL, "error", "manifest", conditionMessage(package))))
    }

    if (file.exists(file.path(path, .INCOMPLETE))) {
        add(NULL, "error", "incomplete",
            paste0("'", .INCOMPLETE, "' is in the package, so a write of it was not finished"))
    }
    resources <- package[["resources"]] %||% list()
    listed <- vapply(resources, function(r) strsplit(as.character(r[["path"]]), "[/\\\\]")[[1L]][1L],
                     character(1L))
    unknown <- setdiff(list.files(path, all.files = TRUE, no.. = TRUE),
                       c("datapackage.json", .INCOMPLETE, listed))
    if (length(unknown)) {
        add(NULL, "warning", "unlisted",
            paste0("entries that the manifest does not list: ",
                   paste(sprintf("'%s'", head(unknown, 5L)), collapse = ", "),
                   if (length(unknown) > 5L) ", ..."))
    }

    revision <- .revisionStatus(package)[["revision"]]
    out <- c(out, .manifestProblems(package))

    previous <- .readState[["writer"]]
    .readState[["writer"]] <- package[["writer"]]
    on.exit(.readState[["writer"]] <- previous, add = TRUE)

    for (res in resources) {
        out <- c(out, .checkResource(path, res, revision, deep))
    }
    out
}

.checkResource <- function(path, res, revision, deep) {
    out <- list()
    name <- res[["name"]]
    add <- function(...) out[[length(out) + 1L]] <<- .problem(name, ...)
    full <- file.path(path, res[["path"]])

    inside <- tryCatch(.checkInsidePackage(path, full, res[["path"]]), error = function(e) e)
    if (inherits(inside, "error")) {
        add("error", "links", conditionMessage(inside))
        return(out)
    }
    if (identical(res[["layout"]], "nested_experiment")) {
        if (!dir.exists(full)) {
            add("error", "missing", paste0("'", res[["path"]], "' is not in the package"))
            return(out)
        }
        inner <- .checkPackage(full, deep)
        for (p in inner) {
            p[["resource"]] <- if (is.na(p[["resource"]])) name else paste0(name, "/", p[["resource"]])
            out[[length(out) + 1L]] <- p
        }
        return(out)
    }
    if (!identical(res[["format"]], "parquet")) {
        return(out)
    }
    if (!file.exists(full)) {
        add("error", "missing", paste0("'", res[["path"]], "' is not in the package"))
        return(out)
    }
    if (dir.exists(full) && file.exists(file.path(full, .INCOMPLETE))) {
        add("error", "incomplete",
            paste0("'", .INCOMPLETE, "' is in the resource, so a write of it was not finished"))
    }

    found <- parquetPartFiles(full)
    stamped_parts <- res[["parts"]]
    stamped_rows <- res[["rows"]]
    if (is.null(stamped_parts) && is.null(stamped_rows)) {
        if (!is.null(revision) && revision >= 2) {
            add("error", "stamps",
                "the manifest follows revision 2 or later but has no parts or rows for the resource, so they were removed")
        } else {
            add("info", "stamps", "no parts or rows were recorded for the resource")
        }
    } else {
        if (!is.null(stamped_parts) && length(found) != stamped_parts) {
            add("error", "parts", .stampMessage(full, res, found, hint = FALSE))
        }
        if (!is.null(stamped_rows)) {
            rows <- tryCatch(resourceStamps(full)[["rows"]], error = function(e) e)
            if (inherits(rows, "error")) {
                add("error", "unreadable", conditionMessage(rows))
            } else if (rows != stamped_rows) {
                add("error", "rows",
                    sprintf("the Parquet files have %s rows and the package was written with %s, so the package changed after it was written",
                            format(rows, scientific = FALSE, big.mark = ","),
                            format(stamped_rows, scientific = FALSE, big.mark = ",")))
            }
        }
    }

    if (isTRUE(res[["layout"]] %in% c("data_frame", "embedding_table", "nested_data_frame"))) {
        out <- c(out, .conditionsOf(.checkSchemaDrift(full, res), name, "columns"))
    }
    if (identical(res[["layout"]], "coord_array")) {
        problem <- .fillProblem(res)
        if (!is.null(problem)) {
            add("error", "fill", problem)
        }
    }
    if (deep && identical(res[["layout"]], "coord_array")) {
        out <- c(out, .conditionsOf(.checkDuplicateCoords(full, res), name, "duplicates"))
    }
    if (deep && name %in% c("features", "samples") && identical(res[["layout"]], "data_frame")) {
        keycol <- .schema_keycols(res[["schema"]])[1L]
        out <- c(out, .conditionsOf(.checkDenseKeys(full, res, keycol), name, "keys"))
    }
    out
}
