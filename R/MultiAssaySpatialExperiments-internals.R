### =========================================================================
### MultiAssaySpatialExperiments-internals.R — MASE spatial helpers and I/O
### -------------------------------------------------------------------------

replaceSlots <- BiocGenerics:::replaceSlots

.requireDuckDBSpatial <- function(feature) {
    if (!requireNamespace("DuckDBSpatial", quietly = TRUE)) {
        stop("DuckDBSpatial required for ", feature,
             "; install with BiocManager::install('DuckDBSpatial')")
    }
}

## Capture MASE in-memory methods before BiocDuckDB overrides them.
.captureMASEMethod <- function(generic, signature = "MultiAssaySpatialExperiment") {
    if (methods::existsMethod(generic, signature))
        methods::getMethod(generic, signature)
    else
        NULL
}

.maseHasLazyLayers <- function(mase) {
    pts <- MultiAssaySpatialExperiment::spatialPoints(mase)
    shps <- MultiAssaySpatialExperiment::spatialShapes(mase)
    spmap <- MultiAssaySpatialExperiment::spatialMap(mase)
    any(vapply(as.list(pts), .isLazySpatialLayer, logical(1L))) ||
        any(vapply(as.list(shps), .isLazySpatialLayer, logical(1L))) ||
        (!is.null(spmap) && .isLazySpatialLayer(spmap))
}

.isLazySpatialLayer <- function(x) {
    inherits(x, "DuckDBDataFrame")
}

.propagateSpatialSubset <- function(mase, retained_by_region) {
    spmap <- MultiAssaySpatialExperiment::spatialMap(mase)
    if (is.null(spmap) || nrow(spmap) == 0L)
        return(mase)
    reg <- as.character(spmap[["region"]])
    inst <- spmap[["instance_id"]]
    keep_sp <- logical(length(reg))
    for (r in unique(reg[!is.na(reg)])) {
        kept <- retained_by_region[[r]]
        if (!is.null(kept)) {
            w <- which(reg == r)
            keep_sp[w] <- inst[w] %in% kept
        }
    }
    spmap <- spmap[keep_sp, , drop = FALSE]
    if (nrow(spmap) == 0L)
        return(mase)
    j_list <- split(spmap[["colname"]], spmap[["assay"]])
    exps <- MultiAssayExperiment::experiments(mase)
    assay_nms <- names(exps)
    j_list_full <- lapply(assay_nms, function(a) {
        if (a %in% names(j_list)) j_list[[a]] else colnames(exps[[a]])
    })
    names(j_list_full) <- assay_nms
    MultiAssayExperiment::subsetByColumn(mase, j_list_full)
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Raster path references and COO labels
### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

.isAbsoluteRasterPath <- function(p) {
    grepl("^(/|[A-Za-z]:[/\\\\])", p) && !grepl("^[A-Za-z][A-Za-z0-9+.-]*://", p)
}

.isZarrStore <- function(p) {
    dir.exists(p) && any(file.exists(file.path(p, c(".zgroup", ".zarray", "zarr.json"))))
}

.rasterReference <- function(path, p, resource, what, allow_absolute = FALSE) {
    if (!(is.character(p) && length(p) == 1L && !is.na(p) && nzchar(p)))
        .resourceError(resource, "its metadata.json has a '", what, "' that is not a path")
    if (allow_absolute && .isAbsoluteRasterPath(p)) {
        if (grepl("[[:cntrl:]]", p))
            .resourceError(resource, "the path in '", what, "' has a control character")
        return(p)
    }
    tryCatch(.checkResourcePath(p), biocduckdb_manifest_error = function(e)
        .resourceError(resource, "its metadata.json has a '", what, "' that is not a path ",
                       "inside the directory of the raster (", conditionMessage(e), ")"))
    file.path(path, p)
}

.hasReference <- function(x) !is.null(x) && !(length(x) == 1L && is.na(x))

#' @importFrom jsonlite write_json
.readParquetRasterRef <- function(path, resource, ...) {
    meta_path <- file.path(path, "metadata.json")
    if (!file.exists(meta_path))
        return(list(path = path, resource = resource))
    info <- file.info(meta_path, extra_cols = FALSE)
    if (isTRUE(info[["isdir"]]) || is.na(info[["size"]]) || info[["size"]] == 0)
        .resourceError(resource, "'metadata.json' is empty, or is not a regular file")
    text <- readChar(meta_path, info[["size"]], useBytes = TRUE)
    Encoding(text) <- "UTF-8"
    meta <- .parseManifest(text, meta_path)
    nm <- meta[["name"]] %||% basename(path)
    zp <- meta[["zarr_path"]]
    if (.hasReference(zp)) {
        zp <- .rasterReference(path, zp, resource, "zarr_path", allow_absolute = TRUE)
        if (!requireNamespace("ZarrArray", quietly = TRUE) || !.isZarrStore(zp)) {
            warning("raster '", nm, "' is left out: its Zarr store ", zp,
                    if (.isZarrStore(zp)) " needs the ZarrArray package"
                    else if (file.exists(zp)) " is not a Zarr store"
                    else " does not exist", call. = FALSE)
            return(NULL)
        }
        return(ZarrArray::ZarrArray(zp))
    }
    fp <- meta[["file_path"]]
    if (.hasReference(fp)) {
        fp <- .rasterReference(path, fp, resource, "file_path")
        if (!requireNamespace("SpatialExperiment", quietly = TRUE) ||
                !file.exists(fp)) {
            warning("raster '", nm, "' is left out: its image file ", fp,
                    " does not exist", call. = FALSE)
            return(NULL)
        }
        return(SpatialExperiment::SpatialImage(fp))
    }
    warning("raster '", nm, "' is left out: it records no file or Zarr store",
            call. = FALSE)
    NULL
}

.writeRasterRef <- function(x, path, name, type = c("image", "label")) {
    type <- match.arg(type)
    meta <- list(name = name, type = type)
    if (requireNamespace("SpatialExperiment", quietly = TRUE) &&
            is(x, "StoredSpatialImage")) {
        src <- SpatialExperiment::imgSource(x)
        if (!length(src) || !file.exists(src[[1L]]))
            stop(type, " '", name, "' refers to an image file that does not ",
                 "exist: ", if (length(src)) src[[1L]] else "<none>",
                 call. = FALSE)
        dir.create(path, recursive = TRUE, showWarnings = FALSE)
        dest <- file.path(path, basename(src[[1L]]))
        if (!file.exists(dest))
            file.copy(src[[1L]], dest)
        meta[["file_path"]] <- basename(dest)
    } else if (is(x, "ZarrArray")) {
        zp <- DelayedArray::path(x)
        if (!length(zp) || !nzchar(zp[[1L]]))
            stop(type, " '", name, "' is a ZarrArray with no store path",
                 call. = FALSE)
        dir.create(path, recursive = TRUE, showWarnings = FALSE)
        meta[["zarr_path"]] <- normalizePath(zp[[1L]], mustWork = FALSE)
        meta[["dim"]] <- dim(x)
    } else {
        stop(type, " '", name, "' is ", paste(class(x)[1L], "in memory"),
             ", which has no file or store to refer to. Save it as an image ",
             "file (a StoredSpatialImage) or as a Zarr store (a ZarrArray), ",
             "or use a matrix for a label, which is stored as coordinates.",
             call. = FALSE)
    }
    write_json(meta, file.path(path, "metadata.json"),
               auto_unbox = TRUE, pretty = TRUE)
    invisible(meta)
}
