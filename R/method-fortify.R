#' Fortify epiSeeker S4 and result objects into ggplot2-ready data.frames
#'
#' Implements the shared `YuLab` visualization contract
#' (`S4 object -> fortify() -> data.frame -> ggplot`) across `regionAnno`
#' (`csAnno`), `regionAnnoList` (`csAnnoList`), `loopAnno`, `baseModData`
#' (`bmData`), and `peakOverlapResult`.
#'
#' @name fortify-epiSeeker
#' @param model An `epiSeeker` object (`regionAnno`/`csAnno`,
#'   `regionAnnoList`/`csAnnoList`, `loopAnno`, `baseModData`/`bmData`, or
#'   `peakOverlapResult`).
#' @param data Unused (retained for `ggplot2::fortify` generic compatibility).
#' @param type For `regionAnno` / `regionAnnoList`, `"region"` (one row per
#'   annotated genomic interval with a normalized `Feature` column) or `"stat"`
#'   (summarized feature percentages). For `loopAnno`, `"loop"` (one row per
#'   annotated chromatin loop) or `"stat"` (loop-class summary).
#' @param ... Additional arguments passed to `as.data.frame()`.
#' @return A plain `data.frame` ready for `ggplot2`.
#' @importFrom ggplot2 fortify
#' @export
#' @examples
#' data(peakAnno)
#' head(fortify(peakAnno))
#' head(fortify(peakAnno, type = "stat"))
ggplot2::fortify

.normalize_anno_feature <- function(anno_col) {
    f <- as.character(anno_col)
    f <- sub(" \\(.*$", "", f)
    f
}

#' @rdname fortify-epiSeeker
#' @exportS3Method ggplot2::fortify csAnno
fortify.csAnno <- function(model, data, type = c("region", "stat"), ...) {
    type <- match.arg(type)
    if (type == "stat") {
        return(getAnnoStat(model))
    }
    df <- as.data.frame(model, ...)
    if ("annotation" %in% names(df) && !"Feature" %in% names(df)) {
        df$Feature <- .normalize_anno_feature(df$annotation)
    }
    df
}

#' @rdname fortify-epiSeeker
#' @exportS3Method ggplot2::fortify csAnnoList
fortify.csAnnoList <- function(model, data, type = c("region", "stat"), ...) {
    type <- match.arg(type)
    nms <- names(model)
    if (type == "stat") {
        stats_list <- lapply(seq_along(model), function(i) {
            st <- getAnnoStat(model[[i]])
            if (nrow(st) > 0L) {
                cbind(.id = rep(nms[i], nrow(st)), st, stringsAsFactors = FALSE)
            } else {
                cbind(.id = character(0), st, stringsAsFactors = FALSE)
            }
        })
        return(do.call(rbind, stats_list))
    }
    df <- as.data.frame(model, ...)
    if ("annotation" %in% names(df) && !"Feature" %in% names(df)) {
        df$Feature <- .normalize_anno_feature(df$annotation)
    }
    df
}

#' @rdname fortify-epiSeeker
#' @exportS3Method ggplot2::fortify loopAnno
fortify.loopAnno <- function(model, data, type = c("loop", "stat"), ...) {
    type <- match.arg(type)
    if (type == "stat") {
        return(model@loopStat)
    }
    as.data.frame(model, ...)
}

#' @rdname fortify-epiSeeker
#' @exportS3Method ggplot2::fortify bmData
fortify.bmData <- function(model, data, ...) {
    rr <- SummarizedExperiment::rowRanges(model)
    aNames <- SummarizedExperiment::assayNames(model)
    sNames <- colnames(model)
    if (is.null(sNames)) sNames <- rownames(SummarizedExperiment::colData(model))
    n_sites <- length(rr)
    if (n_sites == 0L || length(sNames) == 0L) {
        out <- data.frame(
            seqnames = character(0),
            pos = integer(0),
            strand = character(0),
            sample = character(0),
            stringsAsFactors = FALSE
        )
        for (an in aNames) out[[an]] <- numeric(0)
        return(out)
    }
    base_chr <- as.character(GenomicRanges::seqnames(rr))
    base_pos <- GenomicRanges::start(rr)
    base_str <- as.character(GenomicRanges::strand(rr))
    rows <- lapply(seq_along(sNames), function(i) {
        d <- data.frame(
            seqnames = base_chr,
            pos = base_pos,
            strand = base_str,
            sample = rep(sNames[i], n_sites),
            stringsAsFactors = FALSE
        )
        for (an in aNames) {
            mat <- SummarizedExperiment::assay(model, an, withDimnames = FALSE)
            d[[an]] <- as.vector(mat[, i])
        }
        d
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}

#' @rdname fortify-epiSeeker
#' @exportS3Method ggplot2::fortify peakOverlapResult
fortify.peakOverlapResult <- function(model, data, ...) {
    as.data.frame(model, ...)
}
