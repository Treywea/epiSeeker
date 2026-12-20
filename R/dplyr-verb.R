#' @title Extend filter to Peak (GRanges class object)
#' @method filter GRanges
#' @param .data granges object
#' @param ... additional parameters
#' @param .by Optional grouping variable(s) (column name or variable expression)
#'   specifying which columns to group by when applying filters
#' @param .preserve Logical value indicating whether to preserve the original grouping
#'   structure when .by is specified. If TRUE, group order and identities are maintained
#' @return A filtered GRanges object containing only rows that meet the specified criteria
#' @importFrom dplyr filter
#' @examples
#' peakfile <- system.file("extdata", "sample_peaks.txt", package = "epiSeeker")
#' peak <- readPeakFile(peakfile)
#' dplyr::filter(peak, fold_enrichment > 20)
#' @return grange object
#' @export
filter.GRanges <- function(.data, ..., .by = NULL, .preserve = FALSE) {
    dots <- rlang::quos(...)
    as.data.frame(.data) |>
        dplyr::filter(!!!dots, .by = !!.by, .preserve = .preserve) |>
        droplevels() |>
        GenomicRanges::makeGRangesFromDataFrame(keep.extra.columns = TRUE)
}

#' @title Extend mutate to Peak (GRanges class object)
#' @method mutate GRanges
#' @param .data granges object
#' @param ... additional parameters
#' @param .by Optional grouping variable(s) (column name or variable expression)
#'   specifying which columns to group by for operations
#' @param .keep Character vector specifying which columns to retain. Possible values:
#'   "all" (retain all columns, default), "used" (retain only columns used in calculations),
#'   "unused" (retain only columns not used in calculations), "none" (retain only newly created columns)
#' @param .before Column name or position index specifying where to insert new columns before
#' @param .after Column name or position index specifying where to insert new columns after
#' @return A processed GRanges object containing the added or modified columns
#' @importFrom dplyr mutate
#' @examples
#' peakfile <- system.file("extdata", "sample_peaks.txt", package = "epiSeeker")
#' peak <- readPeakFile(peakfile)
#' dplyr::mutate(peak, score = tags)
#' @export
mutate.GRanges <- function(.data, ..., .by = NULL,
                           .keep = c("all", "used", "unused", "none"),
                           .before = NULL,
                           .after = NULL) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data)

    if (!is.null(.before) && !is.null(.after)) {
        stop("You can't supply both `.before` and `.after`.")
    }

    if (!is.null(.before)) {
        df <- df |>
            dplyr::mutate(!!!dots, .by = !!.by, .keep = .keep, .before = !!.before)
    } else if (!is.null(.after)) {
        df <- df |>
            dplyr::mutate(!!!dots, .by = !!.by, .keep = .keep, .after = !!.after)
    } else {
        df <- df |> dplyr::mutate(!!!dots, .by = !!.by, .keep = .keep)
    }

    df |>
        GenomicRanges::makeGRangesFromDataFrame(keep.extra.columns = TRUE)
}

#' @title Rename columns of a GRanges object
#' @method rename GRanges
#' @param .data A GRanges object.
#' @param ... Rename expressions in the form new_name = old_name.
#' @importFrom rlang quos
#' @importFrom dplyr rename
#' @importFrom GenomicRanges makeGRangesFromDataFrame
#' @examples
#' peakfile <- system.file("extdata", "sample_peaks.txt", package = "epiSeeker")
#' peak <- readPeakFile(peakfile)
#' dplyr::rename(peak, tag = tags)
#' @return A GRanges object with renamed metadata columns.
#' @export
rename.GRanges <- function(.data, ...) {
    dots <- rlang::quos(...)
    new <- as.data.frame(.data) |>
        dplyr::rename(!!!dots) |>
        GenomicRanges::makeGRangesFromDataFrame(keep.extra.columns = TRUE)

    return(new)
}

#' @title Arrange GRanges object
#' @method arrange GRanges
#' @importFrom dplyr arrange
#' @param .data granges object
#' @param ... additional parameters
#' @param .by_group If TRUE, will sort first by grouping variable. Applies to grouped data frames only.
#' @examples
#' peakfile <- system.file("extdata", "sample_peaks.txt", package = "epiSeeker")
#' peak <- readPeakFile(peakfile)
#' dplyr::arrange(peak, seqnames)
#' @return grange object
#' @export
arrange.GRanges <- function(.data, ..., .by_group = FALSE) {
    dots <- rlang::quos(...)
    as.data.frame(.data) |>
        dplyr::arrange(!!!dots, .by_group = .by_group) |>
        GenomicRanges::makeGRangesFromDataFrame(keep.extra.columns = TRUE)
}


#' @title Slice a GRanges object by row position
#' @param .data A `GRanges` object.
#' @param ... Integer row expressions passed to [dplyr::slice()].
#' @param .by Optional grouping variable(s).
#' @param .preserve Logical; preserve grouping structure.
#' @return A subsetted `GRanges` object.
#' @exportS3Method dplyr::slice GRanges
slice.GRanges <- function(.data, ..., .by = NULL, .preserve = FALSE) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data)
    df$..epi_row_id.. <- seq_len(nrow(df))
    out <- dplyr::slice(df, !!!dots, .by = !!.by, .preserve = .preserve)
    .data[out$..epi_row_id..]
}

.subset_csAnno_by_idx <- function(x, idx) {
    old_n <- length(x@anno)
    x@anno <- x@anno[idx]
    if (nrow(x@detailGenomicAnnotation) == old_n) {
        x@detailGenomicAnnotation <- x@detailGenomicAnnotation[idx, , drop = FALSE]
    }
    x@peakNum <- length(x@anno)
    if (x@hasGenomicAnnotation) {
        x@annoStat <- if (length(x@anno) > 0L) {
            getGenomicAnnoStat(x@anno)
        } else {
            data.frame(Feature = factor(character(0)), Frequency = numeric(0))
        }
    }
    x
}

#' Extend dplyr verbs (`filter`, `mutate`, `arrange`, `slice`) to epiSeeker S4 containers
#'
#' Enables `clusterProfiler`-style tidy pipelines directly on `regionAnno`
#' (`csAnno`), `regionAnnoList` (`csAnnoList`), `loopAnno`, and `baseModData`
#' (`bmData`) while preserving genomic `seqinfo`, quality-control provenance
#' (`annoChecks()`, `annoSource()`, `groupInfo()`), and automatically updating
#' summary statistics (`@annoStat`, `@peakNum`, `@loopStat`).
#'
#' @name dplyr-epiSeeker
#' @param .data A `regionAnno` (`csAnno`), `regionAnnoList` (`csAnnoList`),
#'   `loopAnno`, or `baseModData` (`bmData`) object.
#' @param ... Tidy expressions forwarded to the corresponding `dplyr` verb.
#' @param .by Optional grouping specification.
#' @param .preserve Logical; preserve grouping when filtering or slicing.
#' @param .by_group Logical; sort within groups in `arrange()`.
#' @param .keep,.before,.after Column retention and placement controls for `mutate()`.
#' @return An S4 object of the same class as `.data` with updated statistics.
#' @examples
#' data(peakAnno)
#' dplyr::filter(peakAnno, abs(distanceToTSS) <= 1000)
NULL

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::filter csAnno
filter.csAnno <- function(.data, ..., .by = NULL, .preserve = FALSE) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data@anno)
    df$..epi_row_id.. <- seq_len(nrow(df))
    out <- dplyr::filter(df, !!!dots, .by = !!.by, .preserve = .preserve)
    .subset_csAnno_by_idx(.data, out$..epi_row_id..)
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::slice csAnno
slice.csAnno <- function(.data, ..., .by = NULL, .preserve = FALSE) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data@anno)
    df$..epi_row_id.. <- seq_len(nrow(df))
    out <- dplyr::slice(df, !!!dots, .by = !!.by, .preserve = .preserve)
    .subset_csAnno_by_idx(.data, out$..epi_row_id..)
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::arrange csAnno
arrange.csAnno <- function(.data, ..., .by_group = FALSE) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data@anno)
    df$..epi_row_id.. <- seq_len(nrow(df))
    out <- dplyr::arrange(df, !!!dots, .by_group = .by_group)
    .subset_csAnno_by_idx(.data, out$..epi_row_id..)
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::mutate csAnno
mutate.csAnno <- function(.data, ..., .by = NULL,
                          .keep = c("all", "used", "unused", "none"),
                          .before = NULL, .after = NULL) {
    md <- S4Vectors::metadata(.data@anno)
    si <- GenomeInfoDb::seqinfo(.data@anno)
    new_gr <- mutate.GRanges(.data@anno, ..., .by = .by, .keep = .keep,
                             .before = .before, .after = .after)
    common_sl <- intersect(GenomeInfoDb::seqlevels(new_gr), GenomeInfoDb::seqlevels(si))
    if (length(common_sl) == length(GenomeInfoDb::seqlevels(new_gr))) {
        GenomeInfoDb::seqinfo(new_gr) <- si[GenomeInfoDb::seqlevels(new_gr)]
    }
    S4Vectors::metadata(new_gr) <- md
    .data@anno <- new_gr
    if (.data@hasGenomicAnnotation && "annotation" %in% names(S4Vectors::mcols(new_gr))) {
        .data@annoStat <- if (length(new_gr) > 0L) getGenomicAnnoStat(new_gr) else .data@annoStat
    }
    .data
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::filter csAnnoList
filter.csAnnoList <- function(.data, ..., .by = NULL, .preserve = FALSE) {
    lst <- lapply(.data@.Data, filter.csAnno, ..., .by = .by, .preserve = .preserve)
    names(lst) <- names(.data)
    cl <- if (is(.data, "regionAnnoList")) "regionAnnoList" else "csAnnoList"
    new(cl, .Data = unname(lst), names = names(lst))
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::slice csAnnoList
slice.csAnnoList <- function(.data, ..., .by = NULL, .preserve = FALSE) {
    lst <- lapply(.data@.Data, slice.csAnno, ..., .by = .by, .preserve = .preserve)
    names(lst) <- names(.data)
    cl <- if (is(.data, "regionAnnoList")) "regionAnnoList" else "csAnnoList"
    new(cl, .Data = unname(lst), names = names(lst))
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::arrange csAnnoList
arrange.csAnnoList <- function(.data, ..., .by_group = FALSE) {
    lst <- lapply(.data@.Data, arrange.csAnno, ..., .by_group = .by_group)
    names(lst) <- names(.data)
    cl <- if (is(.data, "regionAnnoList")) "regionAnnoList" else "csAnnoList"
    new(cl, .Data = unname(lst), names = names(lst))
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::mutate csAnnoList
mutate.csAnnoList <- function(.data, ..., .by = NULL,
                              .keep = c("all", "used", "unused", "none"),
                              .before = NULL, .after = NULL) {
    lst <- lapply(.data@.Data, mutate.csAnno, ..., .by = .by,
                  .keep = .keep, .before = .before, .after = .after)
    names(lst) <- names(.data)
    cl <- if (is(.data, "regionAnnoList")) "regionAnnoList" else "csAnnoList"
    new(cl, .Data = unname(lst), names = names(lst))
}

.subset_loopAnno_by_idx <- function(x, idx) {
    x@loops <- x@loops[idx]
    x@loopStat <- .compute_loop_stat(x@loops)
    x
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::filter loopAnno
filter.loopAnno <- function(.data, ..., .by = NULL, .preserve = FALSE) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data)
    df$..epi_row_id.. <- seq_len(nrow(df))
    out <- dplyr::filter(df, !!!dots, .by = !!.by, .preserve = .preserve)
    .subset_loopAnno_by_idx(.data, out$..epi_row_id..)
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::slice loopAnno
slice.loopAnno <- function(.data, ..., .by = NULL, .preserve = FALSE) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data)
    df$..epi_row_id.. <- seq_len(nrow(df))
    out <- dplyr::slice(df, !!!dots, .by = !!.by, .preserve = .preserve)
    .subset_loopAnno_by_idx(.data, out$..epi_row_id..)
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::arrange loopAnno
arrange.loopAnno <- function(.data, ..., .by_group = FALSE) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data)
    df$..epi_row_id.. <- seq_len(nrow(df))
    out <- dplyr::arrange(df, !!!dots, .by_group = .by_group)
    .subset_loopAnno_by_idx(.data, out$..epi_row_id..)
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::mutate loopAnno
mutate.loopAnno <- function(.data, ..., .by = NULL) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data)
    base_cols <- c("seqnames1", "start1", "end1", "seqnames2", "start2", "end2")
    mut <- dplyr::mutate(df, !!!dots, .by = !!.by)
    mc <- S4Vectors::mcols(.data@loops)
    extra_cols <- setdiff(names(mut), base_cols)
    for (cn in extra_cols) {
        if (!(cn %in% names(mc) && is(mc[[cn]], "CharacterList") && identical(mut[[cn]], df[[cn]]))) {
            mc[[cn]] <- mut[[cn]]
        }
    }
    S4Vectors::mcols(.data@loops) <- mc
    .data@loopStat <- .compute_loop_stat(.data@loops)
    .data
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::filter bmData
filter.bmData <- function(.data, ..., .by = NULL, .preserve = FALSE) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data)
    df$pos <- df$start
    df$..epi_row_id.. <- seq_len(nrow(df))
    out <- dplyr::filter(df, !!!dots, .by = !!.by, .preserve = .preserve)
    .data[out$..epi_row_id.., ]
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::slice bmData
slice.bmData <- function(.data, ..., .by = NULL, .preserve = FALSE) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data)
    df$pos <- df$start
    df$..epi_row_id.. <- seq_len(nrow(df))
    out <- dplyr::slice(df, !!!dots, .by = !!.by, .preserve = .preserve)
    .data[out$..epi_row_id.., ]
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::arrange bmData
arrange.bmData <- function(.data, ..., .by_group = FALSE) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data)
    df$pos <- df$start
    df$..epi_row_id.. <- seq_len(nrow(df))
    out <- dplyr::arrange(df, !!!dots, .by_group = .by_group)
    .data[out$..epi_row_id.., ]
}

#' @rdname dplyr-epiSeeker
#' @exportS3Method dplyr::mutate bmData
mutate.bmData <- function(.data, ..., .by = NULL) {
    dots <- rlang::quos(...)
    df <- as.data.frame(.data)
    df$pos <- df$start
    base_cols <- c(names(df))
    mut <- dplyr::mutate(df, !!!dots, .by = !!.by)
    new_cols <- setdiff(names(mut), base_cols)
    rr <- SummarizedExperiment::rowRanges(.data)
    for (cn in new_cols) {
        S4Vectors::mcols(rr)[[cn]] <- mut[[cn]]
    }
    SummarizedExperiment::rowRanges(.data) <- rr
    .data
}
