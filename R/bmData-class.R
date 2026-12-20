#' bmData and baseModData Classes
#'
#' S4 container hierarchy for single-base and single-molecule modification
#' assays (WGBS, EM-seq, TAB-seq, RRBS, Nanopore/PacBio `bedMethyl`, and
#' Fiber-seq m6A/5mC pileups). `baseModData` is the primary self-explanatory
#' class in `epiSeeker` and inherits directly from `bmData` and
#' [SummarizedExperiment::RangedSummarizedExperiment-class] with zero extra
#' slots so all Bioconductor `SummarizedExperiment` accessors (`assay()`,
#' `assays()`, `rowRanges()`, `colData()`) and legacy `bmData` workflows work
#' interchangeably.
#'
#' @name bmData-class
#' @aliases baseModData-class
#' @docType class
#' @importClassesFrom SummarizedExperiment RangedSummarizedExperiment
#' @importClassesFrom bsseq BSseq
#' @importFrom methods setClass
#' @keywords classes
#' @return A `baseModData` (`bmData`) S4 object.
#' @seealso [baseModData()], [makeBmDataFromData()], [readBedMethyl()],
#'   [summarizeModCalls()], [SummarizedExperiment::RangedSummarizedExperiment-class]
#' @exportClass bmData
#' @exportClass baseModData
setClass("bmData", contains = "RangedSummarizedExperiment")

setClass("baseModData", contains = "bmData")


#' Construct a baseModData object
#'
#' Constructs a `baseModData` (inheriting `bmData` and
#' `RangedSummarizedExperiment`) directly from numeric matrices and genomic
#' coordinates (or coerces an existing `RangedSummarizedExperiment` / `BSseq`
#' object) without intermediate dummy `BSseq` allocations or `eval(parse())`.
#'
#' @param value1 First assay matrix (sites x samples), or an existing
#'   `RangedSummarizedExperiment` / `BSseq` object to coerce.
#' @param value2 Optional second assay matrix (sites x samples, e.g. methylation
#'   level alongside coverage).
#' @param pos Numeric vector of 1-based genomic positions (when `gr` is `NULL`).
#' @param chr Character vector of chromosome names (when `gr` is `NULL`).
#' @param gr A [GenomicRanges::GRanges] object of 1-bp modification loci.
#' @param sampleNames Optional character vector of sample names.
#' @param valueNames Optional character vector naming the supplied assay(s)
#'   (e.g. `c("Cov", "Methylation")`).
#' @param ... Optional metadata arguments (such as `pData` / `colData`).
#' @importFrom SummarizedExperiment SummarizedExperiment assays assays<- rowRanges colData
#' @importFrom S4Vectors SimpleList DataFrame
#' @importFrom methods new is as
#' @return A `baseModData` object (inheriting `bmData` and
#'   `RangedSummarizedExperiment`).
#' @examples
#' data(demo_bmdata)
#' gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100, 200), width = 1))
#' bm <- baseModData(
#'     value1 = cbind(s1 = c(12, 18)),
#'     value2 = cbind(s1 = c(0.75, 0.20)),
#'     gr = gr,
#'     sampleNames = "s1",
#'     valueNames = c("Cov", "Methylation")
#' )
#' @export
baseModData <- function(value1 = NULL, value2 = NULL,
                        pos = NULL, chr = NULL, gr = NULL,
                        sampleNames = NULL, valueNames = NULL,
                        ...) {
    if (is(value1, "RangedSummarizedExperiment") && is.null(value2) && is.null(gr) && is.null(pos)) {
        se_in <- SummarizedExperiment::SummarizedExperiment(
            assays = SummarizedExperiment::assays(value1),
            rowRanges = SummarizedExperiment::rowRanges(value1),
            colData = SummarizedExperiment::colData(value1)
        )
        if (!is.null(sampleNames)) {
            colnames(se_in) <- as.character(sampleNames)
        }
        return(new("baseModData", se_in))
    }

    has_v1 <- !is.null(value1)
    has_v2 <- !is.null(value2)
    n0 <- as.integer(has_v1) + as.integer(has_v2)
    if (n0 == 0L) stop("Need an input value...")

    valueNames <- .check_valueNames(valueNames, n0)

    if (!has_v1 && has_v2) {
        value1 <- value2
        value2 <- NULL
        has_v1 <- TRUE
        has_v2 <- FALSE
    }

    m1 <- as.matrix(value1)
    m2 <- if (has_v2) as.matrix(value2) else NULL
    if (!is.null(m2) && (!identical(nrow(m1), nrow(m2)) || !identical(ncol(m1), ncol(m2)))) {
        stop("'value1' and 'value2' must have identical dimensions.")
    }

    if (is.null(gr)) {
        if (is.null(pos) || is.null(chr)) {
            stop("Need 'pos' and 'chr' if 'gr' not supplied.")
        }
        gr <- GRanges(seqnames = chr, ranges = IRanges(start = pos, width = 1L))
    }
    if (!is(gr, "GRanges")) {
        stop("'gr' needs to be a GRanges.")
    }
    if (length(gr) != nrow(m1)) {
        stop("Length of 'gr' must equal nrow of input value matrix.")
    }

    if (any(duplicated(gr))) {
        warning("There are duplicated locis, which will be removed and keep only one value...")
        keep <- !duplicated(gr)
        gr <- gr[keep]
        m1 <- m1[keep, , drop = FALSE]
        if (!is.null(m2)) m2 <- m2[keep, , drop = FALSE]
    }

    if (is.null(sampleNames)) {
        sampleNames <- colnames(m1)
        if (is.null(sampleNames) && !is.null(m2)) sampleNames <- colnames(m2)
        if (is.null(sampleNames)) sampleNames <- paste0("sample", seq_len(ncol(m1)))
    }
    sampleNames <- as.character(sampleNames)
    if (length(sampleNames) != ncol(m1)) {
        stop("Length of 'sampleNames' must match ncol of input value matrix.")
    }

    colnames(m1) <- sampleNames
    rownames(m1) <- NULL
    if (!is.null(m2)) {
        colnames(m2) <- sampleNames
        rownames(m2) <- NULL
    }
    names(gr) <- NULL

    dots <- list(...)
    if (!is.null(dots$colData)) {
        cd <- as(dots$colData, "DataFrame")
        rownames(cd) <- sampleNames
    } else if (!is.null(dots$pData)) {
        cd <- as(dots$pData, "DataFrame")
        rownames(cd) <- sampleNames
    } else {
        cd <- S4Vectors::DataFrame(row.names = sampleNames)
    }

    assay_list <- if (n0 == 1L) {
        stats::setNames(S4Vectors::SimpleList(m1), valueNames[1])
    } else {
        stats::setNames(S4Vectors::SimpleList(m1, m2), valueNames[1:2])
    }

    new_se <- SummarizedExperiment::SummarizedExperiment(
        assays = assay_list,
        rowRanges = gr,
        colData = cd
    )

    new("baseModData", new_se)
}


#' Legacy constructor alias for baseModData
#'
#' @rdname bmData-class
#' @inheritParams baseModData
#' @export
bmData <- function(value1 = NULL, value2 = NULL,
                   pos = NULL, chr = NULL, gr = NULL,
                   sampleNames = NULL, valueNames = NULL,
                   ...) {
    baseModData(
        value1 = value1,
        value2 = value2,
        pos = pos,
        chr = chr,
        gr = gr,
        sampleNames = sampleNames,
        valueNames = valueNames,
        ...
    )
}


#' Coerce baseModData / bmData to a data.frame
#'
#' @param x A `baseModData` (`bmData`) object.
#' @param row.names Optional row names.
#' @param optional Logical, passed to `as.data.frame`.
#' @param ... Additional arguments.
#' @return A `data.frame` with site coordinates and `<sample>_<assay>` columns.
#' @method as.data.frame bmData
#' @exportS3Method base::as.data.frame bmData
as.data.frame.bmData <- function(x, row.names = NULL, optional = FALSE, ...) {
    df <- as.data.frame(make_reference(x))
    rownames(df) <- row.names
    df
}

#' @rdname bmData-class
#' @param x A `baseModData` (`bmData`) object.
#' @param row.names Optional row names.
#' @param optional Logical, passed to `as.data.frame`.
#' @importFrom BiocGenerics as.data.frame
#' @exportMethod as.data.frame
setMethod("as.data.frame", signature(x = "bmData"), function(x, row.names = NULL, optional = FALSE, ...) {
    as.data.frame.bmData(x, row.names = row.names, optional = optional, ...)
})


#' getBmMatrix method for \linkS4class{bmData}
#'
#' @docType methods
#' @rdname getBmMatrix-methods
#' @title getBmMatrix method
#' @param region base modification region in the form of dataframe, having columns of "chr","start" and "end"
#' @param input the input data stored in baseModData / bmData objects
#' @param BSgenome genome reference
#' @param base one of A/T/G/C/U
#' @param motif the motif(e.g C:CG/CH, A:GAGG/AGG) of the base modification
#' @param position_bias 1-base bias. e.g position_bias = 1("C" in "CHH"), position_bias = 2("A" in "GAGG")
#' @param ... other parameters
#' @aliases getBmMatrix, bmData-methods
#' @return dataframe
#' @importFrom methods setMethod
#' @exportMethod getBmMatrix
setMethod(
    "getBmMatrix", signature(input = "bmData"),
    function(region,
             input,
             BSgenome,
             base = NULL,
             motif = NULL,
             position_bias = NULL,
             ...) {
        getBmMatrix.bmData(
            region = region,
            input = input,
            BSgenome = BSgenome,
            base = base,
            motif = motif,
            position_bias = position_bias
        )
    }
)
