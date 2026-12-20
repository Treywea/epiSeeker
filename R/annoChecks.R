## Checks for silent errors of annotateSeq(): peaks on another genome build than TxDb, and
## peaks dropped because TxDb has no feature on their sequence. The checks never change the
## annotation; what they find is reported (warning) and kept in metadata(<anno>)$annoChecks,
## next to annoSource, so that interpret() and analysis scripts can read it.
## Calibration: epiSeeker-LLM checks/20261105_correctness-checks (DESIGN.md, RESULTS.md).

## shifts (bp) of the local background of the TSS-proximity check: far enough to break any
## precise relation to TSSs, near enough to keep the gene density of the region
.tss_shifts <- c(-2e5, -1e5, -5e4, 5e4, 1e5, 2e5)
.tss_window <- 1000
.tss_min_peaks <- 200
## |log2(observed / shifted)| below this would mean "no closer to TSSs than chance". Calibrated
## on 2026-11-05 (116 files, 246 file x TxDb pairs): every cutoff that raises no false alarm on
## correctly matched data detected no mismatch that the out-of-bound test missed, while the
## distal factors and broad marks of matched data reach 0.11-0.2. So it is not used for the
## warning (NA), and annotateSeq() does not compute it; the code is kept for re-calibration.
.tss_log2_cutoff <- NA_real_
## Below this many peaks the build check is recorded as unreliable: only peaks near chromosome
## ends can fall outside them, and the four mismatched sets the calibration missed had 50-160
## peaks. Recorded in annoChecks() and shown by show(), not warned, so that small example and
## test sets do not warn on every call.
.build_min_peaks <- 200

#' What the checks of annotateSeq found
#'
#' `annotateSeq()` checks two silent errors and keeps what it finds with the annotation:
#' \itemize{
#'   \item `build`: whether the peaks look like coordinates of another genome build than
#'     `TxDb`: peaks extend beyond the chromosome ends of `TxDb` (`n_out_of_bound`, with the
#'     chromosomes in `out_of_bound_seqlevels`). `suspect` is then `TRUE` and `annotateSeq()`
#'     warns. The genomes recorded on the peaks and on `TxDb` are kept (`genome_peaks`,
#'     `genome_TxDb`); peaks read from bed files usually record none, and peaks recorded with
#'     another genome than `TxDb` already stop with an error in GenomicRanges. On 116 ENCODE
#'     and example files annotated with their own build and with another one, the
#'     out-of-bound test raised no false alarm and found 132
#'     of 136 mismatched pairs; it can miss small sets (the four it missed had 50-150 peaks),
#'     because only peaks near chromosome ends can fall outside them. `n_peaks` is the number
#'     of peaks checked and `reliable` is `FALSE` below 200 of them; `show()` then says that
#'     the build check is unreliable for this set (no warning is raised for that alone).
#'   \item `dropped`: peaks that were not annotated because `TxDb` has no feature on their
#'     sequence, per sequence and reason (`not in TxDb`, `named differently`, `no feature`).
#'   \item `assay` (only when `annotateSeq()` was given `assay`): the result of [seqAssayQC()],
#'     whether the peaks look like the declared assay.
#' }
#' Objects made before these checks existed return `NULL`.
#'
#' The build check also runs when the annotation is a `GRanges` (a custom set of regions such
#' as transposable elements or enhancers, passed as `TxDb`), against `seqlengths()` of that
#' `GRanges`. A `GRanges` carries chromosome lengths only when they were set (a bed file read
#' with `readPeakFile()` has none); then the build cannot be checked: `seqlengths_known` is
#' `FALSE`, `note` says so, a message is shown and `show()` reports it. Set the lengths of
#' the genome the regions belong to (for example `seqlengths(te) <- seqlengths(txdb)[seqlevels(te)]`)
#' to have it checked. Also recorded: chromosome lengths recorded on the peaks that differ
#' from the annotation's (`seqlength_conflicts`) and different genome tags (`genome_conflict`),
#' both counted as evidence of a mismatch, and the number of peaks on chromosomes without a
#' known length (`n_peaks_unchecked`).
#'
#' `getTagMatrix()` runs the same build check of the peaks against the regions (`windows`,
#' or the regions made from `TxDb`), which keep the chromosome lengths of the annotation they
#' were made from (`getBioRegion()`), and keeps it with the matrix: `annoChecks(<tag matrix>)`
#' returns `build` and, for `type = "body"`, `short_regions` (regions with peaks that are not
#' in the matrix because they are not longer than the number of bins). For a list of
#' matrices it returns a list.
#'
#' @param x A `regionAnno` (`csAnno`), `regionAnnoList` (`csAnnoList`),
#'   `loopAnno`, `baseModData` (`bmData`), tag matrix (or list of matrices) from
#'   [getTagMatrix()], or raw `GRanges` / `GInteractions` (when `TxDb` is given).
#' @param TxDb Optional `TxDb` or `GRanges` reference used to run an on-the-fly
#'   genome-build and chromosome-bound check on raw `GRanges`, `GInteractions`,
#'   or `baseModData` inputs.
#' @return A list of quality-control records (`build`, `dropped`, `assay`, or
#'   modality-specific check fields), a named list of such records for grouped
#'   collections, or `NULL` for legacy objects created prior to check recording.
#' @examples
#' data(peakAnno)
#' annoChecks(peakAnno)
#' @export
annoChecks <- function(x, TxDb = NULL) {
    if (is(x, "csAnno")) {
        chk <- S4Vectors::metadata(x@anno)$annoChecks
        if (is.null(chk) && !is.null(TxDb)) {
            return(list(build = .build_check(x@anno, TxDb, ref_label = "TxDb")))
        }
        return(chk)
    }
    if (is(x, "loopAnno")) {
        anch_chk <- annoChecks(x@anchors, TxDb = TxDb)
        return(list(
            build = anch_chk$build,
            dropped = anch_chk$dropped,
            anchors = anch_chk,
            loopSource = S4Vectors::metadata(x@loops)$loopSource,
            n_loops = length(x@loops)
        ))
    }
    if (is(x, "bmData")) {
        rr <- SummarizedExperiment::rowRanges(x)
        bld <- S4Vectors::metadata(x)$annoChecks$build
        if (is.null(bld) && !is.null(TxDb)) {
            bld <- .build_check(rr, TxDb, ref_label = "TxDb")
        }
        return(list(
            build = bld,
            n_sites = nrow(x),
            n_samples = ncol(x),
            assays = SummarizedExperiment::assayNames(x),
            seqlevels = GenomeInfoDb::seqlevelsInUse(rr)
        ))
    }
    if ((is(x, "GRanges") || is(x, "GInteractions")) && !is.null(TxDb)) {
        gr <- if (is(x, "GInteractions")) InteractionSet::regions(x) else x
        return(list(build = .build_check(gr, TxDb, ref_label = "TxDb")))
    }
    if (is.matrix(x)) return(attr(x, "checks"))
    if (is.list(x) && !is.data.frame(x)) return(lapply(x, annoChecks, TxDb = TxDb))
    stop("`x` must be a regionAnno (csAnno), regionAnnoList, loopAnno, baseModData (bmData), tag matrix, or GRanges/GInteractions with `TxDb` supplied.")
}

## the transcription start sites of the features annotateSeq() uses
.feature_tss <- function(features) {
    tss <- GenomicRanges::resize(features, width = 1, fix = "start")
    GenomicRanges::reduce(GenomicRanges::granges(tss), ignore.strand = TRUE)
}

## fraction of positions within each window of the nearest TSS; NA when nothing to measure
.near_tss <- function(pos, tss, windows) {
    if (!length(pos)) return(rep(NA_real_, length(windows)))
    d <- GenomicRanges::distanceToNearest(pos, tss, ignore.strand = TRUE)
    dist <- rep(Inf, length(pos))
    dist[S4Vectors::queryHits(d)] <- S4Vectors::mcols(d)$distance
    vapply(windows, function(w) mean(dist <= w), numeric(1))
}

## All the build signals, without a decision: used by annotateSeq() and by the calibration.
.anno_check_build <- function(peak.gr, features, TxDb, tss = FALSE, windows = c(500, .tss_window, 3000)) {
    gp <- unique(stats::na.omit(GenomeInfoDb::genome(peak.gr)))
    gt <- tryCatch(unique(stats::na.omit(GenomeInfoDb::genome(TxDb))), error = function(e) character(0))
    ## recorded only: peaks tagged with another genome than TxDb never get here, GenomicRanges
    ## stops the nearest-feature step first ("sequences ... have incompatible genomes")
    out <- list(genome_peaks = if (length(gp)) paste(gp, collapse = ",") else NA_character_,
                genome_TxDb = if (length(gt)) paste(gt, collapse = ",") else NA_character_)

    ## S2: coordinates beyond the chromosome ends of TxDb
    sl <- tryCatch(GenomeInfoDb::seqlengths(TxDb), error = function(e) NULL)
    chr <- as.character(GenomicRanges::seqnames(peak.gr))
    len <- if (is.null(sl)) rep(NA_real_, length(chr)) else unname(sl[chr])
    oob <- !is.na(len) & GenomicRanges::end(peak.gr) > len
    out$n_out_of_bound <- sum(oob)
    out$out_of_bound_seqlevels <- names(sort(table(chr[oob]), decreasing = TRUE))

    if (!tss) return(out)

    ## S3: TSS proximity against the same peaks shifted locally (calibration only, see above)
    tss <- .feature_tss(features)
    keep <- chr %in% as.character(GenomeInfoDb::seqlevelsInUse(tss)) & !oob
    mid <- GenomicRanges::resize(GenomicRanges::granges(peak.gr[keep]), width = 1, fix = "center")
    out$n_tss_peaks <- length(mid)
    out$tss_window <- .tss_window
    if (length(mid) < .tss_min_peaks) {
        out$tss_ratio <- NA_real_
        out$tss_fraction <- out$tss_fraction_shifted <- NA_real_
        out$tss_ratio_windows <- stats::setNames(rep(NA_real_, length(windows)), windows)
        return(out)
    }
    obs <- .near_tss(mid, tss, windows)
    ## shifted copies stay on their chromosome: within its length, or within the span of its
    ## TSSs when TxDb has no lengths
    lim <- if (!is.null(sl) && !all(is.na(sl))) sl else
        vapply(split(GenomicRanges::end(tss), as.character(GenomicRanges::seqnames(tss))), max, numeric(1))
    mchr <- as.character(GenomicRanges::seqnames(mid))
    hits <- n <- numeric(length(windows))
    for (s in .tss_shifts) {
        p <- GenomicRanges::start(mid) + s
        ok <- p >= 1 & !is.na(lim[mchr]) & p <= lim[mchr]
        if (!any(ok)) next
        sh <- GenomicRanges::GRanges(mchr[ok], IRanges::IRanges(p[ok], width = 1))
        hits <- hits + .near_tss(sh, tss, windows) * sum(ok)
        n <- n + sum(ok)
    }
    shifted <- hits / n
    ratio <- obs / shifted
    names(ratio) <- windows
    w <- match(.tss_window, windows)
    out$tss_fraction <- obs[w]
    out$tss_fraction_shifted <- shifted[w]
    out$tss_ratio <- unname(ratio[w])
    out$tss_ratio_windows <- ratio
    out
}

## the decision on the build signals
.build_suspect <- function(b, cutoff = .tss_log2_cutoff, ref_label = "TxDb") {
    tss_flat <- !is.na(cutoff) && !is.null(b$tss_ratio) && !is.na(b$tss_ratio) && b$tss_ratio > 0 &&
        abs(log2(b$tss_ratio)) < cutoff
    reasons <- c(
        if (b$n_out_of_bound > 0) paste0(b$n_out_of_bound, " peak(s) extend beyond the chromosome ends of ", ref_label, " (",
                                         paste(utils::head(b$out_of_bound_seqlevels, 3), collapse = ", "), ")"),
        if (length(b$seqlength_conflicts)) paste0("the chromosome lengths recorded on the peaks and on ", ref_label,
                                                  " differ (", paste(utils::head(b$seqlength_conflicts, 3), collapse = ", "), ")"),
        if (isTRUE(b$genome_conflict)) paste0("the peaks are recorded as ", b$genome_peaks, " and ", ref_label,
                                              " as ", b$genome_TxDb),
        if (tss_flat) sprintf(paste("the peaks are no closer to TSSs than the same peaks shifted by 50-200 kb",
                                    "(%.1f%% vs %.1f%% within 1 kb)"),
                              100 * b$tss_fraction, 100 * b$tss_fraction_shifted)
    )
    list(suspect = length(reasons) > 0, reasons = reasons)
}

## The genome-build check of annotateSeq(), getTagMatrix() and the like: the signals of
## .anno_check_build() and the decision, plus what the reference could not tell. `ref` is a
## TxDb/EnsDb or a GRanges (a custom annotation such as TEs or enhancers, or the windows of
## getTagMatrix()); `ref_seqinfo` overrides seqinfo(ref) (windows keep the seqinfo of the
## regions they were made from). A GRanges carries chromosome lengths only when they were
## set, so the out-of-bound test runs on the peaks of chromosomes with a known length; with
## none known, the build is not checked and `note` says so. Also recorded: chromosome
## lengths recorded on the peaks that differ from the reference's (`seqlength_conflicts`)
## and different genome tags (`genome_conflict`); both count as evidence of a mismatch.
.build_check <- function(peak.gr, ref, features = NULL, ref_label = "TxDb", ref_seqinfo = NULL) {
    si <- if (!is.null(ref_seqinfo)) ref_seqinfo else tryCatch(GenomeInfoDb::seqinfo(ref), error = function(e) NULL)
    b <- .anno_check_build(peak.gr, features, if (is.null(si)) ref else si)
    gt <- if (is.null(si)) character(0) else unique(stats::na.omit(GenomeInfoDb::genome(si)))
    if (length(gt)) b$genome_TxDb <- paste(gt, collapse = ",")
    b$genome_conflict <- !is.na(b$genome_peaks) && !is.na(b$genome_TxDb) &&
        !length(intersect(strsplit(b$genome_peaks, ",")[[1]], strsplit(b$genome_TxDb, ",")[[1]]))
    sl_ref <- if (is.null(si)) NULL else GenomeInfoDb::seqlengths(si)
    chr <- as.character(GenomicRanges::seqnames(peak.gr))
    known <- !is.null(sl_ref) & !is.na(if (is.null(sl_ref)) NA else sl_ref[chr])
    sl_peak <- GenomeInfoDb::seqlengths(peak.gr)
    common <- intersect(names(sl_peak)[!is.na(sl_peak)], names(sl_ref)[!is.na(sl_ref)])
    b$seqlength_conflicts <- common[sl_peak[common] != sl_ref[common]]
    b$annotation <- if (is(ref, "GRanges")) "GRanges" else class(ref)[1]
    b$n_peaks <- sum(known)
    b$n_peaks_unchecked <- length(chr) - sum(known)
    b$seqlengths_known <- sum(known) > 0
    b <- c(b, .build_suspect(b, ref_label = ref_label))
    b$reliable <- b$n_peaks >= .build_min_peaks
    b$note <- if (!b$seqlengths_known && length(chr)) {
        paste0(ref_label, " carries no chromosome lengths for the chromosomes of the peaks, so the genome ",
               "build could not be checked; set them (e.g. seqlengths(x) <- seqlengths(<BSgenome or TxDb ",
               "of its build>)[seqlevels(x)]) to check it")
    } else if (b$n_peaks_unchecked > 0) {
        paste0(b$n_peaks_unchecked, " peak(s) lie on chromosomes without a length in ", ref_label, " and were not checked")
    } else NULL
    b
}

## warning for a suspect build, message for an unchecked one; returns `b` invisibly
.report_build <- function(b, ref_label = "TxDb") {
    if (is.null(b)) return(invisible(b))
    if (isTRUE(b$suspect)) {
        warning("The peaks may not be on the genome build of ", ref_label,
                if (!is.na(b$genome_TxDb)) paste0(" (", b$genome_TxDb, ")"),
                ": ", paste(b$reasons, collapse = "; "), ". A result against the ",
                "wrong build looks normal but is wrong; check the genome of the peaks and of ",
                ref_label, ", or lift one of them over (rtracklayer::liftOver()). ",
                "Details: annoChecks().", call. = FALSE)
    } else if (!isTRUE(b$seqlengths_known) && !is.null(b$note)) {
        message("Note: ", b$note, ".")
    }
    invisible(b)
}

## Peaks the nearest-feature step dropped, by sequence and reason.
.anno_check_dropped <- function(before, after, TxDb, features) {
    chr <- as.character(GenomicRanges::seqnames(before))
    b <- table(chr)
    a <- table(as.character(GenomicRanges::seqnames(after)))
    tab <- b - as.integer(ifelse(is.na(a[names(b)]), 0, a[names(b)]))
    tab <- sort(tab[tab > 0], decreasing = TRUE)
    if (!length(tab)) return(list(n = 0L, n_total = length(chr), by_seqlevel = NULL))
    txdb_sl <- tryCatch(GenomeInfoDb::seqlevels(TxDb), error = function(e) character(0))
    feat_sl <- as.character(GenomeInfoDb::seqlevelsInUse(features))
    reason <- vapply(names(tab), function(s) {
        if (s %in% txdb_sl) return("no feature")
        alt <- if (startsWith(s, "chr")) sub("^chr", "", s) else paste0("chr", s)
        if (alt %in% c(txdb_sl, feat_sl)) "named differently" else "not in TxDb"
    }, character(1))
    list(n = sum(tab), n_total = length(chr),
         by_seqlevel = data.frame(seqlevel = names(tab), n = as.integer(tab), reason = unname(reason),
                                  stringsAsFactors = FALSE))
}

.dropped_message <- function(d) {
    bs <- d$by_seqlevel
    parts <- vapply(split(bs, bs$reason)[unique(bs$reason)], function(z) {
        what <- switch(z$reason[1],
            "named differently" = "named differently from TxDb (e.g. '1' vs 'chr1'; align with GenomeInfoDb::seqlevelsStyle())",
            "no feature" = "on sequences of TxDb without any gene",
            "not in TxDb" = "on sequences TxDb does not have (contigs, scaffolds, chrEBV, ...)")
        shown <- utils::head(z, 3)
        paste0(sum(z$n), " ", what, ": ", paste0(shown$seqlevel, " (", shown$n, ")", collapse = ", "),
               if (nrow(z) > 3) ", ..." else "")
    }, character(1))
    paste0(d$n, " of ", d$n_total, " peaks were dropped, since no feature of 'TxDb' can be found for them: ",
           paste(parts, collapse = "; "), ".")
}
