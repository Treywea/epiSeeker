## Single-molecule modification data: an adapter from per-read tool output to epiSeeker.
##
## Reads come in as the tables that modkit and fibertools write, not as BAM/CRAM: decoding the
## MM/ML tags (skip encoding, probabilities, reverse strand, soft clips, CIGAR, and the old and
## new fibertools tags for nucleosomes and MSPs) is what those tools already do well. Per-read
## calls become a GRanges, one row per call, with the read in the mcols and in metadata(); they
## summarise to the existing bmData, so getBmMatrix() and plotBmProf() work unchanged.

## call types: base-level modifications and fibre-level intervals
.sm_base_types <- c("5mC", "5hmC", "m6A")
.sm_interval_types <- c("nuc", "msp")

## modkit mod codes to call types
.modkit_codes <- c(m = "5mC", h = "5hmC", a = "m6A", "21839" = "4mC")

#' Read per-read modification calls
#'
#' Reads the per-read table of `ft extract --all` (fibertools, for Fiber-seq) or of
#' `modkit extract full` / `modkit extract calls` (any modBAM, ONT or PacBio) into a `GRanges`
#' with one row per call. Base-level calls (`5mC`, `5hmC`, `m6A`) are one base wide; for
#' Fiber-seq, nucleosomes (`nuc`) and methyltransferase-sensitive patches (`msp`) are intervals,
#' and an MSP whose FIRE score is above 230 (of 255) is flagged as `modified`.
#'
#' Coordinates of both tools are 0-based and are returned 1-based. Calls without a reference
#' position (`-1`, unmapped or in an insertion) are dropped and counted in
#' `metadata(x)$modSource$n_unplaced`.
#'
#' @param file path to the table (plain or gzipped).
#' @param format `"fibertools"`, `"modkit"` or `"auto"` (from the header).
#' @param region optional `GRanges`; only reads overlapping it, and only their calls overlapping
#'   it, are kept.
#' @param min_prob calls with a probability of at least this are `modified`. For `modkit extract
#'   calls` the tool's own call (`call_code`) is used instead, and calls flagged `fail` are
#'   dropped.
#' @return a `GRanges` with mcols `read_id`, `type`, `prob`, `modified` and `HP` (haplotype, `NA`
#'   when absent); `metadata(x)$reads` has one row per read (`read_id`, `chr`, `start`, `end`,
#'   `strand`, `HP`) and `metadata(x)$modSource` the file, format and threshold.
#' @seealso [summarizeModCalls()], [plotModReads()], [modCooccurrence()]
#' @examples
#' f <- tempfile(fileext = ".tsv")
#' writeLines(c(
#'     "#ct\tst\ten\tfiber\tstrand\tHP\tref_m6a\tm6a_qual\tref_5mC\t5mC_qual\tref_nuc_starts\tref_nuc_lengths\tref_msp_starts\tref_msp_lengths\tfire",
#'     "chr1\t100\t400\tr1\t+\t1\t120,130,150\t250,250,250\t200\t240\t300\t80\t110\t60\t240"
#' ), f)
#' x <- readModCalls(f)
#' table(x$type)
#' @importFrom GenomicRanges GRanges
#' @importFrom IRanges IRanges overlapsAny
#' @importFrom S4Vectors metadata metadata<- mcols
#' @export
readModCalls <- function(file, format = c("auto", "fibertools", "modkit"), region = NULL,
                         min_prob = 0.5) {
    format <- match.arg(format)
    df <- .sm_read_table(file)
    if (format == "auto") {
        format <- if ("read_id" %in% names(df) && any(c("ref_position", "mod_qual", "call_prob") %in% names(df))) {
            "modkit"
        } else if (all(c("ct", "st", "en", "fiber") %in% names(df))) {
            "fibertools"
        } else {
            stop("cannot tell the format from the header; give `format`.")
        }
    }
    res <- if (format == "fibertools") .sm_from_fibertools(df, min_prob) else .sm_from_modkit(df, min_prob)
    gr <- res$calls
    reads <- res$reads
    if (!is.null(region)) {
        rg <- GRanges(reads$chr, IRanges(reads$start, reads$end))
        reads <- reads[overlapsAny(rg, region, ignore.strand = TRUE), , drop = FALSE]
        gr <- gr[gr$read_id %in% reads$read_id & overlapsAny(gr, region, ignore.strand = TRUE)]
    }
    metadata(gr)$reads <- reads
    metadata(gr)$modSource <- list(file = normalizePath(file), format = format, min_prob = min_prob,
                                   n_unplaced = res$n_unplaced,
                                   region = if (is.null(region)) NULL else as.character(region))
    gr
}

## read a tab-separated table whose header may start with "#"
.sm_read_table <- function(file) {
    con <- if (grepl("\\.gz$", file)) gzfile(file) else file(file)
    header <- readLines(con, n = 1)
    close(con)
    cols <- strsplit(sub("^#", "", header), "\t", fixed = TRUE)[[1]]
    df <- if (requireNamespace("data.table", quietly = TRUE)) {
        as.data.frame(data.table::fread(file, sep = "\t", header = FALSE, skip = 1, colClasses = "character",
                                        col.names = cols, na.strings = NULL, showProgress = FALSE))
    } else {
        utils::read.delim(file, header = FALSE, skip = 1, col.names = cols, colClasses = "character",
                          check.names = FALSE, quote = "", comment.char = "", na.strings = NULL)
    }
    names(df) <- cols
    df
}

## "1,2,3" -> list of integer vectors; "." or "" -> integer(0)
.sm_split <- function(v) {
    lapply(strsplit(ifelse(is.na(v) | v %in% c(".", ""), "", v), ",", fixed = TRUE), as.numeric)
}

.sm_from_fibertools <- function(df, min_prob) {
    hp <- if ("HP" %in% names(df)) suppressWarnings(as.integer(df$HP)) else rep(NA_integer_, nrow(df))
    strand <- if ("strand" %in% names(df)) df$strand else rep("*", nrow(df))
    reads <- data.frame(read_id = df$fiber, chr = df$ct, start = as.numeric(df$st) + 1,
                        end = as.numeric(df$en), strand = strand, HP = hp, stringsAsFactors = FALSE)
    out <- list()
    n_unplaced <- 0
    ## base-level calls: ref positions with a 0-255 quality
    for (b in list(c("ref_m6a", "m6a_qual", "m6A"), c("ref_5mC", "5mC_qual", "5mC"))) {
        if (!all(b[1:2] %in% names(df))) next
        pos <- .sm_split(df[[b[1]]])
        q <- .sm_split(df[[b[2]]])
        n <- lengths(pos)
        if (!sum(n)) next
        p <- unlist(pos)
        keep <- p >= 0
        n_unplaced <- n_unplaced + sum(!keep)
        prob <- unlist(q) / 255
        out[[b[3]]] <- data.frame(chr = rep(df$ct, n)[keep], start = p[keep] + 1, end = p[keep] + 1,
                                  strand = rep(strand, n)[keep], read_id = rep(df$fiber, n)[keep],
                                  type = b[3], prob = prob[keep], modified = prob[keep] >= min_prob,
                                  HP = rep(hp, n)[keep], stringsAsFactors = FALSE)
    }
    ## intervals: nucleosomes, MSPs (FIRE score 0-255 on MSPs)
    for (iv in list(c("ref_nuc_starts", "ref_nuc_lengths", "nuc"), c("ref_msp_starts", "ref_msp_lengths", "msp"))) {
        if (!all(iv[1:2] %in% names(df))) next
        st <- .sm_split(df[[iv[1]]])
        ln <- .sm_split(df[[iv[2]]])
        n <- lengths(st)
        if (!sum(n)) next
        s <- unlist(st)
        l <- unlist(ln)
        keep <- s >= 0 & l > 0
        n_unplaced <- n_unplaced + sum(!keep)
        fire <- if (iv[3] == "msp" && "fire" %in% names(df)) unlist(.sm_split(df$fire)) else rep(NA_real_, length(s))
        if (length(fire) != length(s)) fire <- rep(NA_real_, length(s))
        prob <- fire / 255
        out[[iv[3]]] <- data.frame(chr = rep(df$ct, n)[keep], start = s[keep] + 1, end = s[keep] + l[keep],
                                   strand = rep(strand, n)[keep], read_id = rep(df$fiber, n)[keep],
                                   type = iv[3], prob = prob[keep],
                                   modified = if (iv[3] == "msp") !is.na(fire[keep]) & fire[keep] > 230 else NA,
                                   HP = rep(hp, n)[keep], stringsAsFactors = FALSE)
    }
    list(calls = .sm_to_granges(do.call(rbind, out)), reads = reads, n_unplaced = n_unplaced)
}

.sm_from_modkit <- function(df, min_prob) {
    pos <- as.numeric(df$ref_position)
    keep <- !is.na(pos) & pos >= 0
    n_unplaced <- sum(!keep)
    df <- df[keep, , drop = FALSE]
    pos <- pos[keep]
    if ("call_code" %in% names(df)) {
        ## extract calls: the tool's own call; "-" is canonical; failed calls are dropped. The
        ## table has no mod_code: a modified call is named by its call code, a canonical one by
        ## the modification usually tested on its base (C -> 5mC, A -> m6A)
        ok <- if ("fail" %in% names(df)) !(tolower(df$fail) %in% c("true", "1")) else rep(TRUE, nrow(df))
        df <- df[ok, , drop = FALSE]
        pos <- pos[ok]
        prob <- as.numeric(df$call_prob)
        modified <- df$call_code != "-"
        by_code <- unname(.modkit_codes[df$call_code])
        by_code[is.na(by_code)] <- df$call_code[is.na(by_code)]
        base <- if ("canonical_base" %in% names(df)) df$canonical_base else rep(NA_character_, nrow(df))
        by_base <- c(C = "5mC", A = "m6A")[base]
        type <- ifelse(modified, by_code, ifelse(is.na(by_base), "canonical", by_base))
    } else {
        ## extract full: one row per tested base and modification, with its probability
        code <- df$mod_code
        type <- unname(.modkit_codes[code])
        type[is.na(type)] <- code[is.na(type)]
        prob <- as.numeric(df$mod_qual)
        modified <- prob >= min_prob
    }
    strand <- if ("ref_strand" %in% names(df)) df$ref_strand else "*"
    calls <- data.frame(chr = df$chrom, start = pos + 1, end = pos + 1, strand = strand,
                        read_id = df$read_id, type = unname(type), prob = prob, modified = modified,
                        HP = NA_integer_, stringsAsFactors = FALSE)
    ## a read spans its alignment when the table says so, otherwise its first to last call
    if (all(c("alignment_start", "alignment_end") %in% names(df))) {
        r <- df[!duplicated(df$read_id), , drop = FALSE]
        reads <- data.frame(read_id = r$read_id, chr = r$chrom, start = as.numeric(r$alignment_start) + 1,
                            end = as.numeric(r$alignment_end), strand = strand[!duplicated(df$read_id)],
                            HP = NA_integer_, stringsAsFactors = FALSE)
    } else {
        s <- split(calls$start, calls$read_id)
        first <- calls[!duplicated(calls$read_id), , drop = FALSE]
        reads <- data.frame(read_id = names(s), chr = first$chr[match(names(s), first$read_id)],
                            start = vapply(s, min, 0), end = vapply(s, max, 0),
                            strand = first$strand[match(names(s), first$read_id)], HP = NA_integer_,
                            stringsAsFactors = FALSE)
    }
    list(calls = .sm_to_granges(calls), reads = reads, n_unplaced = n_unplaced)
}

.sm_to_granges <- function(d) {
    if (is.null(d) || !nrow(d)) {
        return(GRanges(read_id = character(0), type = character(0), prob = numeric(0),
                       modified = logical(0), HP = integer(0)))
    }
    d$strand[!d$strand %in% c("+", "-")] <- "*"
    GRanges(d$chr, IRanges(d$start, d$end), strand = d$strand, read_id = d$read_id, type = d$type,
            prob = d$prob, modified = d$modified, HP = d$HP)
}

#' Read a modkit pileup bedMethyl file as bmData
#'
#' The summarised level: one row per position, `Cov` = valid coverage (`Nvalid_cov`) and
#' `Methylation` = fraction modified (percent / 100), the value columns of the bundled
#' `demo_bmdata`, so [getBmMatrix()] and [plotBmProf()] work on the result.
#'
#' @param file a bedMethyl file from `modkit pileup` (plain or gzipped).
#' @param mod modification code to keep (`"m"` for 5mC, `"h"` for 5hmC, `"a"` for 6mA); `NULL`
#'   keeps all and requires that there is only one.
#' @param sampleName sample name; the file name by default.
#' @return a `bmData`.
#' @examples
#' f <- tempfile(fileext = ".bed")
#' writeLines(c(
#'     "chr1 99 100 m 10 + 99 100 255,0,0 10 80.00 8 2 0 0 0 0 0",
#'     "chr1 149 150 m 5 + 149 150 255,0,0 5 20.00 1 4 0 0 0 0 0"
#' ), f)
#' readBedMethyl(f, mod = "m", sampleName = "s1")
#' @export
readBedMethyl <- function(file, mod = NULL, sampleName = NULL) {
    df <- utils::read.table(file, header = FALSE, sep = "", colClasses = "character", comment.char = "",
                            quote = "", fill = TRUE)
    if (ncol(df) < 11) stop("expected at least 11 columns (modkit pileup bedMethyl).")
    code <- sub(",.*", "", df[[4]])
    if (is.null(mod)) {
        if (length(unique(code)) > 1) stop("several modification codes (", paste(unique(code), collapse = ", "),
                                          "); choose one with `mod`.")
    } else {
        df <- df[code %in% mod, , drop = FALSE]
        if (!nrow(df)) stop("no rows with modification code ", paste(mod, collapse = ", "), ".")
    }
    if (is.null(sampleName)) sampleName <- sub("\\.(bed|bedmethyl)(\\.gz)?$", "", basename(file))
    d <- data.frame(chr = df[[1]], pos = as.numeric(df[[2]]) + 1, Cov = as.numeric(df[[10]]),
                    Methylation = as.numeric(df[[11]]) / 100, stringsAsFactors = FALSE)
    d <- d[!duplicated(d[, c("chr", "pos")]), , drop = FALSE]
    makeBmDataFromData(data = list(d), sampleNames = sampleName)
}

## does the table list every candidate base (calls), or only modified ones (positives)?
## does the table list unmodified calls? `ft extract` keeps only calls at or above its ML filter
## (125 of 255 by default), so a fibertools table never does, even though calls of 125-127 fall
## under min_prob = 0.5
.sm_lists_negatives <- function(x) {
    if (identical(metadata(x)$modSource$format, "fibertools")) return(FALSE)
    any(!x$modified, na.rm = TRUE)
}

#' Summarise per-read calls to bmData
#'
#' Counts, for each position with a call of `type`, how many reads cover it (`Cov`) and the
#' fraction of them modified (`Methylation`). When the tool lists every tested base (modkit),
#' coverage is the number of calls at the position; when it lists only calls above a threshold
#' (fibertools: m6A and 5mC), coverage is the number of reads spanning the position -- for 5mC
#' and 5hmC only reads of the strand that gave calls there (PacBio calls CpGs on the read's own
#' strand, at the C on `+` reads and the G on `-` reads), for m6A reads of both strands (Fiber-seq
#' reads carry m6A of both strands). Positions without any listed call are absent.
#'
#' @param x per-read calls from [readModCalls()] or [readBaseMod()].
#' @param type a base-level type, e.g. `"5mC"` or `"m6A"`.
#' @param coverage `"auto"` (reads for fibertools tables; otherwise calls when unmodified calls
#'   are present, else reads), `"calls"` or `"reads"`.
#' @param sampleName sample name.
#' @param BSgenome Optional `BSgenome` object, package name, or `DNAStringSet` reference sequence.
#'   When supplied for positive-only formats (such as `fibertools`), evaluates **all** covered
#'   canonical reference motif positions (`CG` for `5mC`/`5hmC`; `A`/`T` for `m6A`) across read
#'   spans, recording `Methylation = 0` at covered unmodified sites instead of dropping them.
#' @return a `baseModData` (`bmData`) with `Cov` and `Methylation`.
#' @export
summarizeModCalls <- function(x, type = "5mC", coverage = c("auto", "calls", "reads"),
                              sampleName = "sample", BSgenome = NULL) {
    coverage <- match.arg(coverage)
    if (!type %in% .sm_base_types && !type %in% x$type) stop("`type` must be a base-level call type in `x`.")
    y <- x[x$type == type]
    if (!length(y) && is.null(BSgenome)) stop("no calls of type ", type, ".")
    if (coverage == "auto") coverage <- if (length(y) && .sm_lists_negatives(y)) "calls" else "reads"

    if (!is.null(BSgenome)) {
        reads <- metadata(x)$reads
        if (is.null(reads) || !nrow(reads)) stop("`metadata(x)$reads` is required for `BSgenome` normalization.")
        rg <- GRanges(reads$chr, IRanges(reads$start, reads$end))
        ref_pos <- .ref_motif_positions(BSgenome, rg, type = type)
        if (!length(ref_pos)) stop("no reference motif sites found within read spans for type ", type, ".")
        cov <- GenomicRanges::countOverlaps(ref_pos, rg, ignore.strand = TRUE)
        keep_cov <- cov > 0L
        ref_pos <- ref_pos[keep_cov]
        cov <- cov[keep_cov]
        nmod <- integer(length(ref_pos))
        y_mod <- y[!is.na(y$modified) & y$modified]
        if (length(y_mod)) {
            y_chr <- as.character(GenomicRanges::seqnames(y_mod))
            y_pos <- GenomicRanges::start(y_mod)
            if (type %in% c("5mC", "5hmC")) {
                is_minus <- as.character(GenomicRanges::strand(y_mod)) == "-"
                canon_pos <- ifelse(is_minus, pmax(1L, y_pos - 1L), y_pos)
                y_gr <- GRanges(y_chr, IRanges(canon_pos, width = 1L))
                on_ref <- IRanges::overlapsAny(y_gr, ref_pos, ignore.strand = TRUE)
                if (any(!on_ref)) {
                    y_sh <- GRanges(y_chr[!on_ref], IRanges(pmax(1L, y_pos[!on_ref] - 1L), width = 1L))
                    sh_ok <- IRanges::overlapsAny(y_sh, ref_pos, ignore.strand = TRUE)
                    canon_pos[!on_ref][sh_ok] <- pmax(1L, y_pos[!on_ref][sh_ok] - 1L)
                    on_ref[!on_ref] <- sh_ok
                }
                uk <- !duplicated(paste(y_mod$read_id[on_ref], y_chr[on_ref], canon_pos[on_ref], sep = "\r"))
                hit_gr <- GRanges(y_chr[on_ref][uk], IRanges(canon_pos[on_ref][uk], width = 1L))
                nmod <- GenomicRanges::countOverlaps(ref_pos, hit_gr, ignore.strand = TRUE)
            } else {
                uk <- !duplicated(paste(y_mod$read_id, y_chr, y_pos, sep = "\r"))
                hit_gr <- GRanges(y_chr[uk], IRanges(y_pos[uk], width = 1L))
                nmod <- GenomicRanges::countOverlaps(ref_pos, hit_gr, ignore.strand = TRUE)
            }
        }
        d <- data.frame(chr = as.character(GenomicRanges::seqnames(ref_pos)),
                        pos = GenomicRanges::start(ref_pos),
                        Cov = as.numeric(cov),
                        Methylation = pmin(1.0, as.numeric(nmod) / as.numeric(cov)),
                        stringsAsFactors = FALSE)
        return(baseModData(makeBmDataFromData(data = list(d), sampleNames = sampleName)))
    }

    key <- paste(as.character(GenomicRanges::seqnames(y)), GenomicRanges::start(y), sep = ":")
    pos <- y[!duplicated(key)]
    nmod <- as.vector(tapply(y$modified, factor(key, levels = unique(key)), sum))
    if (coverage == "calls") {
        cov <- as.vector(table(factor(key, levels = unique(key))))
    } else {
        reads <- metadata(x)$reads
        rg <- GRanges(reads$chr, IRanges(reads$start, reads$end))
        if (type == "m6A" || !all(reads$strand %in% c("+", "-"))) {
            cov <- GenomicRanges::countOverlaps(pos, rg, ignore.strand = TRUE)
        } else {
            ks <- unique(paste(key, as.character(GenomicRanges::strand(y))))
            ku <- key[!duplicated(key)]
            cov <- (paste(ku, "+") %in% ks) * GenomicRanges::countOverlaps(pos, rg[reads$strand == "+"], ignore.strand = TRUE) +
                (paste(ku, "-") %in% ks) * GenomicRanges::countOverlaps(pos, rg[reads$strand == "-"], ignore.strand = TRUE)
        }
    }
    d <- data.frame(chr = as.character(GenomicRanges::seqnames(pos)), pos = GenomicRanges::start(pos),
                    Cov = cov, Methylation = nmod / cov, stringsAsFactors = FALSE)
    baseModData(makeBmDataFromData(data = list(d), sampleNames = sampleName))
}

#' Per-read values over regions
#'
#' One value per read and region, for reads that span the whole region (`NA` otherwise): for an
#' interval type (`"msp"`, `"nuc"`) the fraction of the region the read covers with it (with
#' `fire_only = TRUE`, only MSPs that are FIREs); for a base-level type the fraction of calls
#' modified when the table lists unmodified calls (modkit), otherwise (fibertools) modified calls
#' per kb.
#'
#' @param x per-read calls from [readModCalls()].
#' @param regions a `GRanges`; names, if present, become column names.
#' @param type call type.
#' @param fire_only for `type = "msp"`, count only FIREs.
#' @return a numeric matrix, reads by regions.
#' @export
modReadMatrix <- function(x, regions, type = "msp", fire_only = FALSE) {
    reads <- metadata(x)$reads
    rg <- GRanges(reads$chr, IRanges(reads$start, reads$end))
    y <- x[x$type == type]
    if (type == "msp" && fire_only) y <- y[!is.na(y$modified) & y$modified]
    interval <- type %in% .sm_interval_types
    negatives <- !interval && .sm_lists_negatives(y)
    m <- matrix(NA_real_, nrow = length(rg), ncol = length(regions),
                dimnames = list(reads$read_id, if (is.null(names(regions))) as.character(regions) else names(regions)))
    ## (read i, region j) pairs where the read spans the whole region; values come from overlap
    ## joins keyed by read id and region (a per-read loop took hours on a real 120-kb window)
    sp <- findOverlaps(regions, rg, type = "within", ignore.strand = TRUE)
    if (!length(sp)) return(m)
    si <- subjectHits(sp)
    sj <- queryHits(sp)
    key <- paste(reads$read_id[si], sj, sep = "\r")
    rw <- GenomicRanges::width(regions)
    agg <- function(v, k, f) {
        if (!length(v)) return(stats::setNames(numeric(0), character(0)))
        a <- tapply(v, k, f)
        stats::setNames(as.vector(a), names(a))
    }
    if (interval) {
        yr <- unlist(GenomicRanges::reduce(split(GenomicRanges::granges(y), y$read_id), ignore.strand = TRUE))
        ov <- findOverlaps(yr, regions, ignore.strand = TRUE)
        q <- queryHits(ov)
        s <- subjectHits(ov)
        w <- pmin(GenomicRanges::end(yr)[q], GenomicRanges::end(regions)[s]) -
            pmax(GenomicRanges::start(yr)[q], GenomicRanges::start(regions)[s]) + 1
        v <- agg(w, paste(names(yr)[q], s, sep = "\r"), sum)[key]
        v[is.na(v)] <- 0
        m[cbind(si, sj)] <- v / rw[sj]
    } else {
        ov <- findOverlaps(y, regions, ignore.strand = TRUE)
        k <- paste(y$read_id[queryHits(ov)], subjectHits(ov), sep = "\r")
        mod <- y$modified[queryHits(ov)]
        if (negatives) {
            m[cbind(si, sj)] <- agg(mod, k, mean)[key]
        } else {
            v <- agg(mod, k, sum)[key]
            v[is.na(v)] <- 0
            m[cbind(si, sj)] <- 1000 * v / rw[sj]
        }
    }
    m
}

#' Do two regions open on the same molecules?
#'
#' For the reads that span both regions, whether each region is open (or modified) on that read
#' -- value of [modReadMatrix()] at least `cutoff` -- crossed in a 2-by-2 table and tested with
#' Fisher's exact test. A positive association means the two regions tend to open together on
#' the same molecule, which a bulk profile cannot show.
#'
#' Molecules differ in how much of them is open or labelled at all (e.g. uneven m6A labelling
#' in Fiber-seq): a read with many MSPs everywhere is more likely to be open at both regions,
#' which makes unrelated regions look co-open. On real COLO829BL Fiber-seq, 7 of 44 pairs of
#' FIRE elements were positive by the unadjusted test and 23% of distance-matched non-FIRE
#' pairs as well. `adjust = "read"` tests the association given each read's overall openness
#' (its fraction covered by `type`, or for a base-level type its modified fraction or
#' modifications per kb): by logistic regression of region 2 on region 1 and the covariate
#' (`method = "logistic"`), or by a Cochran-Mantel-Haenszel test stratified by quantiles of the
#' covariate (`method = "cmh"`). By default the covariate leaves out the two regions
#' (`covariate = "outside"`), so it does not contain the outcome; `"all"` uses the whole read;
#' a numeric vector named by read id gives any other per-read covariate. The unadjusted table,
#' odds ratio and p-value are always returned; `adjust = "read"` is the default so raw
#' fiber-level openness confounding is adjusted out of the box, and explicitly requesting
#' `adjust = "none"` emits an advisory warning recommending [modControlPairs()].
#'
#' The adjustment is only as good as the covariate: a noisy measure of a read's openness leaves
#' part of the confounding (too many positives), a strongly predictive one can over-adjust. The
#' recommended check is therefore the same test on distance-matched control pairs -- regions at
#' the same distances that are not expected to open together (e.g. away from any peak) --
#' counted the same way: report the rate of positive pairs among the controls next to the rate
#' among the pairs of interest, unadjusted and adjusted. [modControlPairs()] draws such pairs
#' and [modCooccurrenceTable()] tests both sets and gives the two rates. No generic adjustment
#' was calibrated on a simulated null, so the adjusted p-value alone does not show that two
#' regions are co-open. A per-read covariate computed elsewhere (e.g. openness outside all
#' elements of a locus) can be given as `covariate`.
#'
#' @param x per-read calls from [readModCalls()].
#' @param region1,region2 `GRanges` of length one.
#' @param type,fire_only passed to [modReadMatrix()].
#' @param cutoff value at or above which a region counts as open on a read.
#' @param adjust `"read"` (default; adjust for each read's overall openness) or `"none"`
#'   (unadjusted Fisher test; emits an advisory warning recommending `modControlPairs()`).
#' @param method with `adjust = "read"`: `"logistic"` or `"cmh"`.
#' @param covariate with `adjust = "read"`: `"outside"` (the read outside the two regions),
#'   `"all"` (the whole read), or a numeric vector named by read id.
#' @param strata number of quantile strata of the covariate for `method = "cmh"`.
#' @return a list with `table`, `n_reads`, `odds_ratio` and `p_value` (`NA` when fewer than 2
#'   reads span both regions or a margin is empty), and `adjust`; with `adjust = "read"` also
#'   `adj_odds_ratio` and `adj_p_value` (conditional on the covariate), `adjust_method` and
#'   `covariate` (how it was made, and its median and IQR over the reads tested).
#' @seealso [modControlPairs()], [modCooccurrenceTable()]
#' @export
modCooccurrence <- function(x, region1, region2, type = "msp", fire_only = FALSE, cutoff = 0.5,
                            adjust = c("read", "none"), method = c("logistic", "cmh"),
                            covariate = "outside", strata = 4) {
    adjust <- match.arg(adjust)
    method <- match.arg(method)
    if (adjust == "none" && !isTRUE(getOption("epiSeeker.suppress_unadjusted_cooc_warning"))) {
        warning("`adjust = \"none\"` is strongly confounded by per-read openness (18-33% empirical / ~98% simulated false positives); use `adjust = \"read\"` and benchmark against `modControlPairs()`.",
                call. = FALSE)
    }
    x <- x[x$type == type]  # once, for both the matrix and the covariate (metadata is kept)
    m <- modReadMatrix(x, c(region1, region2), type = type, fire_only = fire_only)
    ok <- stats::complete.cases(m)
    a <- factor(m[ok, 1] >= cutoff, levels = c(TRUE, FALSE), labels = c("open", "closed"))
    b <- factor(m[ok, 2] >= cutoff, levels = c(TRUE, FALSE), labels = c("open", "closed"))
    tab <- table(region1 = a, region2 = b)
    res <- list(table = tab, n_reads = sum(ok), odds_ratio = NA_real_, p_value = NA_real_, adjust = adjust)
    testable <- sum(ok) >= 2 && all(rowSums(tab) > 0) && all(colSums(tab) > 0)
    if (testable) {
        ft <- stats::fisher.test(tab)
        res$odds_ratio <- unname(ft$estimate)
        res$p_value <- ft$p.value
    }
    if (adjust == "none") return(res)

    if (is.numeric(covariate)) {
        if (is.null(names(covariate))) stop("a numeric `covariate` must be named by read id.")
        cv <- unname(covariate[rownames(m)[ok]])
        cv_desc <- "given by the user"
    } else {
        covariate <- match.arg(covariate, c("outside", "all"))
        exclude <- if (covariate == "outside") c(region1, region2) else NULL
        cv <- .sm_read_openness(x, type, fire_only, exclude)[rownames(m)[ok]]
        cv_desc <- paste0(if (.sm_is_interval(type)) "fraction of the read covered by " else
            "per-read level of ", type, if (fire_only) " (FIREs only)", ", ",
            if (covariate == "outside") "outside the two regions" else "whole read")
    }
    res$adjust_method <- method
    res$covariate <- list(how = cv_desc, median = stats::median(cv, na.rm = TRUE),
                          IQR = stats::quantile(cv, c(0.25, 0.75), na.rm = TRUE, names = FALSE))
    res$adj_odds_ratio <- NA_real_
    res$adj_p_value <- NA_real_
    o1 <- a == "open"
    o2 <- b == "open"
    use <- !is.na(cv)
    if (!testable || sum(use) < 3) return(res)
    if (method == "logistic") {
        f <- suppressWarnings(stats::glm(o2[use] ~ o1[use] + cv[use], family = stats::binomial()))
        cf <- summary(f)$coefficients
        if ("o1[use]TRUE" %in% rownames(cf)) {
            res$adj_odds_ratio <- exp(cf["o1[use]TRUE", 1])
            res$adj_p_value <- cf["o1[use]TRUE", 4]
        }
    } else {
        br <- unique(stats::quantile(cv[use], seq(0, 1, length.out = strata + 1), names = FALSE))
        st <- if (length(br) > 1) cut(cv[use], br, include.lowest = TRUE) else factor(rep(1, sum(use)))
        t3 <- table(factor(o1[use], c(TRUE, FALSE)), factor(o2[use], c(TRUE, FALSE)), st)
        t3 <- t3[, , apply(t3, 3, sum) > 1, drop = FALSE]
        if (dim(t3)[3] >= 1) {
            mh <- tryCatch(stats::mantelhaen.test(t3), error = function(e) NULL)
            if (!is.null(mh)) {
                res$adj_odds_ratio <- unname(mh$estimate)
                res$adj_p_value <- mh$p.value
            }
        }
    }
    res
}

#' Distance-matched control pairs of regions
#'
#' For each pair of regions (`region1[i]`, `region2[i]`), draws `n` control pairs at the same
#' distance and on the same side, inside `window` and at least `gap` bp away from every range of
#' `exclude` (typically all peaks of the locus). Testing the control pairs the same way as the
#' pairs of interest -- see [modCooccurrenceTable()] -- gives the rate of "co-open" calls among
#' pairs that are not expected to open together.
#'
#' This is the recommended check for [modCooccurrence()]: molecules differ in how much of them
#' is open or labelled, which makes unrelated regions look co-open, and no generic adjustment is
#' calibrated. On a simulated null with a strong per-read confound, the per-read covariate of
#' `adjust = "read"` (logistic or CMH) left 7-19% false positives at a nominal 2.5%, and a
#' permutation test conditional on the read and position margins up to 61%; only the true
#' (unobservable) per-read openness gave the nominal rate. On COLO829BL Fiber-seq, 23% of distance-matched
#' control pairs were positive unadjusted, 2% with `adjust = "read"` (median adjusted odds ratio
#' 0.23: over-adjusted).
#'
#' The distance of a pair is the distance between the centres of its two regions. For every
#' pair, all placements allowed by `window`, `exclude` and `gap` are listed and `n` of them are
#' drawn uniformly without replacement, so a pair with fewer than `n` allowed placements is an
#' error rather than a silent shortfall. Coordinates are integers: the centre distance of a
#' control pair is that of its pair to within 0.5 bp (equal when the distance is a whole number
#' and the two widths are both even or both odd). Control pairs of different pairs may overlap.
#'
#' @param region1,region2 `GRanges` of the same length; pair `i` is `region1[i]` and
#'   `region2[i]`, on the same chromosome.
#' @param window `GRanges`; the controls of a pair are drawn inside the range that overlaps its
#'   `region1`.
#' @param exclude `GRanges` the controls keep away from, e.g. all peaks (FIRE peaks, ChIP peaks)
#'   of the locus. By default the regions of the pairs themselves.
#' @param n number of control pairs per pair.
#' @param width width of every control region; `NULL` gives each control region the width of
#'   the region it stands for.
#' @param gap minimum number of bp between a control region and any range of `exclude`.
#' @param seed if not `NULL`, the controls are drawn after `set.seed(seed)` and the caller's
#'   random number state is restored afterwards.
#' @return a `data.frame`, one row per control pair: `pair_id` (index of the pair, or the name
#'   of `region1[i]`), `control` (1 to `n`), `seqnames`, `start1`, `end1`, `start2`, `end2`
#'   (1-based, inclusive), `distance` (the centre distance of the pair, as given) and
#'   `n_allowed` (number of placements the controls of that pair were drawn from).
#' @seealso [modCooccurrenceTable()], [modCooccurrence()]
#' @examples
#' r1 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(10001, 30001), width = 300))
#' r2 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(14001, 31501), width = 300))
#' peaks <- c(r1, r2)
#' modControlPairs(r1, r2, window = GenomicRanges::GRanges("chr1:1-60000"),
#'                 exclude = peaks, n = 3, seed = 1)
#' @export
modControlPairs <- function(region1, region2, window,
                            exclude = c(GenomicRanges::granges(region1), GenomicRanges::granges(region2)),
                            n = 5, width = NULL, gap = 1000, seed = NULL) {
    if (!methods::is(region1, "GRanges") || !methods::is(region2, "GRanges") || !methods::is(window, "GRanges"))
        stop("`region1`, `region2` and `window` must be GRanges.")
    if (length(region1) != length(region2)) stop("`region1` and `region2` must have the same length (one pair per element).")
    if (!length(region1)) stop("no pairs given.")
    chr <- as.character(GenomicRanges::seqnames(region1))
    if (any(chr != as.character(GenomicRanges::seqnames(region2))))
        stop("each pair must be on one chromosome; pairs ", .sm_ids(which(chr != as.character(GenomicRanges::seqnames(region2)))), " are not.")
    n <- as.integer(n)
    if (length(n) != 1 || is.na(n) || n < 1) stop("`n` must be a positive whole number.")
    if (length(gap) != 1 || is.na(gap) || gap < 0) stop("`gap` must be a non-negative number.")
    if (!is.null(width) && (length(width) != 1 || is.na(width) || width < 1)) stop("`width` must be NULL or one positive number.")
    if (is.null(exclude)) exclude <- GRanges()
    ids <- if (is.null(names(region1))) as.character(seq_along(region1)) else names(region1)
    w1 <- if (is.null(width)) GenomicRanges::width(region1) else rep(as.integer(width), length(region1))
    w2 <- if (is.null(width)) GenomicRanges::width(region2) else rep(as.integer(width), length(region2))
    cen <- function(g) (GenomicRanges::start(g) + GenomicRanges::end(g)) / 2
    d <- cen(region2) - cen(region1)
    ## the window of each pair: the range overlapping its region1
    win <- findOverlaps(region1, window, ignore.strand = TRUE, select = "first")
    if (anyNA(win)) stop("no `window` range overlaps `region1` of pairs ", .sm_ids(ids[is.na(win)]), ".")
    if (!is.null(seed)) {
        genv <- globalenv()
        old <- if (exists(".Random.seed", envir = genv, inherits = FALSE)) get(".Random.seed", envir = genv) else NULL
        on.exit(if (is.null(old)) rm(".Random.seed", envir = genv) else assign(".Random.seed", old, envir = genv), add = TRUE)
        set.seed(seed)
    }
    ex <- exclude[as.character(GenomicRanges::seqnames(exclude)) %in% chr]
    out <- vector("list", length(region1))
    short <- integer(0)
    n_allowed <- numeric(length(region1))
    for (i in seq_along(region1)) {
        ## place the left region at sL; the right one starts at sL + off
        left_first <- d[i] >= 0
        wL <- if (left_first) w1[i] else w2[i]
        wR <- if (left_first) w2[i] else w1[i]
        off <- round(abs(d[i]) - (wR - wL) / 2)
        W1 <- GenomicRanges::start(window)[win[i]]
        W2 <- GenomicRanges::end(window)[win[i]]
        lo <- max(W1, W1 - off)
        hi <- min(W2 - wL + 1, W2 - off - wR + 1)
        ok <- if (hi >= lo) IRanges(lo, hi) else IRanges()
        e <- ex[as.character(GenomicRanges::seqnames(ex)) == chr[i]]
        if (length(ok) && length(e)) {
            a <- GenomicRanges::start(e)
            b <- GenomicRanges::end(e)
            ## a region at s keeps `gap` bp from [a, b] unless s is in [a - gap - w + 1, b + gap]
            bad <- IRanges(c(a - gap - wL + 1, a - gap - wR + 1 - off), c(b + gap, b + gap - off))
            ok <- IRanges::setdiff(ok, IRanges::reduce(bad))
        }
        tot <- sum(as.numeric(IRanges::width(ok)))
        n_allowed[i] <- tot
        if (tot < n) {
            short <- c(short, i)
            next
        }
        k <- sample.int(tot, n)  # without replacement, uniform over the allowed placements
        cw <- cumsum(as.numeric(IRanges::width(ok)))
        j <- findInterval(k - 1, cw) + 1
        sL <- IRanges::start(ok)[j] + (k - (cw[j] - IRanges::width(ok)[j])) - 1
        sR <- sL + off
        s1 <- if (left_first) sL else sR
        s2 <- if (left_first) sR else sL
        out[[i]] <- data.frame(pair_id = ids[i], control = seq_len(n), seqnames = chr[i],
                               start1 = s1, end1 = s1 + w1[i] - 1, start2 = s2, end2 = s2 + w2[i] - 1,
                               distance = abs(d[i]), n_allowed = tot, stringsAsFactors = FALSE)
    }
    if (length(short)) {
        stop("not enough room for ", n, " control pairs (", gap, " bp from `exclude`, inside `window`) for ",
             length(short), " pair(s): ",
             paste0("pair ", utils::head(ids[short], 10), " (", utils::head(n_allowed[short], 10), " placements)", collapse = ", "),
             if (length(short) > 10) ", ...", ". Use a larger window, a smaller `gap` or `n`, or drop these pairs.")
    }
    res <- do.call(rbind, out)
    rownames(res) <- NULL
    res
}

.sm_ids <- function(x) paste0(utils::head(x, 10), collapse = ", ")

#' Co-occurrence for pairs of interest and their control pairs, in one table
#'
#' Runs [modCooccurrence()] on every pair of interest and on every control pair from
#' [modControlPairs()], and returns one row per pair with the rate of positive pairs in each set.
#' The control rate is the empirical baseline: how often the same test calls pairs co-open that
#' are not expected to open together. Report it next to the rate among the pairs of interest.
#'
#' No generic adjustment for per-read openness is calibrated (see [modControlPairs()]): neither
#' `adjust = "read"` (logistic or CMH) nor a margin-preserving permutation gave the nominal
#' false-positive rate on a simulated null. A rate among the pairs of interest well above the
#' control rate is evidence of same-molecule co-opening at the locus; a similar rate is not.
#'
#' @param x per-read calls from [readModCalls()].
#' @param region1,region2 `GRanges` of the same length: the pairs of interest.
#' @param controls `NULL`, or a `data.frame` from [modControlPairs()].
#' @param type call type, passed to [modCooccurrence()].
#' @param alpha a pair is positive when its odds ratio is above 1 and its p-value below `alpha`
#'   (the adjusted ones with `adjust = "read"`).
#' @param ... passed to [modCooccurrence()]: `fire_only`, `cutoff`, `adjust`, `method`,
#'   `covariate`, `strata`.
#' @return a `data.frame`, one row per pair: `set` (`"pairs"` or `"control"`), `pair_id`,
#'   `control` (`NA` for the pairs of interest), `seqnames`, `start1`, `end1`, `start2`, `end2`,
#'   `distance` (between the centres), `n_reads`, `odds_ratio`, `p_value`, with
#'   `adjust = "read"` also `adj_odds_ratio` and `adj_p_value`, and `positive` (`NA` when the
#'   pair cannot be tested). `attr(, "summary")` has one row per set: `n_pairs`, `n_testable`,
#'   `n_positive` and `rate` (`n_positive / n_testable`).
#' @seealso [modControlPairs()], [modCooccurrence()]
#' @export
modCooccurrenceTable <- function(x, region1, region2, controls = NULL, type = "msp", alpha = 0.05, ...) {
    if (length(region1) != length(region2)) stop("`region1` and `region2` must have the same length (one pair per element).")
    args <- list(...)
    if (is.null(args$adjust)) args$adjust <- "read"
    args$adjust <- match.arg(args$adjust, c("read", "none"))
    adjusted <- args$adjust == "read"
    if (!adjusted && is.null(controls)) {
        warning("`adjust = \"none\"` without `controls` from `modControlPairs()` is strongly confounded by per-read openness; use `adjust = \"read\"` and supply `modControlPairs()`.",
                call. = FALSE)
    }
    old_opt <- options(epiSeeker.suppress_unadjusted_cooc_warning = TRUE)
    on.exit(options(old_opt), add = TRUE)
    x <- x[x$type == type]  # once for all pairs (metadata is kept)
    cen <- function(g) (GenomicRanges::start(g) + GenomicRanges::end(g)) / 2
    np <- length(region1)
    tab <- data.frame(set = rep("pairs", np),
                      pair_id = if (is.null(names(region1))) as.character(seq_len(np)) else names(region1),
                      control = rep(NA_integer_, np), seqnames = as.character(GenomicRanges::seqnames(region1)),
                      start1 = GenomicRanges::start(region1), end1 = GenomicRanges::end(region1),
                      start2 = GenomicRanges::start(region2), end2 = GenomicRanges::end(region2),
                      distance = abs(cen(region2) - cen(region1)), stringsAsFactors = FALSE)
    if (!is.null(controls)) {
        need <- c("pair_id", "control", "seqnames", "start1", "end1", "start2", "end2", "distance")
        if (!is.data.frame(controls) || !all(need %in% names(controls)))
            stop("`controls` must be a data.frame from modControlPairs().")
        cc <- controls[, need]
        cc$pair_id <- as.character(cc$pair_id)
        tab <- rbind(tab, data.frame(set = "control", cc, stringsAsFactors = FALSE))
    }
    one <- function(r) {
        g1 <- GRanges(tab$seqnames[r], IRanges(tab$start1[r], tab$end1[r]))
        g2 <- GRanges(tab$seqnames[r], IRanges(tab$start2[r], tab$end2[r]))
        co <- do.call(modCooccurrence, c(list(x, g1, g2, type = type), args))
        v <- c(n_reads = co$n_reads, odds_ratio = co$odds_ratio, p_value = co$p_value)
        if (adjusted) v <- c(v, adj_odds_ratio = co$adj_odds_ratio, adj_p_value = co$adj_p_value)
        v
    }
    st <- do.call(rbind, lapply(seq_len(nrow(tab)), one))
    tab <- cbind(tab, as.data.frame(st))
    or <- if (adjusted) tab$adj_odds_ratio else tab$odds_ratio
    p <- if (adjusted) tab$adj_p_value else tab$p_value
    tab$positive <- ifelse(is.na(or) | is.na(p), NA, or > 1 & p < alpha)
    sets <- unique(tab$set)
    sm <- data.frame(set = sets,
                     n_pairs = vapply(sets, function(s) sum(tab$set == s), 0L),
                     n_testable = vapply(sets, function(s) sum(!is.na(tab$positive[tab$set == s])), 0L),
                     n_positive = vapply(sets, function(s) sum(tab$positive[tab$set == s], na.rm = TRUE), 0L),
                     row.names = NULL, stringsAsFactors = FALSE)
    sm$rate <- ifelse(sm$n_testable > 0, sm$n_positive / sm$n_testable, NA_real_)
    attr(tab, "summary") <- sm
    tab
}

.sm_is_interval <- function(type) type %in% .sm_interval_types

## Overall openness of every read: for an interval type the fraction of the read covered by it,
## for a base-level type the modified fraction (tables listing unmodified calls) or modifications
## per kb. `exclude` (GRanges) is left out of both numerator and denominator. When the calls
## were read for a region only, the read is clipped to that region.
.sm_read_openness <- function(x, type, fire_only = FALSE, exclude = NULL) {
    reads <- metadata(x)$reads
    ids <- reads$read_id
    ## each read as its own sequence, so overlaps are only ever within a read
    per_read <- function(g) {
        g <- GenomicRanges::granges(g)
        k <- which(as.character(GenomicRanges::seqnames(g))[rep(seq_along(g), each = length(ids))] ==
                       rep(reads$chr, length(g)))
        gi <- (k - 1) %/% length(ids) + 1
        ri <- (k - 1) %% length(ids) + 1
        GRanges(ids[ri], IRanges(GenomicRanges::start(g)[gi], GenomicRanges::end(g)[gi]))
    }
    rr <- GRanges(ids, IRanges(reads$start, reads$end))
    reg <- metadata(x)$modSource$region
    if (!is.null(reg)) rr <- GenomicRanges::intersect(rr, per_read(GRanges(reg)), ignore.strand = TRUE)
    if (!is.null(exclude)) rr <- GenomicRanges::setdiff(rr, per_read(exclude), ignore.strand = TRUE)
    sp <- tapply(GenomicRanges::width(rr), factor(as.character(GenomicRanges::seqnames(rr)), levels = ids), sum)
    out <- stats::setNames(as.numeric(sp), ids)
    has_span <- !is.na(out) & out > 0
    y <- x[x$type == type]
    if (type == "msp" && fire_only) y <- y[!is.na(y$modified) & y$modified]
    yr <- GRanges(y$read_id, IRanges(GenomicRanges::start(y), GenomicRanges::end(y)))
    rf <- function(v) factor(v, levels = ids)
    if (.sm_is_interval(type)) {
        iv <- GenomicRanges::intersect(GenomicRanges::reduce(yr), rr, ignore.strand = TRUE)
        num <- tapply(GenomicRanges::width(iv), rf(as.character(GenomicRanges::seqnames(iv))), sum)
        num[is.na(num)] <- 0
        val <- as.numeric(num) / out
    } else {
        inside <- overlapsAny(yr, rr, ignore.strand = TRUE)
        if (.sm_lists_negatives(y)) {
            val <- as.numeric(tapply(y$modified[inside], rf(y$read_id[inside]), mean))
        } else {
            num <- tapply(y$modified[inside], rf(y$read_id[inside]), sum)
            num[is.na(num)] <- 0
            val <- 1000 * as.numeric(num) / out
        }
    }
    val[!has_span] <- NA_real_
    stats::setNames(val, ids)
}

#' Plot single-molecule modification reads over a genomic region
#'
#' Visualizes per-read modification calls from [readModCalls()] (PacBio Fiber-seq, ONT/PacBio
#' `modkit` 5mC/5hmC/m6A, or other long-read chromatin assays) over `region`: one row per read
#' with optional focal sorting (`order_region`), highlight boxes (`highlight`), and multi-track
#' composition via `aplot` (aggregate openness / base-modification summaries, motif hits, and
#' exon-intron gene models via [plotGeneTrack()]).
#'
#' @param x per-read calls from [readModCalls()].
#' @param region a `GRanges` of length one defining the genomic window.
#' @param types call types to draw (e.g. `c("nuc", "msp", "m6A", "5mC")`).
#' @param peaks optional `GRanges` drawn as peak markers above the reads (or on the aggregate track).
#' @param max_reads maximum number of reads to draw (selecting reads covering most of `region`).
#' @param order_by `"start"`, or `"open"` to sort reads by openness/modification level over
#'   `order_region` (or `region` when `order_region` is `NULL`).
#' @param order_region optional `GRanges` of length one used for `order_by = "open"` sorting
#'   (for example, sorting reads across a 4 kb locus by openness at a 450 bp promoter element).
#' @param highlight optional `GRanges` (or length-2 numeric `c(start, end)`) drawn as dashed
#'   highlight band(s) across the read stack and companion tracks.
#' @param show_aggregate logical; if `TRUE`, stacks aggregate binned interval openness (`msp`)
#'   and/or base-level modification fraction (`5mC`) above the read stack using `aplot`.
#' @param aggregate_bin integer bin width in bp for the aggregate interval openness track (default 200).
#' @param motifs optional `GRanges` of motif hits (with optional `motif` metadata column) stacked
#'   as a tick track using `aplot`.
#' @param txdb optional `TxDb` object; when supplied, appends an exon-intron gene track via
#'   [plotGeneTrack()] (`style = "exon"`).
#' @param OrgDb optional `OrgDb` (or package name) passed to [plotGeneTrack()] for gene symbols.
#' @return a `ggplot` object, or an `aplot` composite when companion tracks are requested.
#' @importFrom ggplot2 ggplot aes geom_segment geom_rect geom_point scale_fill_manual scale_colour_manual labs theme_classic theme element_blank
#' @export
plotModReads <- function(x, region, types = c("nuc", "msp", "m6A", "5mC"), peaks = NULL,
                         max_reads = 200, order_by = c("start", "open"),
                         order_region = NULL, highlight = NULL, show_aggregate = FALSE,
                         aggregate_bin = 200L, motifs = NULL, txdb = NULL, OrgDb = NULL) {
    order_by <- match.arg(order_by)
    reads <- metadata(x)$reads
    rg <- GRanges(reads$chr, IRanges(reads$start, reads$end))
    keep <- overlapsAny(rg, region, ignore.strand = TRUE)
    reads <- reads[keep, , drop = FALSE]
    if (!nrow(reads)) stop("no reads overlap `region`.")
    if (nrow(reads) > max_reads) {
        cover <- pmin(reads$end, GenomicRanges::end(region)) - pmax(reads$start, GenomicRanges::start(region))
        reads <- reads[order(-cover, reads$start)[seq_len(max_reads)], , drop = FALSE]
    }
    if (order_by == "open") {
        sort_reg <- if (is.null(order_region)) region else order_region
        sort_type <- if ("msp" %in% types && any(x$type == "msp")) "msp" else types[types %in% unique(x$type)][1]
        if (!is.na(sort_type)) {
            open <- modReadMatrix(x[x$read_id %in% reads$read_id], sort_reg, type = sort_type)
            reads$score <- open[match(reads$read_id, rownames(open)), 1]
            reads <- reads[order(-reads$score, reads$start, na.last = TRUE), , drop = FALSE]
        } else {
            reads <- reads[order(reads$start), , drop = FALSE]
        }
    } else {
        reads <- reads[order(reads$start), , drop = FALSE]
    }
    reads <- utils::head(reads, max_reads)
    reads$y <- seq_len(nrow(reads))
    lo <- GenomicRanges::start(region)
    hi <- GenomicRanges::end(region)
    chr_nm <- as.character(GenomicRanges::seqnames(region))[1]
    y <- x[x$read_id %in% reads$read_id & x$type %in% types & overlapsAny(x, region, ignore.strand = TRUE)]
    d <- as.data.frame(y)
    d$y <- reads$y[match(d$read_id, reads$read_id)]
    d$start <- pmax(d$start, lo)
    d$end <- pmin(d$end, hi)
    ivl <- d[d$type %in% .sm_interval_types, , drop = FALSE]
    ivl$what <- ifelse(ivl$type == "nuc", "nucleosome", ifelse(!is.na(ivl$modified) & ivl$modified, "FIRE", "MSP"))
    pts <- d[d$type %in% .sm_base_types & d$modified %in% TRUE, , drop = FALSE]
    reads$s <- pmax(reads$start, lo)
    reads$e <- pmin(reads$end, hi)

    hl_df <- NULL
    if (!is.null(highlight)) {
        if (is(highlight, "GRanges")) {
            hl <- highlight[overlapsAny(highlight, region, ignore.strand = TRUE)]
            if (length(hl)) hl_df <- data.frame(xmin = pmax(GenomicRanges::start(hl), lo),
                                                xmax = pmin(GenomicRanges::end(hl), hi))
        } else if (is.numeric(highlight) && length(highlight) == 2) {
            hl_df <- data.frame(xmin = max(highlight[1], lo), xmax = min(highlight[2], hi))
        }
    }

    start <- end <- s <- e <- what <- type <- xmin <- xmax <- NULL
    p <- ggplot() +
        geom_segment(data = reads, aes(x = s, xend = e, y = y, yend = y), colour = "grey85", linewidth = 0.25)
    if (nrow(ivl)) {
        p <- p + geom_rect(data = ivl, aes(xmin = start, xmax = end, ymin = y - 0.42, ymax = y + 0.42, fill = what)) +
            scale_fill_manual(values = c(nucleosome = "#9d9d9d", MSP = "#257de0", FIRE = "#08519c"), name = NULL)
    }
    if (nrow(pts)) {
        p <- p + geom_point(data = pts, aes(x = start, y = y, colour = type), size = 0.25, alpha = 0.65, shape = 15) +
            scale_colour_manual(values = c(m6A = "#e6550d", `5mC` = "#7b4fbf", `5hmC` = "#31a354"), name = NULL)
    }
    if (!is.null(hl_df) && nrow(hl_df)) {
        p <- p + geom_rect(data = hl_df, aes(xmin = xmin, xmax = xmax), ymin = -Inf, ymax = Inf,
                           fill = NA, colour = "#f47230", linewidth = 0.35, linetype = "22", inherit.aes = FALSE)
    }
    if (!is.null(peaks) && !show_aggregate) {
        pk <- as.data.frame(peaks[overlapsAny(peaks, region, ignore.strand = TRUE)])
        if (nrow(pk)) {
            top <- nrow(reads) + 1.5
            p <- p + geom_rect(data = pk, aes(xmin = pmax(start, lo), xmax = pmin(end, hi)),
                               ymin = top, ymax = top + 1.5, fill = "black", inherit.aes = FALSE)
        }
    }
    p <- p + scale_x_continuous(limits = c(lo, hi), expand = c(0, 0)) +
        labs(x = paste0(chr_nm, " position"), y = sprintf("%d reads", nrow(reads))) +
        theme_classic() + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

    has_extra <- isTRUE(show_aggregate) || !is.null(motifs) || !is.null(txdb)
    if (!has_extra) return(p)

    ## Build companion tracks and align with aplot
    tracks <- list()
    heights <- numeric(0)
    nox <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                 axis.title.x = element_blank(), axis.line.x = element_blank())
    add_hl <- function(g) {
        if (!is.null(hl_df) && nrow(hl_df)) {
            g <- g + geom_rect(data = hl_df, aes(xmin = xmin, xmax = xmax), ymin = -Inf, ymax = Inf,
                               fill = "#eef3fb", colour = NA, inherit.aes = FALSE)
        }
        g
    }

    if (isTRUE(show_aggregate)) {
        x_win <- x[overlapsAny(x, region, ignore.strand = TRUE)]
        ## 1. Binned MSP openness track if MSP calls exist
        if ("msp" %in% types && any(x_win$type == "msp")) {
            b_st <- seq(lo, hi, by = as.integer(aggregate_bin))
            b_en <- pmin(b_st + as.integer(aggregate_bin) - 1L, hi)
            bins_gr <- GRanges(chr_nm, IRanges(b_st, b_en))
            n_cov <- GenomicRanges::countOverlaps(bins_gr, rg[keep], ignore.strand = TRUE)
            msp_gr <- x_win[x_win$type == "msp"]
            hits <- findOverlaps(bins_gr, msp_gr, ignore.strand = TRUE)
            n_open <- integer(length(bins_gr))
            if (length(hits)) {
                sp_r <- split(msp_gr$read_id[subjectHits(hits)], queryHits(hits))
                n_open[as.integer(names(sp_r))] <- vapply(sp_r, function(v) length(unique(v)), 0L)
            }
            bdf <- data.frame(start = b_st, end = b_en, frac = ifelse(n_cov > 0, n_open / n_cov, NA_real_))
            frac <- NULL
            p_msp <- add_hl(ggplot()) +
                geom_rect(data = bdf[!is.na(bdf$frac), , drop = FALSE],
                          aes(xmin = start, xmax = end, ymin = 0, ymax = frac), fill = "#257de0") +
                scale_x_continuous(limits = c(lo, hi), expand = c(0, 0)) +
                scale_y_continuous(limits = c(0, max(c(0.1, bdf$frac), na.rm = TRUE) * 1.12)) +
                labs(y = "Open
frac.") + theme_classic() + nox
            if (!is.null(peaks)) {
                pk <- as.data.frame(peaks[overlapsAny(peaks, region, ignore.strand = TRUE)])
                if (nrow(pk)) {
                    pk$mid <- (pmax(pk$start, lo) + pmin(pk$end, hi)) / 2
                    ym <- max(c(0.1, bdf$frac), na.rm = TRUE) * 1.06
                    p_msp <- p_msp + geom_point(data = pk, aes(x = .data$mid, y = ym),
                                                shape = 25, size = 1.6, fill = "#f47230", colour = "#f47230")
                }
            }
            tracks[[length(tracks) + 1]] <- p_msp
            heights <- c(heights, 0.45)
        }
        ## 2. Aggregate 5mC track if 5mC calls exist
        if ("5mC" %in% types && any(x_win$type == "5mC")) {
            bm <- tryCatch(summarizeModCalls(x, type = "5mC"), error = function(e) NULL)
            if (!is.null(bm)) {
                rr <- SummarizedExperiment::rowRanges(bm)
                in_w <- as.character(GenomicRanges::seqnames(rr)) == chr_nm &
                    GenomicRanges::start(rr) >= lo & GenomicRanges::start(rr) <= hi
                if (any(in_w)) {
                    m5 <- data.frame(pos = GenomicRanges::start(rr)[in_w],
                                     meth = as.numeric(SummarizedExperiment::assay(bm, "Methylation")[in_w, 1]),
                                     cov = as.numeric(SummarizedExperiment::assay(bm, "Cov")[in_w, 1]))
                    m5 <- m5[!is.na(m5$meth) & m5$cov >= 1, , drop = FALSE]
                    if (nrow(m5)) {
                        pos <- meth <- NULL
                        p_5mc <- add_hl(ggplot(m5, aes(x = pos, y = meth))) +
                            geom_point(size = 0.45, colour = "#7b4fbf", alpha = 0.65) +
                            scale_x_continuous(limits = c(lo, hi), expand = c(0, 0)) +
                            scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
                            labs(y = "5mC") + theme_classic() + nox
                        tracks[[length(tracks) + 1]] <- p_5mc
                        heights <- c(heights, 0.40)
                    }
                }
            }
        }
    }

    if (!is.null(motifs)) {
        mt <- motifs[overlapsAny(motifs, region, ignore.strand = TRUE)]
        mdf <- as.data.frame(mt)
        if (nrow(mdf)) {
            mdf$mid <- (pmax(mdf$start, lo) + pmin(mdf$end, hi)) / 2
            mdf$motif_lab <- if ("motif" %in% names(mdf)) as.character(mdf$motif) else "motif"
            p_mot <- add_hl(ggplot(mdf, aes(x = .data$mid, y = .data$motif_lab, colour = .data$motif_lab))) +
                geom_point(shape = "|", size = 2.6, show.legend = FALSE) +
                scale_x_continuous(limits = c(lo, hi), expand = c(0, 0)) +
                labs(y = "Motifs") + theme_classic() + nox
            tracks[[length(tracks) + 1]] <- p_mot
            heights <- c(heights, 0.25)
        }
    }

    ## Main read stack
    p_main <- if (!is.null(txdb)) p + nox else p
    tracks[[length(tracks) + 1]] <- p_main
    heights <- c(heights, 1.4)

    if (!is.null(txdb)) {
        p_g <- plotGeneTrack(txdb = txdb, chr = chr_nm, start_pos = lo, end_pos = hi,
                             OrgDb = OrgDb, xlab = paste0(chr_nm, " position"), ylab = "Genes",
                             style = "exon")
        tracks[[length(tracks) + 1]] <- p_g
        heights <- c(heights, 0.35)
    }

    aplot::plot_list(gglist = tracks, ncol = 1, heights = heights)
}
