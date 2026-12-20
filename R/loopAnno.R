## Chromatin loops: the pair group. A loop is a pair of anchors; each anchor is annotated by
## annotateSeq() (one annotation engine for regions and anchors), and genes are linked to
## a peak through the anchor at the other end of a loop. Loops are represented as
## InteractionSet's GInteractions, the class other Bioconductor packages (HiCExperiment,
## GenomicInteractions, plyinteractions) use, so their loops need no conversion.

#' Class "loopAnno"
#'
#' Annotated chromatin loops, made by [annotateLoops()].
#'
#' @slot loops a `GInteractions` with one row per loop: the input columns, and the feature,
#'   promoter status and genes of both anchors, the loop class (promoter-promoter,
#'   promoter-distal, distal-distal) and the span (distance between anchor centres, `NA`
#'   for loops between chromosomes). Where the loops came from is in
#'   `metadata(x@loops)$loopSource`.
#' @slot anchors a `csAnno`: `annotateSeq()` on the anchors, `regions(loops)`, in the same
#'   order (column `region_id`); anchors that `annotateSeq()` dropped are missing from it.
#' @slot tssRegion the TSS region used to call an anchor a promoter anchor
#' @slot loopStat number and percentage of loops per class
#' @return An S4 object of class \code{loopAnno}.
#' @name loopAnno-class
#' @docType class
#' @exportClass loopAnno
#' @importClassesFrom InteractionSet GInteractions
#' @seealso [annotateLoops()], [linkPeaksToGenes()], [plotLoopAnno()]
#' @keywords classes
setClass("loopAnno", representation(
    loops = "GInteractions",
    anchors = "csAnno",
    tssRegion = "numeric",
    loopStat = "data.frame"
))

.loop_classes <- c("promoter-promoter", "promoter-distal", "distal-distal")
.link_classes <- c("promoter", "no loop", "loop, no gene", "loop includes nearest", "loop, other genes")

#' Read chromatin loops
#'
#' Reads loops from a BEDPE file (also gzipped; a header line starting with `#`, as written
#' by Juicer/HiCCUPS, or a plain header line is used for the column names), from a data
#' frame with the BEDPE columns, or takes them from a `GInteractions` or `Pairs` object.
#' BEDPE starts are 0-based and become 1-based, as in [readPeakFile()]. Columns after the
#' six coordinates are kept as `mcols()`.
#'
#' @param x a BEDPE file, a data frame whose first six columns are BEDPE coordinates, a
#'   `GInteractions` or a `Pairs` of `GRanges`
#' @return a `GInteractions`; the source, number of rows read and number of rows dropped
#'   (missing coordinates) are in `metadata(<result>)$loopSource`
#' @examples
#' f <- tempfile(fileext = ".bedpe")
#' writeLines(c("chr1\t1000\t2000\tchr1\t50000\t51000",
#'              "chr1\t1000\t2000\tchr1\t90000\t91000"), f)
#' readLoops(f)
#' @importFrom InteractionSet GInteractions makeGInteractionsFromGRangesPairs
#' @importFrom S4Vectors metadata metadata<- mcols mcols<- DataFrame
#' @importFrom GenomicRanges GRanges
#' @importFrom IRanges IRanges
#' @export
readLoops <- function(x) {
    if (is(x, "loopAnno")) return(x@loops)
    if (is(x, "GInteractions")) {
        if (is.null(metadata(x)$loopSource)) {
            metadata(x)$loopSource <- list(source = class(x)[1], rows = length(x),
                                           loops = length(x), dropped = 0L)
        }
        return(x)
    }
    if (is(x, "Pairs")) {
        gi <- makeGInteractionsFromGRangesPairs(x)
        metadata(gi)$loopSource <- list(source = "Pairs", rows = length(x), loops = length(gi),
                                        dropped = 0L)
        return(gi)
    }
    if (is.character(x) && length(x) == 1) {
        if (!file.exists(x)) stop("file '", x, "' does not exist.")
        df <- .read_bedpe(x)
        src <- basename(x)
    } else if (is.data.frame(x)) {
        df <- x
        src <- "data.frame"
    } else {
        stop("`x` must be a BEDPE file, a data frame, a GInteractions or a Pairs object.")
    }
    .bedpe_to_gi(df, src)
}

.read_bedpe <- function(file) {
    head_lines <- readLines(file, n = 50, warn = FALSE)
    hdr <- NULL
    h <- sub("^#\\s*", "", head_lines[grepl("^#", head_lines)])
    h <- h[lengths(strsplit(h, "\t")) >= 6]
    if (length(h)) hdr <- strsplit(h[1], "\t")[[1]]
    df <- utils::read.delim(file, header = FALSE, comment.char = "#", stringsAsFactors = FALSE,
                            check.names = FALSE, colClasses = "character")
    ## a plain header line: its start column is not a number
    if (nrow(df) && !grepl("^\\s*[0-9]+\\s*$", df[1, 2])) {
        hdr <- unlist(df[1, ], use.names = FALSE)
        df <- df[-1, , drop = FALSE]
    }
    df[] <- lapply(df, utils::type.convert, as.is = TRUE)
    if (!is.null(hdr) && length(hdr) == ncol(df)) names(df) <- hdr
    df
}

.bedpe_to_gi <- function(df, src) {
    if (ncol(df) < 6) stop("a BEDPE table needs at least six columns (chrom1, start1, end1, chrom2, start2, end2).")
    n <- nrow(df)
    co <- df[, 1:6]
    ok <- stats::complete.cases(co) & !(as.character(co[[1]]) %in% c("", ".")) &
        !(as.character(co[[4]]) %in% c("", "."))
    df <- df[ok, , drop = FALSE]
    a1 <- GRanges(as.character(df[[1]]), IRanges(as.numeric(df[[2]]) + 1, as.numeric(df[[3]])))
    a2 <- GRanges(as.character(df[[4]]), IRanges(as.numeric(df[[5]]) + 1, as.numeric(df[[6]])))
    gi <- GInteractions(a1, a2)
    if (ncol(df) > 6) mcols(gi) <- DataFrame(df[, -(1:6), drop = FALSE], check.names = FALSE)
    metadata(gi)$loopSource <- list(source = src, rows = n, loops = length(gi), dropped = sum(!ok))
    gi
}

#' Annotate chromatin loops
#'
#' Annotates both anchors of every loop with [annotateSeq()], marks an anchor as a promoter
#' anchor when it overlaps the promoter window (`tssRegion`) of a transcript (or, with
#' `level = "gene"`, a gene) of `TxDb` - the window `annotateSeq()` calls "Promoter" - and
#' records the genes of those promoters, since an anchor of several kilobases can hold more
#' than one. Each loop is then classed as promoter-promoter, promoter-distal or
#' distal-distal.
#'
#' With `gene_ids` only those genes count (for example protein-coding genes, as in the loop
#' figure of the epiSeeker paper): an anchor is a promoter anchor only when it holds the
#' promoter of one of them, and only they are recorded as anchor genes. The ids given are kept
#' in `metadata(<result>@loops)$geneFilter`.
#'
#' @param loops anything [readLoops()] reads
#' @param TxDb `TxDb`, `EnsDb` or a `GRanges` of features with a `gene_id` column
#' @param tssRegion TSS region, as in [annotateSeq()]
#' @param level `"transcript"` or `"gene"`, as in [annotateSeq()]
#' @param annoDb annotation package or `OrgDb`; adds gene symbols to the anchors and the
#'   anchor genes
#' @param gene_ids optional gene ids (as in `TxDb`) to restrict the anchor genes to, e.g.
#'   protein-coding genes; `NULL` (default) keeps every gene of `TxDb`
#' @param verbose logical
#' @param ... further arguments to [annotateSeq()]
#' @return a [loopAnno-class] object
#' @examples
#' \donttest{
#' txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
#' f <- tempfile(fileext = ".bedpe")
#' writeLines(c("chr17\t7685000\t7690000\tchr17\t7740000\t7745000",
#'              "chr17\t7500000\t7505000\tchr17\t7600000\t7605000"), f)
#' la <- annotateLoops(f, TxDb = txdb, verbose = FALSE)
#' la
#' }
#' @importFrom InteractionSet regions anchorIds pairdist
#' @importFrom IRanges findOverlaps CharacterList
#' @importFrom S4Vectors queryHits subjectHits splitAsList unstrsplit
#' @importFrom IRanges promoters
#' @export
annotateLoops <- function(loops, TxDb = NULL, tssRegion = c(-3000, 3000), level = "transcript",
                          annoDb = NULL, gene_ids = NULL, verbose = TRUE, ...) {
    gi <- readLoops(loops)
    if (!length(gi)) stop("there are no loops to annotate.")
    if (!is(TxDb, "GRanges")) TxDb <- loadTxDb(TxDb)
    level <- match.arg(level, c("transcript", "gene"))

    reg <- regions(gi)
    mcols(reg) <- NULL
    reg$region_id <- seq_along(reg)
    anchors <- annotateSeq(reg, tssRegion = tssRegion, TxDb = TxDb, level = level,
                           annoDb = annoDb, verbose = verbose, ...)
    ag <- anchors@anno
    feature <- rep(NA_character_, length(reg))
    if (!is.null(ag$annotation)) feature[ag$region_id] <- .loop_feature(ag$annotation)

    genes <- .anchor_promoter_genes(reg, TxDb, tssRegion, level)
    if (!is.null(gene_ids)) {
        keep <- unique(as.character(gene_ids))
        ## element-wise: base `%in%` on a List matches whole elements, not the ids inside them
        genes <- genes[relist(unlist(genes, use.names = FALSE) %in% keep, genes)]
        metadata(gi)$geneFilter <- list(n_gene_ids = length(keep))
    }
    promoter <- lengths(genes) > 0
    i1 <- anchorIds(gi, type = "first")
    i2 <- anchorIds(gi, type = "second")
    cls <- ifelse(promoter[i1] & promoter[i2], .loop_classes[1],
                  ifelse(promoter[i1] | promoter[i2], .loop_classes[2], .loop_classes[3]))

    mc <- mcols(gi)
    mc$anchor1_feature <- feature[i1]
    mc$anchor2_feature <- feature[i2]
    mc$anchor1_promoter <- promoter[i1]
    mc$anchor2_promoter <- promoter[i2]
    mc$anchor1_genes <- genes[i1]
    mc$anchor2_genes <- genes[i2]
    if (!is.null(annoDb)) {
        ug <- unlist(genes, use.names = FALSE)
        sym <- .gene_symbols(unique(ug), TxDb, annoDb)
        sm <- unname(sym[ug])
        keep_s <- !is.na(sm)
        idx_reg <- rep.int(seq_along(genes), lengths(genes))[keep_s]
        reg_sym <- unique(splitAsList(sm[keep_s], factor(idx_reg, levels = seq_along(genes))))
        names(reg_sym) <- NULL
        mc$anchor1_symbols <- reg_sym[i1]
        mc$anchor2_symbols <- reg_sym[i2]
    }
    mc$loop_class <- factor(cls, levels = .loop_classes)
    mc$span <- pairdist(gi, type = "mid")
    mcols(gi) <- mc

    stat <- .compute_loop_stat(gi)
    new("loopAnno", loops = gi, anchors = anchors, tssRegion = tssRegion, loopStat = stat)
}

## "Intron (uc001clv.1/55182, intron 2 of 14)" -> "Intron"; promoters keep their window
.loop_feature <- function(a) {
    a <- as.character(a)
    keep <- grepl("^Promoter", a)
    a[!keep] <- sub(" \\(.*$", "", a[!keep])
    a
}

## genes whose promoter window (tssRegion around each TSS) overlaps each anchor
.anchor_promoter_genes <- function(reg, TxDb, tssRegion, level) {
    if (is(TxDb, "GRanges")) {
        features <- TxDb
        gid <- as.character(features$gene_id)
    } else if (level == "gene") {
        features <- getGene(TxDb, by = "gene")
        gid <- as.character(features$gene_id)
    } else {
        ## transcriptsBy(TxDb, by = "gene"), unlisted: names are the gene ids
        features <- getGene(TxDb, by = "transcript")
        gid <- names(features)
    }
    prom <- suppressWarnings(promoters(features, upstream = -tssRegion[1], downstream = tssRegion[2]))
    hits <- suppressWarnings(findOverlaps(reg, prom, ignore.strand = TRUE))
    g <- gid[subjectHits(hits)]
    keep <- !is.na(g)
    out <- splitAsList(g[keep], factor(queryHits(hits)[keep], levels = seq_along(reg)))
    names(out) <- NULL
    unique(out)
}

## gene id -> SYMBOL with the same OrgDb lookup annotateSeq() uses
.gene_symbols <- function(ids, TxDb, annoDb) {
    ids <- ids[!is.na(ids)]
    if (!length(ids)) return(stats::setNames(character(0), character(0)))
    type <- if (is(TxDb, "GRanges")) character(0) else IDType(TxDb)
    if (length(type) == 0 || is.na(type)) {
        type <- if (all(grepl("^ENS", ids))) "Ensembl Gene ID" else "Entrez Gene ID"
    }
    ga <- tryCatch(getGeneAnno(annoDb, ids, type, "SYMBOL"), error = function(e) NULL)
    if (!is.data.frame(ga) || is.null(ga$SYMBOL)) return(stats::setNames(rep(NA_character_, length(ids)), ids))
    stats::setNames(as.character(ga$SYMBOL), ids)
}

#' Link peaks to genes through chromatin loops
#'
#' For each peak, finds the loops with an anchor that overlaps the peak and the genes at
#' the promoter anchors on the other end, and compares them with the peak's nearest gene
#' from [annotateSeq()]. Peaks in promoters are reported but not compared.
#'
#' The link of a peak is one of `"promoter"` (the peak is in a promoter), `"no loop"` (no
#' anchor overlaps the peak), `"loop, no gene"` (the other ends are not promoter anchors),
#' `"loop includes nearest"` (the nearest gene is among the loop genes) and
#' `"loop, other genes"` (the loops point to genes other than the nearest one).
#'
#' The defaults use the annotation of [annotateSeq()] and [annotateLoops()]. Stricter
#' definitions, as used to score loops against a CRISPRi enhancer-gene benchmark, are
#' options: restrict the genes (`gene_ids`, e.g. protein-coding genes), call the genes of an
#' anchor those with a transcript start inside the anchor extended by `anchor_flank` bp
#' (instead of the promoter window of `annotateLoops()`), take the nearest gene from the
#' transcript starts of those genes and call a peak a promoter peak within `distal_distance`
#' bp of one (instead of the annotation), and leave out the genes of the peak's own anchors
#' (`exclude_own_anchor`). `TxDb` is needed for `anchor_flank` and `distal_distance`. With
#' these options, symbols are reported only when `annoDb` is given.
#'
#' @param peak a `csAnno` from [annotateSeq()], made with the same `TxDb` as `loops`
#' @param loops a [loopAnno-class] object from [annotateLoops()]
#' @param TxDb `TxDb`, `EnsDb` or `GRanges` of features with `gene_id`; needed for
#'   `anchor_flank` and `distal_distance`
#' @param gene_ids optional gene ids to consider (as in `TxDb`), e.g. protein-coding genes:
#'   `AnnotationDbi::select(org.Hs.eg.db, keys(org.Hs.eg.db), "GENETYPE")`, those with
#'   `GENETYPE == "protein-coding"`
#' @param anchor_flank optional; genes of an anchor = genes with a transcript start within the
#'   anchor extended by this many bp on each side
#' @param distal_distance optional; nearest gene = gene of the nearest transcript start to the
#'   peak centre, and a peak within this many bp of it is a promoter peak
#' @param exclude_own_anchor logical; leave out of a peak's loop genes the genes of the
#'   anchors the peak is in. Default `FALSE`.
#' @param annoDb optional annotation package or `OrgDb`; with `anchor_flank` or
#'   `distal_distance`, adds `loop_symbols` and `nearest_symbol` for the gene ids
#' @param count_bystanders logical; if `TRUE` (requires `TxDb`), adds `min_skipped_genes`, the
#'   minimum number of distinct gene TSSs lying strictly between each distal peak midpoint and
#'   its loop-linked target gene TSSs (`NA` for promoter peaks or peaks with no loop genes). Default `FALSE`.
#' @return a data frame with one row per peak, in the order of `peak`: coordinates,
#'   `feature`, `nearest_gene` (and `nearest_symbol` when available), `n_loops`,
#'   `loop_genes` (and `loop_symbols`), separated by "/", and `link`
#' @examples
#' \donttest{
#' txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
#' f <- tempfile(fileext = ".bedpe")
#' writeLines("chr17\t7685000\t7690000\tchr17\t7740000\t7745000", f)
#' la <- annotateLoops(f, TxDb = txdb, verbose = FALSE)
#' pk <- GenomicRanges::GRanges("chr17", IRanges::IRanges(7741000, 7741500))
#' linkPeaksToGenes(annotateSeq(pk, TxDb = txdb, verbose = FALSE), la)
#' }
#' @param count_bystanders logical; count the minimum number of intervening TSSs skipped between
#'   each distal peak and its loop-linked genes (needs `TxDb`).
#' @param tier logical; if `TRUE`, return the tidy 3-tier evidence-graded attribution table
#'   (`Tier1_Promoter`, `Tier2_3DLoop` with `skipped_bystander`, `Tier3_Distal1D`) matching
#'   `seq2gene(..., loops = loops, tier = TRUE)`. Default `FALSE` preserves legacy output.
#' @export
linkPeaksToGenes <- function(peak, loops, TxDb = NULL, gene_ids = NULL, anchor_flank = NULL,
                             distal_distance = NULL, exclude_own_anchor = FALSE, annoDb = NULL,
                             count_bystanders = FALSE, tier = FALSE) {
    if (isTRUE(tier)) {
        return(.seq2gene_tiered_single(
            pa = peak, loops = loops, tssRegion = peak@tssRegion,
            TxDb = TxDb, annoDb = annoDb,
            gene_ids = gene_ids, anchor_flank = anchor_flank,
            distal_distance = distal_distance, exclude_own_anchor = exclude_own_anchor,
            count_bystanders = count_bystanders
        ))
    }
    if (!is(peak, "csAnno")) {
        stop("`peak` must be a csAnno: annotate it with annotateSeq() and the TxDb used for the loops.")
    }
    if (!is(loops, "loopAnno")) stop("`loops` must be a loopAnno from annotateLoops().")
    pg <- peak@anno
    gi <- loops@loops
    mc <- mcols(gi)
    i1 <- anchorIds(gi, type = "first")
    i2 <- anchorIds(gi, type = "second")
    reg <- regions(gi)
    need_tss <- !is.null(anchor_flank) || !is.null(distal_distance) || isTRUE(count_bystanders)
    if (need_tss && is.null(TxDb)) stop("`anchor_flank`, `distal_distance` and `count_bystanders` need `TxDb`.")
    if (need_tss) tss <- .tss_of(TxDb, gene_ids)

    hits <- suppressWarnings(findOverlaps(pg, reg, ignore.strand = TRUE))
    qh <- queryHits(hits)
    sh <- subjectHits(hits)
    hit_reg <- sort(unique(sh))
    a <- c(i1, i2)
    n_by_anchor <- tabulate(a, nbins = length(reg))
    per_peak <- split(sh, factor(qh, levels = seq_along(pg)))
    n_loops <- vapply(per_peak, function(ids) sum(n_by_anchor[ids]), numeric(1))

    ## C-vectorized anchor -> partner_genes -> peak_genes join restricted to hit_reg
    anchor_cl <- if (!is.null(anchor_flank)) {
        CharacterList(.genes_near(reg, tss, anchor_flank))
    } else {
        ag_u <- c(unlist(mc$anchor1_genes, use.names = FALSE),
                  unlist(mc$anchor2_genes, use.names = FALSE))
        ag_idx <- c(rep.int(i1, lengths(mc$anchor1_genes)),
                    rep.int(i2, lengths(mc$anchor2_genes)))
        unique(splitAsList(as.character(ag_u), factor(ag_idx, levels = seq_along(reg))))
    }
    if (!is.null(gene_ids)) {
        keep_g <- unique(as.character(gene_ids))
        ug <- unlist(anchor_cl, use.names = FALSE)
        anchor_cl <- anchor_cl[IRanges::relist(ug %in% keep_g, anchor_cl)]
    }

    b <- c(i2, i1)
    keep_e <- a %in% hit_reg
    ae <- a[keep_e]; be <- b[keep_e]
    bg <- anchor_cl[be]
    partner_hit <- unique(splitAsList(
        unlist(bg, use.names = FALSE),
        factor(rep.int(ae, lengths(bg)), levels = hit_reg)
    ))
    sh_pos <- match(sh, hit_reg)
    ph_sh <- partner_hit[sh_pos]
    lg_cl <- unique(splitAsList(
        unlist(ph_sh, use.names = FALSE),
        factor(rep.int(qh, lengths(ph_sh)), levels = seq_along(pg))
    ))
    names(lg_cl) <- NULL
    loop_genes <- as.list(lg_cl)
    if (exclude_own_anchor) {
        ok_h <- n_by_anchor[sh] > 0L
        own_sh <- anchor_cl[sh[ok_h]]
        own_cl <- unique(splitAsList(
            unlist(own_sh, use.names = FALSE),
            factor(rep.int(qh[ok_h], lengths(own_sh)), levels = seq_along(pg))
        ))
        loop_genes <- mapply(setdiff, loop_genes, as.list(own_cl), SIMPLIFY = FALSE)
    }

    have_sym <- !is.null(mc$anchor1_symbols) && is.null(anchor_flank) && is.null(gene_ids)
    if (have_sym) {
        sym_u <- c(unlist(mc$anchor2_symbols, use.names = FALSE),
                   unlist(mc$anchor1_symbols, use.names = FALSE))
        sym_a <- c(rep.int(i1, lengths(mc$anchor2_symbols)),
                   rep.int(i2, lengths(mc$anchor1_symbols)))
        ke_s <- sym_a %in% hit_reg
        ps_hit <- unique(splitAsList(as.character(sym_u[ke_s]), factor(sym_a[ke_s], levels = hit_reg)))
        ps_sh <- ps_hit[sh_pos]
        ps_cl <- unique(splitAsList(
            unlist(ps_sh, use.names = FALSE),
            factor(rep.int(qh, lengths(ps_sh)), levels = seq_along(pg))
        ))
        names(ps_cl) <- NULL
    }

    feature <- if (!is.null(pg$annotation)) .loop_feature(pg$annotation) else rep(NA_character_, length(pg))
    in_promoter <- if (!is.null(pg$annotation)) {
        grepl("^Promoter", pg$annotation)
    } else {
        d <- pg$distanceToTSS
        !is.na(d) & d >= peak@tssRegion[1] & d <= peak@tssRegion[2]
    }
    ## a self-defined GRanges TxDb keeps its own gene_id column instead of geneId
    nearest <- if (!is.null(pg$geneId)) as.character(pg$geneId) else
        if (!is.null(pg$gene_id)) as.character(pg$gene_id) else rep(NA_character_, length(pg))
    if (!is.null(distal_distance)) {
        nn <- .nearest_tss(pg, tss)
        nearest <- nn$gene
        in_promoter <- !is.na(nn$distance) & nn$distance <= distal_distance
    }
    link <- ifelse(in_promoter, "promoter",
            ifelse(n_loops == 0, "no loop",
            ifelse(lengths(loop_genes) == 0, "loop, no gene",
            ifelse(mapply(function(n, g) !is.na(n) && n %in% g, nearest, loop_genes),
                   "loop includes nearest", "loop, other genes"))))

    out <- data.frame(seqnames = as.character(GenomicRanges::seqnames(pg)),
                      start = GenomicRanges::start(pg), end = GenomicRanges::end(pg),
                      feature = feature, nearest_gene = nearest, stringsAsFactors = FALSE)
    if (!is.null(pg$SYMBOL) && is.null(distal_distance)) out$nearest_symbol <- as.character(pg$SYMBOL)
    out$n_loops <- as.integer(n_loops)
    out$loop_genes <- unstrsplit(CharacterList(loop_genes), sep = "/")
    if (have_sym) {
        out$loop_symbols <- unstrsplit(ps_cl, sep = "/")
    }
    if ((!is.null(anchor_flank) || !is.null(gene_ids) || !is.null(distal_distance)) && !is.null(annoDb)) {
        sym <- .gene_symbols(unique(c(unlist(loop_genes), nearest)), TxDb, annoDb)
        to_sym <- function(g) paste(unique(stats::na.omit(sym[g])), collapse = "/")
        out$loop_symbols <- vapply(loop_genes, to_sym, character(1))
        if (!is.null(distal_distance)) out$nearest_symbol <- unname(sym[nearest])
    }
    out$link <- factor(link, levels = .link_classes)
    if (isTRUE(count_bystanders)) {
        out$min_skipped_genes <- .count_bystander_genes(pg, loop_genes, in_promoter, tss)
    }
    rownames(out) <- NULL
    out
}

## transcript starts (one per gene and position) of TxDb, EnsDb or a GRanges of features,
## optionally only of `gene_ids`
.tss_of <- function(TxDb, gene_ids = NULL) {
    if (is(TxDb, "GRanges")) {
        if (is.null(TxDb$gene_id)) stop("a GRanges `TxDb` needs a gene_id column.")
        tss <- GenomicRanges::resize(GenomicRanges::granges(TxDb), 1, fix = "start")
        tss$gene_id <- as.character(TxDb$gene_id)
    } else {
        tx <- GenomicFeatures::transcripts(TxDb, columns = "gene_id")
        gid <- tx$gene_id
        tss <- GenomicRanges::resize(GenomicRanges::granges(rep(tx, lengths(gid))), 1, fix = "start")
        tss$gene_id <- as.character(unlist(gid))
    }
    tss <- tss[!is.na(tss$gene_id)]
    if (!is.null(gene_ids)) tss <- tss[tss$gene_id %in% as.character(gene_ids)]
    unique(tss)
}

## genes with a transcript start within each region extended by `flank` on both sides
.genes_near <- function(reg, tss, flank) {
    hits <- suppressWarnings(findOverlaps(reg + flank, tss, ignore.strand = TRUE))
    g <- splitAsList(tss$gene_id[subjectHits(hits)], factor(queryHits(hits), levels = seq_along(reg)))
    lapply(as.list(g), unique)
}

## gene of the nearest transcript start to each region centre, and the distance
.nearest_tss <- function(x, tss) {
    ctr <- GenomicRanges::resize(GenomicRanges::granges(x), 1, fix = "center")
    d <- suppressWarnings(GenomicRanges::distanceToNearest(ctr, tss, ignore.strand = TRUE))
    gene <- rep(NA_character_, length(x)); dist <- rep(NA_real_, length(x))
    gene[queryHits(d)] <- tss$gene_id[subjectHits(d)]
    dist[queryHits(d)] <- S4Vectors::mcols(d)$distance
    list(gene = gene, distance = dist)
}

#' Plot annotated loops
#'
#' @param x a [loopAnno-class] object
#' @param type `"class"`: number of loops per class; `"span"`: distribution of the loop span
#'   per class (loops within one chromosome)
#' @return a ggplot object
#' @examples
#' \donttest{
#' txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
#' f <- tempfile(fileext = ".bedpe")
#' writeLines(c("chr17\t7685000\t7690000\tchr17\t7740000\t7745000",
#'              "chr17\t7500000\t7505000\tchr17\t7600000\t7605000"), f)
#' plotLoopAnno(annotateLoops(f, TxDb = txdb, verbose = FALSE))
#' }
#' @importFrom ggplot2 ggplot aes geom_col geom_text geom_boxplot labs theme_bw scale_y_log10
#' @export
plotLoopAnno <- function(x, type = c("class", "span")) {
    if (!is(x, "loopAnno")) stop("`x` must be a loopAnno from annotateLoops().")
    type <- match.arg(type)
    if (type == "class") {
        d <- x@loopStat
        d$label <- paste0(d$n, " (", round(d$Frequency, 1), "%)")
        return(ggplot(d, aes(x = .data$loop_class, y = .data$n)) +
                   geom_col(fill = "steelblue") +
                   geom_text(aes(label = .data$label), vjust = -0.3, size = 3.5) +
                   labs(x = NULL, y = "Number of loops") + theme_bw())
    }
    mc <- mcols(x@loops)
    d <- data.frame(loop_class = mc$loop_class, span = mc$span)
    d <- d[!is.na(d$span) & d$span > 0, , drop = FALSE]
    ggplot(d, aes(x = .data$loop_class, y = .data$span)) +
        geom_boxplot(fill = "steelblue", alpha = 0.6, outlier.size = 0.5) +
        scale_y_log10() + labs(x = NULL, y = "Loop span (bp)") + theme_bw()
}

#' Plot how peaks are linked to genes through loops
#'
#' @param links the data frame returned by [linkPeaksToGenes()]
#' @param distal_only logical; plot only the peaks outside promoters (default `TRUE`)
#' @return a ggplot object
#' @examples
#' links <- data.frame(link = factor(c("no loop", "loop, other genes", "promoter"),
#'                                   levels = c("promoter", "no loop", "loop, no gene",
#'                                              "loop includes nearest", "loop, other genes")))
#' plotLoopLinks(links)
#' @export
plotLoopLinks <- function(links, distal_only = TRUE) {
    if (!is.data.frame(links) || is.null(links$link)) stop("`links` must come from linkPeaksToGenes().")
    l <- factor(links$link, levels = .link_classes)
    if (distal_only) l <- factor(l[l != "promoter"], levels = setdiff(.link_classes, "promoter"))
    tab <- table(l)
    d <- data.frame(link = factor(names(tab), levels = names(tab)), n = as.integer(tab))
    d$label <- paste0(d$n, " (", round(100 * d$n / max(1, sum(d$n)), 1), "%)")
    ggplot(d, aes(x = .data$link, y = .data$n)) +
        geom_col(fill = "darkorange") +
        geom_text(aes(label = .data$label), vjust = -0.3, size = 3.5) +
        labs(x = NULL, y = if (distal_only) "Peaks outside promoters" else "Peaks") + theme_bw()
}

#' @rdname loopAnno-class
#' @param object a `loopAnno` object
#' @exportMethod show
setMethod("show", signature(object = "loopAnno"), function(object) {
    src <- metadata(object@loops)$loopSource
    cat("Annotated loops generated by epiSeeker\n")
    cat(length(object@loops), "loops between", length(regions(object@loops)), "anchors",
        if (!is.null(src)) paste0("(from ", src$source, ")"), "\n")
    g <- annoSource(object@anchors)$genome
    if (!is.na(g)) cat("Genome:", g, "\n")
    cat("Loop classes:\n")
    print(object@loopStat, row.names = FALSE)
})

#' @method as.data.frame loopAnno
#' @export
as.data.frame.loopAnno <- function(x, row.names = NULL, optional = FALSE, ...) {
    gi <- x@loops
    mc <- mcols(gi)
    for (cn in names(mc)) {
        if (is(mc[[cn]], "CharacterList")) mc[[cn]] <- unstrsplit(mc[[cn]], sep = "/")
    }
    a1 <- InteractionSet::anchors(gi, type = "first")
    a2 <- InteractionSet::anchors(gi, type = "second")
    data.frame(seqnames1 = as.character(GenomicRanges::seqnames(a1)), start1 = GenomicRanges::start(a1),
               end1 = GenomicRanges::end(a1), seqnames2 = as.character(GenomicRanges::seqnames(a2)),
               start2 = GenomicRanges::start(a2), end2 = GenomicRanges::end(a2),
               as.data.frame(mc, optional = TRUE), stringsAsFactors = FALSE, check.names = FALSE)
}


#' Plot 3D chromatin loops and companion tracks over a genomic region
#'
#' Draws parabolic arcs for chromatin loops (`loopAnno` or `GInteractions`) within `region`,
#' optionally stacked via `aplot` with inverted comparison loops (`compare_loops`, e.g. Hi-C vs
#' ChIA-PET), open-chromatin `peaks`, perturbation/score `features` (such as CRISPRi effect-size
#' bubbles), and an exon-intron gene track ([plotGeneTrack()]).
#'
#' @param loops a [loopAnno-class] object, `GInteractions`, or anything accepted by [readLoops()].
#' @param region a `GRanges` of length one defining the genomic window.
#' @param compare_loops optional second loop set drawn as inverted dashed arcs below the primary track.
#' @param highlight optional logical vector (same length as `loops`), metadata column name of
#'   logical/character values, or `GRanges` of target intervals to highlight loops touching them.
#' @param peaks optional `GRanges` drawn as a genomic interval track (e.g. ATAC-seq peaks).
#' @param features optional `GRanges` or `data.frame` (with `start`, `end`) drawn as a point/bubble
#'   track (e.g. CRISPRi tested elements).
#' @param feature_y optional column name in `features` for y-axis grouping (default constant row).
#' @param feature_size optional column name in `features` for bubble size.
#' @param feature_colour optional column name in `features` for bubble fill/colour.
#' @param txdb optional `TxDb` object; when supplied, appends an exon-intron gene track via
#'   [plotGeneTrack()] (`style = "exon"`).
#' @param OrgDb optional `OrgDb` (or package name) passed to [plotGeneTrack()] for gene symbols.
#' @param max_loops maximum number of loops drawn per track (default 500, longest/highest kept first).
#' @param n_points integer number of interpolation points per parabolic arc (default 50).
#' @return a `ggplot` object, or an `aplot` composite when companion tracks are supplied.
#' @seealso [annotateLoops()], [plotLoopAnno()], [plotLoopLinks()], [plotGeneTrack()]
#' @examples
#' gi <- InteractionSet::GInteractions(
#'     GenomicRanges::GRanges("chr11", IRanges::IRanges(c(5240000, 5260000), width = 1000)),
#'     GenomicRanges::GRanges("chr11", IRanges::IRanges(c(5280000, 5295000), width = 1000))
#' )
#' plotLoopRegion(gi, GenomicRanges::GRanges("chr11:5220000-5310000"))
#' @importFrom ggplot2 geom_path
#' @export
plotLoopRegion <- function(loops, region, compare_loops = NULL, highlight = NULL,
                           peaks = NULL, features = NULL, feature_y = NULL,
                           feature_size = NULL, feature_colour = NULL,
                           txdb = NULL, OrgDb = NULL, max_loops = 500L, n_points = 50L) {
    gi <- readLoops(loops)
    lo <- GenomicRanges::start(region)[1]
    hi <- GenomicRanges::end(region)[1]
    chr_nm <- as.character(GenomicRanges::seqnames(region))[1]

    make_arcs <- function(g, up = TRUE, hl = NULL) {
        a1 <- InteractionSet::anchors(g, type = "first")
        a2 <- InteractionSet::anchors(g, type = "second")
        same_chr <- as.character(GenomicRanges::seqnames(a1)) == chr_nm &
            as.character(GenomicRanges::seqnames(a2)) == chr_nm
        m1 <- (GenomicRanges::start(a1) + GenomicRanges::end(a1)) / 2
        m2 <- (GenomicRanges::start(a2) + GenomicRanges::end(a2)) / 2
        touch <- same_chr & ((m1 >= lo & m1 <= hi) | (m2 >= lo & m2 <= hi))
        in_w <- same_chr & m1 >= lo & m1 <= hi & m2 >= lo & m2 <= hi
        n_leave <- sum(touch) - sum(in_w)
        idx <- which(in_w)
        if (!length(idx)) return(list(df = data.frame(), n_in = 0L, n_leave = n_leave))
        if (length(idx) > max_loops) idx <- idx[seq_len(max_loops)]
        cls <- rep("other", length(idx))
        if (!is.null(hl)) {
            if (is.logical(hl) && length(hl) == length(g)) {
                cls <- ifelse(hl[idx], "highlighted", "other")
            } else if (is.character(hl) && length(hl) == 1 && hl %in% names(mcols(g))) {
                cls <- as.character(mcols(g)[[hl]][idx])
            } else if (is(hl, "GRanges")) {
                hit <- IRanges::overlapsAny(a1[idx], hl, ignore.strand = TRUE) |
                    IRanges::overlapsAny(a2[idx], hl, ignore.strand = TRUE)
                cls <- ifelse(hit, "highlighted", "other")
            }
        }
        t_seq <- seq(0, 1, length.out = as.integer(n_points))
        rows <- lapply(seq_along(idx), function(k) {
            i <- idx[k]
            x_v <- m1[i] + (m2[i] - m1[i]) * t_seq
            h_v <- abs(m2[i] - m1[i])
            y_v <- 4 * h_v * t_seq * (1 - t_seq) * (if (up) 1 else -1)
            data.frame(id = k, x = x_v, y = y_v, cls = cls[k], stringsAsFactors = FALSE)
        })
        list(df = do.call(rbind, rows), n_in = length(idx), n_leave = n_leave)
    }

    xsc <- scale_x_continuous(limits = c(lo, hi), expand = c(0, 0))
    nox <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                 axis.title.x = element_blank(), axis.line.x = element_blank())
    noy <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                 axis.line.y = element_blank(), panel.grid = element_blank())

    ap <- make_arcs(gi, up = TRUE, hl = highlight)
    x <- y <- id <- cls <- NULL
    p_arc <- ggplot() + geom_hline(yintercept = 0, colour = "#d0d0d0", linewidth = 0.25)
    if (nrow(ap$df)) {
        if (length(unique(ap$df$cls)) > 1) {
            p_arc <- p_arc +
                ggplot2::geom_path(data = ap$df[ap$df$cls == "other", , drop = FALSE],
                                   aes(x = x, y = y, group = id, colour = cls), linewidth = 0.25, alpha = 0.5) +
                ggplot2::geom_path(data = ap$df[ap$df$cls != "other", , drop = FALSE],
                                   aes(x = x, y = y, group = id, colour = cls), linewidth = 0.5) +
                scale_colour_manual(values = c(highlighted = "#257de0", other = "#b5b5b5"), name = NULL)
        } else {
            p_arc <- p_arc +
                ggplot2::geom_path(data = ap$df, aes(x = x, y = y, group = id),
                                   colour = "#257de0", linewidth = 0.4, alpha = 0.7)
        }
    }
    p_arc <- p_arc + xsc + labs(y = "Loops", x = paste0(chr_nm, " position")) + theme_classic() + noy

    has_extra <- !is.null(compare_loops) || !is.null(peaks) || !is.null(features) || !is.null(txdb)
    if (!has_extra) return(p_arc)

    tracks <- list(p_arc + nox)
    heights <- c(1.6)

    if (!is.null(compare_loops)) {
        ac <- make_arcs(readLoops(compare_loops), up = FALSE, hl = NULL)
        p_cmp <- ggplot() + geom_hline(yintercept = 0, colour = "#d0d0d0", linewidth = 0.25)
        if (nrow(ac$df)) {
            p_cmp <- p_cmp + ggplot2::geom_path(data = ac$df, aes(x = x, y = y, group = id),
                                                colour = "#666666", linewidth = 0.4, linetype = "22")
        }
        p_cmp <- p_cmp + xsc + labs(y = "Compare") + theme_classic() + nox + noy
        tracks[[length(tracks) + 1]] <- p_cmp
        heights <- c(heights, 0.7)
    }

    if (!is.null(peaks)) {
        pk <- as.data.frame(peaks[IRanges::overlapsAny(peaks, region, ignore.strand = TRUE)])
        p_pk <- ggplot() + xsc + labs(y = "Peaks") + theme_classic() + nox + noy
        if (nrow(pk)) {
            p_pk <- p_pk + geom_rect(data = pk, aes(xmin = pmax(.data$start, lo), xmax = pmin(.data$end, hi),
                                                    ymin = 0, ymax = 1), fill = "#666666")
        }
        tracks[[length(tracks) + 1]] <- p_pk
        heights <- c(heights, 0.25)
    }

    if (!is.null(features)) {
        fdf <- if (is(features, "GRanges")) as.data.frame(features[IRanges::overlapsAny(features, region, ignore.strand = TRUE)]) else as.data.frame(features)
        fdf <- fdf[fdf$end >= lo & fdf$start <= hi, , drop = FALSE]
        fdf$mid <- (pmax(fdf$start, lo) + pmin(fdf$end, hi)) / 2
        fdf$.y <- if (!is.null(feature_y) && feature_y %in% names(fdf)) fdf[[feature_y]] else "feature"
        p_ft <- ggplot(fdf, aes(x = .data$mid, y = .data$.y)) +
            xsc + labs(y = "Features") + theme_classic() + nox
        if (!is.null(feature_size) && feature_size %in% names(fdf) &&
            !is.null(feature_colour) && feature_colour %in% names(fdf)) {
            p_ft <- p_ft + geom_point(aes(size = .data[[feature_size]], colour = .data[[feature_colour]]))
        } else if (!is.null(feature_colour) && feature_colour %in% names(fdf)) {
            p_ft <- p_ft + geom_point(aes(colour = .data[[feature_colour]]), size = 2)
        } else {
            p_ft <- p_ft + geom_point(colour = "#257de0", size = 2)
        }
        tracks[[length(tracks) + 1]] <- p_ft
        heights <- c(heights, 0.9)
    }

    if (!is.null(txdb)) {
        p_g <- plotGeneTrack(txdb = txdb, chr = chr_nm, start_pos = lo, end_pos = hi,
                             OrgDb = OrgDb, xlab = paste0(chr_nm, " position"), ylab = "Genes",
                             style = "exon")
        tracks[[length(tracks) + 1]] <- p_g
        heights <- c(heights, 0.55)
    } else {
        tracks[[length(tracks)]] <- tracks[[length(tracks)]] +
            labs(x = paste0(chr_nm, " position")) +
            theme(axis.text.x = element_text(), axis.ticks.x = element_line(),
                  axis.title.x = element_text(), axis.line.x = element_line())
    }

    aplot::plot_list(gglist = tracks, ncol = 1, heights = heights)
}


## Count minimum distinct gene TSSs strictly between each distal peak midpoint and its loop target genes
.count_bystander_genes <- function(pg, loop_genes, in_promoter, tss) {
    n <- length(pg)
    ans <- rep(NA_integer_, n)
    idx <- which(!in_promoter & lengths(loop_genes) > 0L)
    if (!length(idx)) return(ans)
    t_chr <- as.character(GenomicRanges::seqnames(tss))
    t_pos <- GenomicRanges::start(tss)
    t_gid <- as.character(tss$gene_id)
    by_chr <- split(seq_along(tss), t_chr)
    ## representative TSS position per (chr, gene)
    key <- paste(t_chr, t_gid, sep = "\r")
    g_med <- tapply(t_pos, key, stats::median)
    p_chr <- as.character(GenomicRanges::seqnames(pg))
    p_mid <- as.integer((GenomicRanges::start(pg) + GenomicRanges::end(pg)) / 2)
    for (i in idx) {
        ch <- p_chr[i]
        ci <- by_chr[[ch]]
        if (is.null(ci) || !length(ci)) next
        gs <- loop_genes[[i]]
        gk <- paste(ch, gs, sep = "\r")
        gpos <- unname(g_med[gk])
        ok <- !is.na(gpos)
        if (!any(ok)) next
        gs <- gs[ok]; gpos <- as.integer(gpos[ok])
        tp <- t_pos[ci]; tg <- t_gid[ci]
        sk <- vapply(seq_along(gs), function(j) {
            lo <- min(p_mid[i], gpos[j]); hi <- max(p_mid[i], gpos[j])
            if (hi - lo <= 1L) return(0L)
            hit <- tp > lo & tp < hi & tg != gs[j]
            length(unique(tg[hit]))
        }, 0L)
        ans[i] <- min(sk)
    }
    ans
}

#' Span- and anchor-matched rewiring control for 3D chromatin loops
#'
#' Permutes partner anchors strictly within the observed loop anchor pool while preserving
#' chromosome, per-anchor degree, and approximate loop span (stratified into `span_bins`
#' logarithmic distance bins). This counterfactual null tests whether functional enhancer-gene
#' enrichment of observed loops comes from specific partner wiring or from active anchor
#' placement and genomic distance alone (symmetric companion to [modControlPairs()]).
#'
#' @param loops a [loopAnno-class] object, `GInteractions`, or anything accepted by [readLoops()].
#' @param span_bins integer number of logarithmic genomic-span quantile bins per chromosome
#'   within which partner anchors are rewired (default 50).
#' @param n_draws integer number of independent rewired loop sets to generate (default 1).
#' @param seed optional integer seed for reproducibility (caller RNG state is restored).
#' @return when `n_draws == 1`, a `GInteractions` object; when `n_draws > 1`, a list of
#'   `n_draws` `GInteractions` objects.
#' @seealso [annotateLoops()], [linkPeaksToGenes()], [modControlPairs()]
#' @examples
#' gi <- InteractionSet::GInteractions(
#'     GenomicRanges::GRanges("chr11", IRanges::IRanges(seq(1e5, 5e5, by = 5e4), width = 1000)),
#'     GenomicRanges::GRanges("chr11", IRanges::IRanges(seq(1.5e5, 5.5e5, by = 5e4), width = 1000))
#' )
#' rewireLoops(gi, span_bins = 2, seed = 1)
#' @export
rewireLoops <- function(loops, span_bins = 50L, n_draws = 1L, seed = NULL) {
    gi <- readLoops(loops)
    n_draws <- as.integer(n_draws)
    span_bins <- max(1L, as.integer(span_bins))
    if (length(n_draws) != 1L || is.na(n_draws) || n_draws < 1L) stop("`n_draws` must be a positive integer.")
    a1 <- InteractionSet::anchors(gi, type = "first")
    a2 <- InteractionSet::anchors(gi, type = "second")
    same_chr <- as.character(GenomicRanges::seqnames(a1)) == as.character(GenomicRanges::seqnames(a2))
    gi <- gi[same_chr]
    if (!length(gi)) stop("no intrachromosomal loops to rewire.")
    a1 <- InteractionSet::anchors(gi, type = "first")
    a2 <- InteractionSet::anchors(gi, type = "second")
    chr <- as.character(GenomicRanges::seqnames(a1))
    m1 <- (GenomicRanges::start(a1) + GenomicRanges::end(a1)) / 2
    m2 <- (GenomicRanges::start(a2) + GenomicRanges::end(a2)) / 2
    span <- pmax(1, abs(m2 - m1))
    ls <- log(span)
    br <- unique(stats::quantile(ls, probs = seq(0, 1, length.out = span_bins + 1L), names = FALSE))
    sbin <- if (length(br) > 2L) cut(ls, br, include.lowest = TRUE, labels = FALSE) else rep(1L, length(gi))
    grp <- split(seq_along(gi), paste(chr, sbin, sep = ":"))

    if (!is.null(seed)) {
        genv <- globalenv()
        old <- if (exists(".Random.seed", envir = genv, inherits = FALSE)) get(".Random.seed", envir = genv) else NULL
        on.exit(if (is.null(old)) rm(".Random.seed", envir = genv) else assign(".Random.seed", old, envir = genv), add = TRUE)
        set.seed(seed)
    }

    one_draw <- function() {
        new_i2 <- seq_along(gi)
        for (idx in grp) {
            if (length(idx) >= 2L) new_i2[idx] <- idx[sample.int(length(idx))]
        }
        InteractionSet::GInteractions(a1, a2[new_i2])
    }

    if (n_draws == 1L) return(one_draw())
    lapply(seq_len(n_draws), function(k) one_draw())
}

.compute_loop_stat <- function(gi) {
    cls <- if ("loop_class" %in% names(S4Vectors::mcols(gi))) {
        factor(S4Vectors::mcols(gi)$loop_class, levels = .loop_classes)
    } else {
        factor(character(0), levels = .loop_classes)
    }
    tab <- table(cls)
    freq <- if (length(gi) == 0L) rep(0, length(tab)) else as.numeric(100 * tab / length(gi))
    data.frame(
        loop_class = factor(names(tab), levels = .loop_classes),
        n = as.integer(tab),
        Frequency = freq
    )
}

#' plotAnnoBar method for `loopAnno` instance
#'
#' @rdname plotAnnoBar-methods
#' @aliases plotAnnoBar,loopAnno-method
#' @exportMethod plotAnnoBar
setMethod(
    "plotAnnoBar", signature(x = "loopAnno"),
    function(x,
             xlab = "",
             ylab = "Percentage(%)",
             title = "Feature Distribution",
             ...) {
        if (missing(title)) title <- "Loop Class Distribution"
        anno.df <- data.frame(
            Feature = x@loopStat$loop_class,
            Frequency = x@loopStat$Frequency
        )
        plotAnnoBar.data.frame(anno.df, xlab = xlab, ylab = ylab, title = title, categoryColumn = 1)
    }
)
