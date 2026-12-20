## Build a tidy 3-tier evidence-graded gene attribution table from a csAnno (and optional loopAnno)
.seq2gene_tiered_single <- function(pa, loops = NULL, tssRegion = NULL, flankDistance = 3000,
                                    TxDb = NULL, annoDb = NULL, ...) {
    if (is.null(tssRegion)) tssRegion <- pa@tssRegion
    pg <- pa@anno
    n_pk <- length(pg)
    tier_levels <- c("Tier1_Promoter", "Tier2_3DLoop", "Tier3_Distal1D")
    empty_df <- data.frame(
        peak_id = character(0), seqnames = character(0), start = integer(0), end = integer(0),
        geneId = character(0), SYMBOL = character(0),
        evidence_tier = factor(character(0), levels = tier_levels),
        nearest_gene = character(0), skipped_bystander = logical(0),
        skipped_bystander_gene = character(0), n_skipped_tss = integer(0),
        loop_span_bp = numeric(0), distanceToTSS = numeric(0), caution = character(0),
        stringsAsFactors = FALSE
    )
    if (!n_pk) return(empty_df)

    seqn <- as.character(GenomicRanges::seqnames(pg))
    st <- GenomicRanges::start(pg)
    en <- GenomicRanges::end(pg)
    pk_id <- paste0(seqn, ":", st, "-", en)
    dist_tss <- if (!is.null(pg$distanceToTSS)) as.numeric(pg$distanceToTSS) else rep(NA_real_, n_pk)
    nearest <- if (!is.null(pg$geneId)) as.character(pg$geneId) else
        if (!is.null(pg$gene_id)) as.character(pg$gene_id) else rep(NA_character_, n_pk)
    nearest_sym <- if (!is.null(pg$SYMBOL)) as.character(pg$SYMBOL) else rep(NA_character_, n_pk)

    in_prom <- if (!is.null(pg$distanceToTSS) && !all(is.na(dist_tss))) {
        !is.na(dist_tss) & dist_tss >= tssRegion[1] & dist_tss <= tssRegion[2]
    } else if (!is.null(pg$annotation)) {
        grepl("^Promoter", pg$annotation)
    } else {
        rep(FALSE, n_pk)
    }

    ## If loops are supplied, run C-vectorized linkPeaksToGenes() to obtain 3D contacts & spans
    lp_df <- NULL
    if (!is.null(loops)) {
        dots <- list(...)
        dots$peak <- pa
        dots$loops <- loops
        if (!is.null(TxDb) && is.null(dots$TxDb)) dots$TxDb <- TxDb
        if (!is.null(annoDb) && is.null(dots$annoDb)) dots$annoDb <- annoDb
        if (is.null(dots$count_bystanders) && !is.null(dots$TxDb)) dots$count_bystanders <- TRUE
        dots$tier <- FALSE
        lp_df <- do.call(linkPeaksToGenes, dots)
        if ("nearest_gene" %in% names(lp_df)) nearest <- as.character(lp_df$nearest_gene)
        if ("nearest_symbol" %in% names(lp_df)) nearest_sym <- as.character(lp_df$nearest_symbol)
        if ("link" %in% names(lp_df) && !is.null(dots$distal_distance)) {
            in_prom <- as.character(lp_df$link) == "promoter"
        }
    }

    ## Compute per-peak loop median span when loops supplied
    pk_span <- rep(NA_real_, n_pk)
    if (!is.null(loops)) {
        gi <- loops@loops
        sp_v <- S4Vectors::mcols(gi)$span
        if (!is.null(sp_v)) {
            reg <- InteractionSet::regions(gi)
            i1 <- InteractionSet::anchorIds(gi, type = "first")
            i2 <- InteractionSet::anchorIds(gi, type = "second")
            a <- c(i1, i2)
            s_e <- c(as.numeric(sp_v), as.numeric(sp_v))
            hits <- suppressWarnings(GenomicRanges::findOverlaps(pg, reg, ignore.strand = TRUE))
            if (length(hits)) {
                qh <- S4Vectors::queryHits(hits)
                sh <- S4Vectors::subjectHits(hits)
                hit_reg <- sort(unique(sh))
                ke <- a %in% hit_reg
                if (any(ke)) {
                    sp_by_anc <- tapply(s_e[ke], factor(a[ke], levels = hit_reg), stats::median, na.rm = TRUE)
                    sh_sp <- as.numeric(sp_by_anc[match(sh, hit_reg)])
                    sp_by_pk <- tapply(sh_sp, qh, stats::median, na.rm = TRUE)
                    pk_span[as.integer(names(sp_by_pk))] <- as.numeric(sp_by_pk)
                }
            }
        }
    }

    rows <- list()

    ## Tier 1: Direct TSS window overlap
    idx1 <- which(in_prom & !is.na(nearest) & nzchar(nearest))
    if (length(idx1)) {
        rows[[length(rows) + 1L]] <- data.frame(
            peak_id = pk_id[idx1], seqnames = seqn[idx1], start = st[idx1], end = en[idx1],
            geneId = nearest[idx1], SYMBOL = nearest_sym[idx1],
            evidence_tier = factor(rep("Tier1_Promoter", length(idx1)), levels = tier_levels),
            nearest_gene = nearest[idx1],
            skipped_bystander = rep(FALSE, length(idx1)),
            skipped_bystander_gene = rep(NA_character_, length(idx1)),
            n_skipped_tss = rep(0L, length(idx1)),
            loop_span_bp = rep(NA_real_, length(idx1)),
            distanceToTSS = dist_tss[idx1],
            caution = rep("direct_tss_overlap", length(idx1)),
            stringsAsFactors = FALSE
        )
    }

    ## Tier 2: Physical 3D chromatin loop contact for non-promoter peaks
    has_tier2 <- rep(FALSE, n_pk)
    if (!is.null(lp_df) && "loop_genes" %in% names(lp_df)) {
        cand2 <- which(!in_prom & nzchar(lp_df$loop_genes))
        if (length(cand2)) {
            has_tier2[cand2] <- TRUE
            lg_split <- strsplit(lp_df$loop_genes[cand2], "/", fixed = TRUE)
            sym_avail <- "loop_symbols" %in% names(lp_df)
            ls_split <- if (sym_avail) strsplit(lp_df$loop_symbols[cand2], "/", fixed = TRUE) else NULL
            nskip_v <- if ("min_skipped_genes" %in% names(lp_df)) as.integer(lp_df$min_skipped_genes[cand2]) else rep(NA_integer_, length(cand2))

            lens <- lengths(lg_split)
            rep_idx <- rep.int(cand2, lens)
            g_vec <- unlist(lg_split, use.names = FALSE)
            s_vec <- if (sym_avail) {
                unlist(Map(function(g, s) {
                    if (length(s) == length(g)) s else rep(NA_character_, length(g))
                }, lg_split, ls_split), use.names = FALSE)
            } else {
                rep(NA_character_, length(g_vec))
            }
            n_vec <- nearest[rep_idx]
            skip_tss_vec <- rep.int(nskip_v, lens)
            skipped <- (!is.na(n_vec) & nzchar(n_vec) & g_vec != n_vec) | (!is.na(skip_tss_vec) & skip_tss_vec > 0L)
            byst_gene <- ifelse(skipped & !is.na(n_vec) & nzchar(n_vec), n_vec, NA_character_)

            rows[[length(rows) + 1L]] <- data.frame(
                peak_id = pk_id[rep_idx], seqnames = seqn[rep_idx], start = st[rep_idx], end = en[rep_idx],
                geneId = g_vec, SYMBOL = s_vec,
                evidence_tier = factor(rep("Tier2_3DLoop", length(rep_idx)), levels = tier_levels),
                nearest_gene = n_vec,
                skipped_bystander = as.logical(skipped),
                skipped_bystander_gene = byst_gene,
                n_skipped_tss = as.integer(skip_tss_vec),
                loop_span_bp = pk_span[rep_idx],
                distanceToTSS = dist_tss[rep_idx],
                caution = rep("candidate_3d_contact_verify_rewireLoops", length(rep_idx)),
                stringsAsFactors = FALSE
            )
        }
    }

    ## Tier 3: 1D nearest-TSS fallback for distal peaks without 3D loop gene support
    idx3 <- which(!in_prom & !has_tier2 & !is.na(nearest) & nzchar(nearest))
    if (length(idx3)) {
        d3 <- dist_tss[idx3]
        caut3 <- ifelse(is.na(d3) | abs(d3) > flankDistance,
                        "distal_1d_fallback_distance_decay_caution",
                        "flanking_1d_proximity_caution")
        rows[[length(rows) + 1L]] <- data.frame(
            peak_id = pk_id[idx3], seqnames = seqn[idx3], start = st[idx3], end = en[idx3],
            geneId = nearest[idx3], SYMBOL = nearest_sym[idx3],
            evidence_tier = factor(rep("Tier3_Distal1D", length(idx3)), levels = tier_levels),
            nearest_gene = nearest[idx3],
            skipped_bystander = rep(FALSE, length(idx3)),
            skipped_bystander_gene = rep(NA_character_, length(idx3)),
            n_skipped_tss = rep(NA_integer_, length(idx3)),
            loop_span_bp = rep(NA_real_, length(idx3)),
            distanceToTSS = d3,
            caution = caut3,
            stringsAsFactors = FALSE
        )
    }

    if (!length(rows)) return(empty_df)
    out <- do.call(rbind, rows)
    ## Fill missing SYMBOL via annoDb if requested
    if (!is.null(annoDb) && any(is.na(out$SYMBOL)) && !is.null(TxDb)) {
        miss <- is.na(out$SYMBOL) & !is.na(out$geneId) & nzchar(out$geneId)
        if (any(miss)) {
            sym_map <- tryCatch(.gene_symbols(unique(out$geneId[miss]), TxDb, annoDb), error = function(e) NULL)
            if (!is.null(sym_map)) out$SYMBOL[miss] <- unname(sym_map[out$geneId[miss]])
        }
    }
    rownames(out) <- NULL
    out
}

#' Associate genomic regions or chromatin loops with candidate genes
#'
#' Maps 1D genomic regions (`GRanges`, `regionAnno` / `csAnno`, or grouped
#' `regionAnnoList` / `csAnnoList`) to host, promoter-proximal, and flanking genes
#' in a many-to-many mapping, or bridges straight to 3D chromatin loop partner genes
#' when `loops` (`loopAnno`) is supplied (or when `seq` itself is a `loopAnno`).
#'
#' When `tier = TRUE`, classifies every peak-to-gene attribution into three explicit
#' evidence tiers:
#' \itemize{
#'   \item \code{Tier1_Promoter}: direct TSS promoter window overlap.
#'   \item \code{Tier2_3DLoop}: distal peak connected to a promoter anchor via physical
#'     3D chromatin loop contact (`loops`), explicitly flagging `skipped_bystander = TRUE`
#'     whenever the 3D partner skips the closest 1D linear TSS.
#'   \item \code{Tier3_Distal1D}: distal 1D nearest-TSS fallback with distance-decay caution.
#' }
#'
#' @title seq2gene
#' @param seq A `GRanges`, `regionAnno` (`csAnno`), `regionAnnoList` (`csAnnoList`),
#'   or `loopAnno` object.
#' @param tssRegion Numeric vector of length 2 giving the promoter window around TSS.
#' @param flankDistance Numeric flanking search radius in bp.
#' @param TxDb Optional `TxDb` object (required when `seq` is an unannotated `GRanges`).
#' @param sameStrand Logical; whether to restrict to same-strand genes.
#' @param loops Optional `loopAnno` (or `GInteractions` when `TxDb` is supplied)
#'   to link regions to distal loop-partner candidate genes via [linkPeaksToGenes()].
#' @param tier Logical; if `FALSE` (default), preserves legacy return types (character
#'   vector of unique gene IDs for 1D objects, named list of gene-ID vectors for
#'   `regionAnnoList` ready for `clusterProfiler::compareCluster()`, or the
#'   [linkPeaksToGenes()] data.frame when `loops` is supplied). If `TRUE`, returns
#'   a tidy evidence-tiered `data.frame` with columns `evidence_tier`,
#'   `skipped_bystander`, `skipped_bystander_gene`, `loop_span_bp`, and `distanceToTSS`.
#' @param annoDb Optional `OrgDb` annotation package name (e.g. `"org.Hs.eg.db"`) used
#'   to populate `SYMBOL` when `tier = TRUE`.
#' @param ... Additional arguments forwarded to [linkPeaksToGenes()] when
#'   `loops` is supplied (such as `gene_ids`, `anchor_flank`, `count_bystanders`).
#' @return A character vector of unique gene IDs (or named list for `regionAnnoList`),
#'   a [linkPeaksToGenes()] data.frame when `loops` is supplied with `tier = FALSE`,
#'   or a tidy 3-tier evidence-graded `data.frame` when `tier = TRUE`.
#' @export
#' @examples
#' data(seq2gene_result)
#' head(seq2gene_result)
#' @importFrom yulab.utils get_cache_element update_cache_item
#' @author Guangchuang Yu
seq2gene <- function(seq,
                     tssRegion = c(-1000, 1000),
                     flankDistance = 3000,
                     TxDb = NULL,
                     sameStrand = FALSE,
                     loops = NULL,
                     tier = FALSE,
                     annoDb = NULL,
                     ...) {
    ## Grouped regionAnnoList / csAnnoList dispatch -> 1-line compareCluster() bridge
    if (is(seq, "csAnnoList")) {
        nms <- names(seq)
        if (is.null(nms)) nms <- paste0("Group", seq_along(seq))
        if (isTRUE(tier)) {
            dfs <- lapply(seq_along(seq), function(i) {
                d <- seq2gene(seq[[i]], tssRegion = tssRegion, flankDistance = flankDistance,
                              TxDb = TxDb, sameStrand = sameStrand, loops = loops,
                              tier = TRUE, annoDb = annoDb, ...)
                if (nrow(d)) {
                    cbind(.id = rep(nms[i], nrow(d)), d, stringsAsFactors = FALSE)
                } else {
                    cbind(.id = character(0), d, stringsAsFactors = FALSE)
                }
            })
            out <- do.call(rbind, dfs)
            rownames(out) <- NULL
            return(out)
        }
        res_list <- lapply(seq_along(seq), function(i) {
            seq2gene(seq[[i]], tssRegion = tssRegion, flankDistance = flankDistance,
                     TxDb = TxDb, sameStrand = sameStrand, loops = loops,
                     tier = FALSE, annoDb = annoDb, ...)
        })
        return(stats::setNames(res_list, nms))
    }

    if (isTRUE(tier)) {
        pa <- if (is(seq, "csAnno")) {
            seq
        } else if (is(seq, "GRanges") && !is.null(TxDb)) {
            annotateSeq(seq, tssRegion = tssRegion, TxDb = TxDb,
                        annoDb = annoDb, sameStrand = sameStrand, verbose = FALSE)
        } else {
            stop("When `tier = TRUE`, `seq` must be a regionAnno (csAnno), regionAnnoList, or GRanges with `TxDb`.")
        }
        la <- NULL
        if (!is.null(loops)) {
            la <- if (is(loops, "loopAnno")) {
                loops
            } else if (!is.null(TxDb)) {
                annotateLoops(loops, TxDb = TxDb, tssRegion = tssRegion,
                              annoDb = annoDb, verbose = FALSE)
            } else {
                stop("`loops` must be a loopAnno object (or supply `TxDb` to annotate it).")
            }
        }
        tss_use <- if (missing(tssRegion) && is(seq, "csAnno")) pa@tssRegion else tssRegion
        return(.seq2gene_tiered_single(pa, loops = la, tssRegion = tss_use,
                                       flankDistance = flankDistance, TxDb = TxDb,
                                       annoDb = annoDb, ...))
    }

    if (!is.null(loops)) {
        pa <- if (is(seq, "csAnno")) {
            seq
        } else if (is(seq, "GRanges") && !is.null(TxDb)) {
            annotateSeq(seq, tssRegion = tssRegion, TxDb = TxDb,
                        sameStrand = sameStrand, verbose = FALSE)
        } else {
            stop("When `loops` is supplied, `seq` must be a regionAnno (csAnno) or a GRanges with `TxDb`.")
        }
        la <- if (is(loops, "loopAnno")) {
            loops
        } else if (!is.null(TxDb)) {
            annotateLoops(loops, TxDb = TxDb, tssRegion = tssRegion, verbose = FALSE)
        } else {
            stop("`loops` must be a loopAnno object (or supply `TxDb` to annotate it).")
        }
        return(linkPeaksToGenes(peak = pa, loops = la, ...))
    }

    if (is(seq, "loopAnno")) {
        mc <- S4Vectors::mcols(seq@loops)
        g <- unique(c(unlist(as.list(mc$anchor1_genes)), unlist(as.list(mc$anchor2_genes))))
        g <- g[!is.na(g) & nzchar(g)]
        return(as.character(g))
    }

    if (is(seq, "csAnno")) {
        if (missing(tssRegion)) tssRegion <- seq@tssRegion
        if (!is.null(TxDb) && !is(TxDb, "GRanges")) {
            seq <- seq@anno
        } else {
            df <- as.data.frame(seq@anno)
            keep <- rep(TRUE, nrow(df))
            if ("distanceToTSS" %in% names(df)) {
                d <- df$distanceToTSS
                keep <- !is.na(d) & (abs(d) <= flankDistance | (d >= tssRegion[1] & d <= tssRegion[2]))
            }
            genes <- if ("geneId" %in% names(df)) {
                as.character(df$geneId[keep])
            } else if ("gene_id" %in% names(df)) {
                as.character(df$gene_id[keep])
            } else {
                character(0)
            }
            if ("flank_geneIds" %in% names(df)) {
                fg <- unlist(strsplit(stats::na.omit(as.character(df$flank_geneIds)), ";[[:space:]]*"))
                genes <- c(genes, fg)
            }
            genes <- unique(genes[!is.na(genes) & nzchar(genes)])
            return(genes)
        }
    }

    if (is.null(TxDb)) {
        stop("`TxDb` must be supplied when `seq` is an unannotated GRanges.")
    }

    .epiSeekerEnv(TxDb, item = epiSeekerCache)
    exonList <- get_cache_element(item = epiSeekerCache, elements = "exonList")
    if (is.null(exonList)) {
        exonList <- exonsBy(TxDb)
        update_cache_item(item = epiSeekerCache, list("exonList" = exonList))
    }
    exons <- getGenomicAnnotation.internal(seq, exonList, type = "Exon", sameStrand = sameStrand)

    intronList <- get_cache_element(item = epiSeekerCache, elements = "intronList")
    if (is.null(intronList)) {
        intronList <- intronsByTranscript(TxDb)
        update_cache_item(item = epiSeekerCache, list("intronList" = intronList))
    }
    introns <- getGenomicAnnotation.internal(seq, intronList, type = "Intron", sameStrand = sameStrand)

    exonGenes <- if (is.list(exons)) exons$gene else character(0)
    intronGenes <- if (is.list(introns)) introns$gene else character(0)

    genes <- c(exonGenes, intronGenes)
    genes <- gsub("\\w+\\.*\\d*/(\\d+)", "\\1", genes)

    features <- getGene(TxDb, by = "gene")
    idx.dist <- getNearestFeatureIndicesAndDistances(seq, features, sameStrand = sameStrand)
    nearestFeatures <- features[idx.dist$index]
    distance <- idx.dist$distance

    nearest_genes <- mcols(nearestFeatures[abs(distance) < flankDistance |
                          (distance > tssRegion[1] & distance < tssRegion[2])])[["gene_id"]]
    genes <- c(genes, nearest_genes)
    return(unique(genes))
}
