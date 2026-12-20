## Deterministic evidence auditing for epiSeeker interpret() records.
## Mirrors the reviewer-hardened v2 audit contract of clusterProfiler::evidence_status()
## (gene/entity grounding + per-statement audit + guardrail/check-contradiction detection)
## without requiring any LLM API call or network access.

.seq_audit_stopwords <- c(
    "NOT", "AND", "FOR", "THE", "ALL", "ARE", "WAS", "HAS", "CAN", "MAY", "BUT",
    "ONE", "TWO", "PER", "LOW", "OUT", "TOP", "END", "TSS", "DMR", "DMRS", "MSP",
    "MSPS", "ATAC", "CHIP", "WGBS", "DNA", "RNA", "GO", "BP", "CC", "MF", "KEGG",
    "ORA", "GSEA", "FDR", "NES", "IQR", "QC", "FPR", "CMH", "RLE", "API", "LLM",
    "SHA", "MD5", "BED", "BEDPE", "CGI", "CPG", "LCR", "GEO", "ENCODE", "PBMC",
    "PBMCS", "HG19", "HG38", "MM10", "GRCH37", "GRCH38", "T2T", "CHM13", "WARN",
    "STOP", "NOTE", "PASS", "NONE", "KB", "MB", "OR", "CI", "SD", "SE", "ID", "IDS",
    "POL", "POLII", "II", "III", "IV", "VI", "PET", "HIC", "HICHIP", "CHIAPET",
    "HICCUPS", "FIRE", "NUC", "MODKIT", "FIBER", "TXDB", "ORGDB", "UCSC", "NCBI",
    "TRUE", "FALSE", "NULL", "NA", "OK", "INCOMPLETE", "CONSISTENT", "INCONSISTENT",
    "DISTAL", "INTRON", "EXON", "UTR", "PROMOTER", "INTERGENIC", "UPSTREAM", "DOWNSTREAM",
    "K562", "HEPG2", "MCF7", "LNCAP", "COLO829BL", "AD", "MCI", "NK", "DC", "MONO"
)

.seq_split_statements <- function(txt) {
    if (is.null(txt) || !length(txt)) return(character(0))
    s <- paste(unlist(txt), collapse = " ")
    s <- trimws(gsub("\\s+", " ", s))
    if (!nzchar(s)) return(character(0))
    parts <- unlist(strsplit(s, "(?<=[.!?;])\\s+", perl = TRUE))
    parts <- trimws(parts)
    parts[nzchar(parts)]
}

## Extract deterministic evidence pools from attr(res, "evidence") (a seq_digest)
.seq_evidence_pools <- function(ev, entry_point = NA_character_) {
    direct <- character(0)
    candidate <- character(0)
    tracks <- character(0)
    regions <- character(0)

    if (is.list(ev) && is.list(ev$evidence)) {
        e <- ev$evidence
        ## csAnno
        if (!is.null(e$promoter_genes)) direct <- c(direct, unlist(e$promoter_genes))
        if (!is.null(e$shared_promoter_genes)) direct <- c(direct, unlist(e$shared_promoter_genes))
        if (!is.null(e$specific_promoter_genes)) direct <- c(direct, unlist(e$specific_promoter_genes))
        if (!is.null(e$distal_genes)) candidate <- c(candidate, unlist(e$distal_genes))
        if (!is.null(e$all_genes)) candidate <- c(candidate, unlist(e$all_genes))
        if (is.data.frame(e$regions) && nrow(e$regions)) {
            if ("gene" %in% names(e$regions)) direct <- c(direct, as.character(e$regions$gene))
            if (all(c("seqnames", "start", "end") %in% names(e$regions))) {
                regions <- c(regions, paste0(e$regions$seqnames, ":", e$regions$start, "-", e$regions$end))
            }
        }
        if (is.data.frame(e$overlap) && nrow(e$overlap)) {
            for (col in intersect(c("label", "target", "sample", "gsm", "TF", "factor"), names(e$overlap))) {
                tracks <- c(tracks, as.character(e$overlap[[col]]))
            }
        }
        ## bmData
        if (is.data.frame(e$clusters) && nrow(e$clusters)) {
            if ("gene" %in% names(e$clusters)) direct <- c(direct, as.character(e$clusters$gene))
            if (all(c("seqnames", "start", "end") %in% names(e$clusters))) {
                regions <- c(regions, paste0(e$clusters$seqnames, ":", e$clusters$start, "-", e$clusters$end))
            }
        }
        ## loopAnno: promoter hubs are observed, loop partners are candidate links
        if (is.data.frame(e$gene_hubs) && "gene" %in% names(e$gene_hubs)) {
            candidate <- c(candidate, as.character(e$gene_hubs$gene))
        }
    }

    ## Also scan digest text for explicitly listed genes/coordinates (e.g. loop peak_links / top regions)
    if (is.list(ev) && is.character(ev$text) && length(ev$text)) {
        txt <- paste(ev$text, collapse = "\n")
        rg <- unique(unlist(regmatches(txt, gregexpr("chr[0-9XYM]+:[0-9]+-[0-9]+", txt))))
        regions <- c(regions, rg)
        if (identical(entry_point, "interpret,loopAnno") && is.list(ev$sections) &&
            is.character(ev$sections$peak_links)) {
            pl_tok <- unique(unlist(regmatches(ev$sections$peak_links,
                                               gregexpr("\\b[A-Z][A-Z0-9-]{1,12}\\b", ev$sections$peak_links))))
            candidate <- c(candidate, setdiff(pl_tok, .seq_audit_stopwords))
        }
    }

    clean_u <- function(v) {
        v <- unique(toupper(trimws(as.character(v))))
        v[!is.na(v) & nzchar(v) & v != "NA"]
    }
    direct <- clean_u(direct)
    candidate <- setdiff(clean_u(candidate), direct)
    tracks <- clean_u(tracks)
    regions <- unique(trimws(as.character(regions)))
    regions <- regions[!is.na(regions) & nzchar(regions)]

    list(direct = direct, candidate = candidate, tracks = tracks, regions = regions,
         all_genes = unique(c(direct, candidate)))
}

## Extract candidate gene symbols from a statement text
.seq_extract_genes <- function(txt, all_genes, vocab = NULL) {
    if (!nzchar(txt)) return(character(0))
    ## Strip coordinate strings so "chr8:127729415-127748111" is not parsed as gene tokens
    clean <- gsub("chr[0-9XYM]+:[0-9]+-[0-9]+", " ", txt)
    caps <- unique(unlist(regmatches(clean, gregexpr("\\b[A-Z][A-Z0-9-]{1,12}\\b", clean))))
    ## Keep hyphenated symbols (e.g. IFNG-AS1, HLA-DRA) and also check split tokens if in evidence
    parts <- unlist(strsplit(caps[grepl("-", caps)], "-", fixed = TRUE))
    cand_caps <- unique(c(caps, parts[parts %in% all_genes]))
    ## Title-case symbols (mouse, e.g., Ppp1r1b, Mbp, Satb2)
    title_raw <- unique(unlist(regmatches(clean, gregexpr("\\b[A-Z][a-z][A-Za-z0-9-]{1,11}\\b", clean))))
    title_up <- toupper(title_raw)

    in_ev_caps <- cand_caps[cand_caps %in% all_genes]
    in_ev_title <- title_up[title_up %in% all_genes]
    ## Out-of-evidence tokens only flagged when confirmed against OrgDb / supplied gene vocabulary
    ooe_caps <- character(0)
    ooe_title <- character(0)
    if (!is.null(vocab) && length(vocab)) {
        v_up <- toupper(vocab)
        cand_filt <- setdiff(cand_caps, c(all_genes, .seq_audit_stopwords))
        ## Require >= 3 chars or containing a digit to avoid English abbreviations matching rare symbols
        keep_c <- cand_filt %in% v_up & (nchar(cand_filt) >= 3L | grepl("[0-9]", cand_filt))
        ooe_caps <- cand_filt[keep_c]
        keep_t <- (title_raw %in% vocab) & !(title_up %in% all_genes) &
            !(title_up %in% .seq_audit_stopwords) & (grepl("[0-9]", title_raw) | nchar(title_raw) >= 4L)
        ooe_title <- title_up[keep_t]
    }
    unique(c(in_ev_caps, in_ev_title, ooe_caps, ooe_title))
}

## Flatten fields of a seq_interpretation into (cluster, field, text) rows
.seq_extract_fields <- function(res) {
    rows <- list()
    add_row <- function(cl, f, txt) {
        s <- trimws(paste(unlist(txt), collapse = " "))
        if (nzchar(s) && !identical(tolower(s), "none")) {
            rows[[length(rows) + 1L]] <<- data.frame(cluster = cl, field = f, text = s,
                                                     stringsAsFactors = FALSE)
        }
    }
    for (f in names(res)) {
        val <- res[[f]]
        if (is.null(val)) next
        if (identical(f, "candidates") && is.list(val)) {
            for (k in seq_along(val)) {
                item <- val[[k]]
                if (is.list(item)) add_row("Default", "candidates", paste(item$label, item$support, sep = ": "))
            }
        } else if (identical(f, "group_profiles") && is.list(val)) {
            for (item in val) {
                if (is.list(item)) {
                    g <- if (!is.null(item$group)) as.character(item$group)[1] else "Group"
                    add_row(g, "group_profiles", item$profile)
                }
            }
        } else if (identical(f, "assay_consistency") && is.list(val)) {
            add_row("Default", "assay_consistency", paste(val$verdict, val$reason, sep = ": "))
        } else if (is.character(val) || is.atomic(val)) {
            add_row("Default", f, val)
        }
    }
    if (!length(rows)) {
        return(data.frame(cluster = character(0), field = character(0), text = character(0),
                          stringsAsFactors = FALSE))
    }
    do.call(rbind, rows)
}

#' Deterministic evidence and guardrail audit for `interpret()` results
#'
#' Checks every gene symbol, genomic coordinate, and statement produced by
#' [interpret()] (`csAnno`, `csAnnoList`, `bmData`, or `loopAnno`) against the
#' closed-evidence digest stored in `attr(res, "evidence")` without calling any
#' language model. Designed as the `epiSeeker` counterpart to
#' `clusterProfiler::evidence_status()` so end-to-end regulomic-to-pathway
#' workflows share one deterministic auditing contract.
#'
#' Re-auditing saved `interpret()` records requires **no API key** and no
#' network access; generating new records via [interpret()] requires a reachable
#' model endpoint and credentials.
#'
#' @param res A `seq_interpretation` object returned by [interpret()], or loaded
#'   from disk via [readRDS()].
#' @param x Optional source object (`csAnno`, `csAnnoList`, `bmData`, or
#'   `loopAnno`) used to augment the digest gene pool when needed.
#' @param OrgDb Optional `OrgDb` annotation package (or package name string)
#'   supplying a valid gene-symbol vocabulary for detecting out-of-evidence
#'   gene mentions.
#' @param symbols Optional character vector of valid gene symbols (alternative
#'   to `OrgDb`).
#' @return A `data.frame` with columns `cluster`, `field`, `gene`,
#'   `entity_type` (`"gene"`, `"region"`, or `"reference_track"`),
#'   `evidence_tier` (`"direct_or_promoter"`, `"candidate_distal_or_loop"`,
#'   `"reference_track"`, or `"out_of_evidence"`), and `status` (`"observed"`
#'   or `"out_of_evidence"`). Two deterministic audit attributes are attached:
#'   * `attr(out, "statement_audit")`: sentence-level `data.frame` classifying
#'     each statement as `"directly_grounded"`, `"candidate_link_only"`,
#'     `"check_contradicted"`, or `"hypothesis_or_unlinked"`, plus
#'     `overclaim_warning` (e.g. causal claims on 3D loop partners or
#'     uncalibrated co-opening).
#'   * `attr(out, "summary")`: list with gene-level and statement-level
#'     grounding rates and check-contradiction counts.
#' @seealso [interpret-epiSeeker], [interpret-base-pair], `clusterProfiler::provenance()`
#' @examples
#' f <- system.file("extdata", "cached_interpret_record.rds", package = "epiSeeker")
#' if (nzchar(f) && file.exists(f)) {
#'     rec <- readRDS(f)
#'     aud <- seq_evidence_status(rec)
#'     attr(aud, "summary")
#'     head(attr(aud, "statement_audit"))
#' }
#' @export
seq_evidence_status <- function(res, x = NULL, OrgDb = NULL, symbols = NULL) {
    if (!inherits(res, "seq_interpretation") && !is.list(res)) {
        stop("`res` must be a `seq_interpretation` object returned by interpret().")
    }
    ev <- attr(res, "evidence")
    prov <- attr(res, "provenance")
    entry_point <- if (is.list(prov) && !is.null(prov$entry_point)) as.character(prov$entry_point)[1] else NA_character_

    if (is.null(symbols) && !is.null(OrgDb)) {
        if (is.character(OrgDb) && length(OrgDb) == 1L && requireNamespace(OrgDb, quietly = TRUE)) {
            OrgDb <- getExportedValue(OrgDb, OrgDb)
        }
        if (!is.character(OrgDb)) {
            symbols <- tryCatch(AnnotationDbi::keys(OrgDb, keytype = "SYMBOL"), error = function(e) NULL)
        }
    }

    pools <- .seq_evidence_pools(ev, entry_point = entry_point)
    ## Augment from optional source object x if supplied
    if (!is.null(x)) {
        if (methods::is(x, "csAnno")) {
            g <- .region_gene(as.data.frame(x@anno))
            pools$all_genes <- unique(c(pools$all_genes, toupper(g[!is.na(g)])))
        } else if (methods::is(x, "loopAnno")) {
            mc <- S4Vectors::mcols(x@loops)
            g <- unlist(c(as.list(mc$anchor1_symbols), as.list(mc$anchor2_symbols)))
            pools$candidate <- unique(c(pools$candidate, toupper(as.character(g))))
            pools$all_genes <- unique(c(pools$direct, pools$candidate))
        }
    }

    ## Detect active check flags in digest / provenance
    qc_inconsistent <- is.list(ev) && is.list(ev$assay_qc) && isFALSE(ev$assay_qc$consistent)
    build_suspect <- is.list(ev) && is.character(ev$text) &&
        any(grepl("GENOME BUILD SUSPECT|extend beyond the chromosome ends", ev$text, ignore.case = TRUE))
    is_loop_rec <- identical(entry_point, "interpret,loopAnno") ||
        (is.list(ev) && is.list(ev$evidence) && !is.null(ev$evidence$gene_hubs))

    fld_df <- .seq_extract_fields(res)
    ent_rows <- list()
    stmt_rows <- list()

    ## Causal overclaim regex (disallowed on loops / raw accessibility / uncalibrated co-opening)
    overclaim_re <- "\\b(regulates|regulated by|directly activates|drives expression|establishes? (as )?target|proves? (regulation|target|coordination)|synergistic co-open)\\b"
    negation_re <- "\\b(not|never|cannot|no evidence|candidate|do not|does not|not assessable)\\b"

    for (i in seq_len(nrow(fld_df))) {
        cl <- fld_df$cluster[i]
        f <- fld_df$field[i]
        txt <- fld_df$text[i]

        ## Entity-level audit (genes + explicit regions + reference tracks)
        genes <- .seq_extract_genes(txt, pools$all_genes, vocab = symbols)
        for (g in genes) {
            tier <- if (g %in% pools$direct) "direct_or_promoter" else
                if (g %in% pools$candidate) "candidate_distal_or_loop" else "out_of_evidence"
            ent_rows[[length(ent_rows) + 1L]] <- data.frame(
                cluster = cl, field = f, gene = g, entity_type = "gene",
                evidence_tier = tier,
                status = if (tier == "out_of_evidence") "out_of_evidence" else "observed",
                stringsAsFactors = FALSE
            )
        }
        rgs <- unique(unlist(regmatches(txt, gregexpr("chr[0-9XYM]+:[0-9]+-[0-9]+", txt))))
        for (rg in rgs) {
            hit <- rg %in% pools$regions
            ent_rows[[length(ent_rows) + 1L]] <- data.frame(
                cluster = cl, field = f, gene = rg, entity_type = "region",
                evidence_tier = if (hit) "direct_or_promoter" else "out_of_evidence",
                status = if (hit) "observed" else "out_of_evidence",
                stringsAsFactors = FALSE
            )
        }

        ## Statement-level audit
        stmts <- .seq_split_statements(txt)
        for (st in stmts) {
            sg <- .seq_extract_genes(st, pools$all_genes, vocab = symbols)
            sr <- unique(unlist(regmatches(st, gregexpr("chr[0-9XYM]+:[0-9]+-[0-9]+", st))))
            n_dir <- sum(sg %in% pools$direct) + sum(sr %in% pools$regions)
            n_cand <- sum(sg %in% pools$candidate)
            n_ooe <- sum(!(sg %in% pools$all_genes)) + sum(!(sr %in% pools$regions))

            has_overclaim <- grepl(overclaim_re, st, ignore.case = TRUE, perl = TRUE) &&
                !grepl(negation_re, st, ignore.case = TRUE, perl = TRUE)
            contradicted <- FALSE
            if (qc_inconsistent && identical(f, "assay_consistency") &&
                grepl("\\bConsistent\\b", st) && !grepl("\\bInconsistent\\b", st)) {
                contradicted <- TRUE
            }
            if (build_suspect && grepl("\\b(build is consistent|reliable annotation|valid coordinates)\\b",
                                       st, ignore.case = TRUE)) {
                contradicted <- TRUE
            }
            if (is_loop_rec && has_overclaim) {
                contradicted <- TRUE
            }

            audit_cls <- if (contradicted) {
                "check_contradicted"
            } else if (n_ooe > 0L) {
                "hypothesis_or_unlinked"
            } else if (n_cand > 0L && (is_loop_rec || n_dir == 0L)) {
                "candidate_link_only"
            } else if (n_dir > 0L || grepl("[0-9]+(\\.[0-9]+)?%", st)) {
                "directly_grounded"
            } else {
                "hypothesis_or_unlinked"
            }

            stmt_rows[[length(stmt_rows) + 1L]] <- data.frame(
                cluster = cl, field = f, statement = st,
                n_observed = as.integer(n_dir + n_cand),
                n_out_of_evidence = as.integer(n_ooe),
                overclaim_warning = isTRUE(has_overclaim),
                check_contradicted = isTRUE(contradicted),
                audit_class = audit_cls,
                stringsAsFactors = FALSE
            )
        }
    }

    out <- if (length(ent_rows)) {
        df <- do.call(rbind, ent_rows)
        df <- df[!duplicated(df[, c("cluster", "field", "gene", "entity_type")]), , drop = FALSE]
        rownames(df) <- NULL
        df
    } else {
        data.frame(cluster = character(0), field = character(0), gene = character(0),
                   entity_type = character(0), evidence_tier = character(0),
                   status = character(0), stringsAsFactors = FALSE)
    }

    sa <- if (length(stmt_rows)) {
        df <- do.call(rbind, stmt_rows)
        rownames(df) <- NULL
        df
    } else {
        data.frame(cluster = character(0), field = character(0), statement = character(0),
                   n_observed = integer(0), n_out_of_evidence = integer(0),
                   overclaim_warning = logical(0), check_contradicted = logical(0),
                   audit_class = character(0), stringsAsFactors = FALSE)
    }

    n_ent <- nrow(out)
    n_obs <- sum(out$status == "observed")
    n_st <- nrow(sa)
    attr(out, "statement_audit") <- sa
    attr(out, "summary") <- list(
        entry_point = entry_point,
        n_entities = n_ent,
        n_observed = n_obs,
        n_out_of_evidence = n_ent - n_obs,
        entity_grounding_rate = if (n_ent > 0L) round(n_obs / n_ent, 4) else NA_real_,
        n_statements = n_st,
        n_directly_grounded = sum(sa$audit_class == "directly_grounded"),
        n_candidate_link_only = sum(sa$audit_class == "candidate_link_only"),
        n_check_contradicted = sum(sa$audit_class == "check_contradicted"),
        n_hypothesis_or_unlinked = sum(sa$audit_class == "hypothesis_or_unlinked"),
        n_overclaim_warnings = sum(sa$overclaim_warning)
    )
    out
}

#' @rdname seq_evidence_status
#' @param ... Additional arguments forwarded to [seq_evidence_status()].
#' @export
verify_interpretation <- function(x, ...) {
    seq_evidence_status(x, ...)
}
