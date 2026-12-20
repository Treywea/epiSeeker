## Zero-copy 1-line upstream bridges for single-cell chromatin (Seurat v5 / Signac,
## ArchR, SnapATAC2) and long-read base modification callers (modkit, fibertools).
## Optional third-party packages are resolved dynamically with zero new hard Imports.

.has_opt_pkg <- function(pkg) {
    isTRUE(nzchar(system.file(package = pkg)))
}

.opt_pkg_call <- function(pkg, fn, ...) {
    if (!.has_opt_pkg(pkg)) return(NULL)
    ns <- tryCatch(loadNamespace(pkg), error = function(e) NULL)
    if (is.null(ns)) return(NULL)
    f <- tryCatch(getExportedValue(ns, fn), error = function(e) NULL)
    if (!is.function(f)) return(NULL)
    tryCatch(f(...), error = function(e) NULL)
}

## Parse region coordinate strings ("chr1-100-500", "chr1:100-500", "chr1_100_500") into GRanges
.parse_region_strings <- function(ids) {
    ids <- trimws(as.character(ids))
    ids <- ids[!is.na(ids) & nzchar(ids)]
    if (!length(ids)) {
        return(GenomicRanges::GRanges())
    }
    p <- regmatches(ids, regexec("^([^:_-]+(?:_[^:_-]+)*)[:_-]([0-9]+)[-:_-]([0-9]+)$", ids))
    ok <- lengths(p) == 4L
    if (!any(ok)) {
        stop("Could not parse genomic coordinates from strings (expected 'chr1-100-500' or 'chr1:100-500').")
    }
    if (any(!ok)) {
        warning(sum(!ok), " unparseable region string(s) were skipped.", call. = FALSE)
    }
    p <- p[ok]
    chr <- vapply(p, `[`, character(1), 2L)
    st <- as.integer(vapply(p, `[`, character(1), 3L))
    en <- as.integer(vapply(p, `[`, character(1), 4L))
    gr <- GenomicRanges::GRanges(chr, IRanges::IRanges(st, en))
    S4Vectors::mcols(gr)$region_id <- ids[ok]
    gr
}

## Detect whether a data.frame looks like a wide SnapATAC2 marker table (each column holds "chr:start-end")
.is_wide_region_df <- function(df) {
    if (!is.data.frame(df) || !ncol(df) || !nrow(df)) return(FALSE)
    if (any(c("seqnames", "chr", "chrom", "start", "end", "cluster", "group", "cell_type", "celltype", "Cluster", "group_name") %in% names(df))) {
        return(FALSE)
    }
    pat <- "^[^:_-]+[:_-][0-9]+[-:_][0-9]+$"
    hits <- vapply(df, function(col) {
        vals <- as.character(col)
        vals <- vals[!is.na(vals) & nzchar(vals)]
        length(vals) > 0L && mean(grepl(pat, vals)) >= 0.8
    }, logical(1))
    all(hits)
}

## Filter marker data.frame by optional log2FC / padj / top_n before building GRangesList
.filter_marker_df <- function(df, group_col, min_log2fc = NULL, max_padj = NULL, top_n = NULL) {
    fc_col <- intersect(c("avg_log2FC", "avg_logFC", "Log2FC", "log2fc", "log2FC", "logFC", "log2FoldChange"), names(df))[1]
    padj_col <- intersect(c("p_val_adj", "FDR", "padj", "p.adjust", "qval", "adj_p_val"), names(df))[1]
    keep <- rep(TRUE, nrow(df))
    if (!is.null(min_log2fc) && !is.na(fc_col)) {
        fc_v <- suppressWarnings(as.numeric(df[[fc_col]]))
        keep <- keep & !is.na(fc_v) & fc_v >= min_log2fc
    }
    if (!is.null(max_padj) && !is.na(padj_col)) {
        pa_v <- suppressWarnings(as.numeric(df[[padj_col]]))
        keep <- keep & (is.na(pa_v) | pa_v <= max_padj)
    }
    df <- df[keep, , drop = FALSE]
    if (!nrow(df)) stop("No marker peaks remain after applying `min_log2fc` / `max_padj` filters.")
    if (!is.null(top_n) && is.finite(top_n) && top_n > 0L) {
        grp <- as.character(df[[group_col]])
        split_idx <- split(seq_len(nrow(df)), factor(grp, levels = unique(grp)))
        picked <- unlist(lapply(split_idx, function(ii) {
            if (!is.na(fc_col)) {
                ord <- order(-suppressWarnings(as.numeric(df[[fc_col]][ii])),
                             if (!is.na(padj_col)) suppressWarnings(as.numeric(df[[padj_col]][ii])) else seq_along(ii))
                ii <- ii[ord]
            }
            utils::head(ii, as.integer(top_n))
        }), use.names = FALSE)
        df <- df[picked, , drop = FALSE]
    }
    df
}

## Extract GRangesList from a Seurat v5 / Signac object (real or lightweight S3/S4 mock)
.seurat_to_grl <- function(x, assay = NULL, group.by = NULL, min_pct_cells = 0.05, top_n = NULL) {
    has_so <- .has_opt_pkg("SeuratObject")
    ## Retrieve assay names and selected assay object
    assays_list <- if (isS4(x) && "assays" %in% methods::slotNames(x)) {
        methods::slot(x, "assays")
    } else if (is.list(x) && !is.null(x$assays)) {
        x$assays
    } else {
        stop("Could not locate `assays` inside Seurat object.")
    }
    if (is.null(assay)) {
        cand <- intersect(c("peaks", "ATAC", "chromatin", "macs2"), names(assays_list))
        if (length(cand)) {
            assay <- cand[1]
        } else if (has_so && isS4(x)) {
            da <- .opt_pkg_call("SeuratObject", "DefaultAssay", x)
            assay <- if (!is.null(da)) da else names(assays_list)[1]
        } else if (isS4(x) && "active.assay" %in% methods::slotNames(x)) {
            assay <- methods::slot(x, "active.assay")
        } else if (is.list(x) && !is.null(x$active.assay)) {
            assay <- x$active.assay
        } else {
            assay <- names(assays_list)[1]
        }
    }
    if (!assay %in% names(assays_list)) {
        stop("Assay '", assay, "' not found in Seurat object (available: ",
             paste(names(assays_list), collapse = ", "), ").")
    }
    aobj <- assays_list[[assay]]

    ## Cell group vector
    meta <- if (isS4(x) && "meta.data" %in% methods::slotNames(x)) {
        methods::slot(x, "meta.data")
    } else if (is.list(x) && !is.null(x$meta.data)) {
        x$meta.data
    } else {
        NULL
    }
    if (!is.null(group.by)) {
        if (is.null(meta) || !group.by %in% names(meta)) {
            stop("Column '", group.by, "' not found in Seurat meta.data.")
        }
        groups <- as.character(meta[[group.by]])
        names(groups) <- rownames(meta)
    } else if (has_so && isS4(x)) {
        idv <- .opt_pkg_call("SeuratObject", "Idents", x)
        if (!is.null(idv)) {
            groups <- as.character(idv)
            names(groups) <- names(idv)
        } else if (isS4(x) && "active.ident" %in% methods::slotNames(x)) {
            idv <- methods::slot(x, "active.ident")
            groups <- as.character(idv); names(groups) <- names(idv)
        } else {
            stop("Specify `group.by` for Seurat object without active identities.")
        }
    } else if (isS4(x) && "active.ident" %in% methods::slotNames(x)) {
        idv <- methods::slot(x, "active.ident")
        groups <- as.character(idv); names(groups) <- names(idv)
    } else if (is.list(x) && !is.null(x$active.ident)) {
        groups <- as.character(x$active.ident); names(groups) <- names(x$active.ident)
    } else {
        stop("Specify `group.by` for Seurat object.")
    }

    ## Extract peak matrix (Seurat v5 layers, v4 counts/data, or plain matrix in list)
    mat <- NULL
    if (has_so && isS4(aobj)) {
        mat <- .opt_pkg_call("SeuratObject", "LayerData", aobj, layer = "counts")
        if (is.null(mat) || !length(mat)) {
            mat <- .opt_pkg_call("SeuratObject", "LayerData", aobj, layer = "data")
        }
    }
    if (is.null(mat)) {
        if (isS4(aobj) && "layers" %in% methods::slotNames(aobj)) {
            ly <- methods::slot(aobj, "layers")
            if ("counts" %in% names(ly)) mat <- ly$counts else if ("data" %in% names(ly)) mat <- ly$data
        } else if (isS4(aobj) && "counts" %in% methods::slotNames(aobj)) {
            mat <- methods::slot(aobj, "counts")
        } else if (is.list(aobj)) {
            mat <- if (!is.null(aobj$counts)) aobj$counts else aobj$data
        }
    }
    if (is.null(mat) || !nrow(mat) || !ncol(mat)) {
        stop("Could not extract a non-empty peak count/data matrix from Seurat assay '", assay, "'.")
    }

    ## Peak GRanges from Signac ChromatinAssay @ranges or matrix rownames
    pk_gr <- NULL
    if (isS4(aobj) && "ranges" %in% methods::slotNames(aobj)) {
        rg <- methods::slot(aobj, "ranges")
        if (is(rg, "GRanges") && length(rg) == nrow(mat)) pk_gr <- rg
    } else if (is.list(aobj) && is(aobj$ranges, "GRanges") && length(aobj$ranges) == nrow(mat)) {
        pk_gr <- aobj$ranges
    }
    if (is.null(pk_gr)) {
        rn <- rownames(mat)
        if (is.null(rn)) stop("Seurat peak assay must carry `@ranges` or genomic-coordinate rownames.")
        pk_gr <- .parse_region_strings(rn)
    }

    ## Align cells and compute per-group accessible peaks
    cn <- colnames(mat)
    if (!is.null(names(groups)) && !is.null(cn)) {
        groups <- groups[match(cn, names(groups))]
    }
    valid <- !is.na(groups) & nzchar(groups)
    mat <- mat[, valid, drop = FALSE]
    groups <- groups[valid]
    ugrps <- unique(groups)
    members <- stats::setNames(vapply(ugrps, function(g) sum(groups == g), numeric(1)), ugrps)

    row_pos_frac <- function(sub_m) {
        if (requireNamespace("Matrix", quietly = TRUE) && is(sub_m, "Matrix")) {
            as.numeric(Matrix::rowMeans(sub_m > 0))
        } else {
            rowMeans(as.matrix(sub_m) > 0)
        }
    }
    row_mean_val <- function(sub_m) {
        if (requireNamespace("Matrix", quietly = TRUE) && is(sub_m, "Matrix")) {
            as.numeric(Matrix::rowMeans(sub_m))
        } else {
            rowMeans(as.matrix(sub_m))
        }
    }

    gr_list <- lapply(ugrps, function(g) {
        in_g <- groups == g
        pct_in <- row_pos_frac(mat[, in_g, drop = FALSE])
        mean_in <- row_mean_val(mat[, in_g, drop = FALSE])
        mean_out <- if (sum(!in_g) > 0L) row_mean_val(mat[, !in_g, drop = FALSE]) else rep(0, nrow(mat))
        l2fc <- log2((mean_in + 1e-4) / (mean_out + 1e-4))
        keep <- pct_in >= min_pct_cells
        if (!any(keep)) keep <- pct_in > 0
        idx <- which(keep)
        if (!length(idx)) return(GenomicRanges::GRanges())
        ord <- order(-l2fc[idx], -pct_in[idx])
        idx <- idx[ord]
        if (!is.null(top_n) && is.finite(top_n) && top_n > 0L) idx <- utils::head(idx, as.integer(top_n))
        gr <- pk_gr[idx]
        S4Vectors::mcols(gr)$pct_cells <- pct_in[idx]
        S4Vectors::mcols(gr)$avg_log2FC <- l2fc[idx]
        gr
    })
    grl <- GenomicRanges::GRangesList(stats::setNames(gr_list, ugrps))
    S4Vectors::metadata(grl)$members <- members
    S4Vectors::metadata(grl)$resolution <- "single-cell"
    grl
}

## Coerce single-element ArchR/DataFrame/GRanges/character peak set into GRanges
.coerce_one_group_gr <- function(el) {
    if (is(el, "GRanges")) return(el)
    if (is.character(el)) {
        if (length(el) == 1L && file.exists(el)) return(loadPeak(el))
        return(.parse_region_strings(el))
    }
    if (is.data.frame(el) || is(el, "DataFrame")) {
        df <- as.data.frame(el, check.names = FALSE)
        if (all(c("seqnames", "start", "end") %in% names(df))) {
            gr <- GenomicRanges::GRanges(as.character(df$seqnames),
                                         IRanges::IRanges(as.integer(df$start), as.integer(df$end)))
            extra <- df[, setdiff(names(df), c("seqnames", "start", "end", "width", "strand")), drop = FALSE]
            if (ncol(extra)) S4Vectors::mcols(gr) <- extra
            return(gr)
        }
        if (all(c("chr", "start", "end") %in% names(df)) || all(c("chrom", "start", "end") %in% names(df))) {
            cc <- if ("chr" %in% names(df)) "chr" else "chrom"
            gr <- GenomicRanges::GRanges(as.character(df[[cc]]),
                                         IRanges::IRanges(as.integer(df$start), as.integer(df$end)))
            extra <- df[, setdiff(names(df), c(cc, "start", "end", "width", "strand")), drop = FALSE]
            if (ncol(extra)) S4Vectors::mcols(gr) <- extra
            return(gr)
        }
        id_col <- intersect(c("gene", "feature", "Feature", "peak", "region", "name"), names(df))[1]
        ids <- if (!is.na(id_col)) df[[id_col]] else rownames(df)
        gr <- .parse_region_strings(ids)
        if (length(gr) == nrow(df)) {
            extra <- df[, setdiff(names(df), c(id_col)), drop = FALSE]
            if (ncol(extra)) S4Vectors::mcols(gr) <- cbind(S4Vectors::mcols(gr), S4Vectors::DataFrame(extra))
        }
        return(gr)
    }
    stop("Unsupported element class inside group list: ", class(el)[1])
}

#' One-line coercion of single-cell chromatin outputs into `regionAnnoList`
#'
#' Converts upstream single-cell chromatin objects and differential peak tables from
#' **Seurat v5 / Signac** (`Seurat` objects with chromatin assays or `FindAllMarkers()`
#' tables), **ArchR** (`ArchRProject`, `getPeakSet()`, or `getMarkers()` `SimpleList`),
#' and **SnapATAC2** (long or wide `marker_regions` tables and named lists of
#' `"chr:start-end"` strings) directly into an annotated [regionAnnoList-class] ready
#' for [plotAnnoBar()], [enrichPeakOverlap()], [seq2gene()], and
#' `clusterProfiler::compareCluster()` with zero extra hard dependencies.
#'
#' @title as.regionAnnoList
#' @param x A `Seurat` / `Signac` object, `ArchRProject`, `FindAllMarkers()` /
#'   `SnapATAC2` peak `data.frame`, `SimpleList` / named `list` of `GRanges`,
#'   `DataFrame`s, or `"chr:start-end"` region strings, `GRangesList`, or an
#'   existing `csAnnoList` / `regionAnnoList`.
#' @param TxDb Optional `TxDb` or `GRanges` annotation passed to [annotateGroups()].
#' @param ... Additional arguments passed to methods and to [annotateGroups()] /
#'   [annotateSeq()] (e.g., `annoDb`, `tssRegion`, `group.by`, `assay`, `min_log2fc`,
#'   `max_padj`, `top_n`, `resolution`).
#' @return A [regionAnnoList-class] object (inheriting `csAnnoList`).
#' @seealso [annotateSeq()], [annotateGroups()], [peaksToGroups()], [seq2gene()]
#' @examples
#' df <- data.frame(
#'     gene = c("chr1-10100-10400", "chr1-100200-100600"),
#'     cluster = c("Tcell", "Mono"),
#'     avg_log2FC = c(1.5, 1.8),
#'     p_val_adj = c(0.001, 0.002)
#' )
#' tx <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(10000, 100000), c(20000, 110000)),
#'                              strand = "+", gene_id = c("G1", "G2"))
#' GenomeInfoDb::seqlengths(tx) <- c(chr1 = 500000L)
#' ral <- suppressMessages(as.regionAnnoList(df, TxDb = tx))
#' names(ral)
#' @export
as.regionAnnoList <- function(x, TxDb = NULL, ...) {
    UseMethod("as.regionAnnoList")
}

#' @rdname as.regionAnnoList
#' @method as.regionAnnoList regionAnnoList
#' @export
as.regionAnnoList.regionAnnoList <- function(x, TxDb = NULL, ...) {
    x
}

#' @rdname as.regionAnnoList
#' @method as.regionAnnoList csAnnoList
#' @export
as.regionAnnoList.csAnnoList <- function(x, TxDb = NULL, ...) {
    regionAnnoList(x)
}

#' @rdname as.regionAnnoList
#' @param assay Optional assay name in a `Seurat` / `Signac` object (defaults to `"peaks"`, `"ATAC"`, or active assay).
#' @param group.by Optional column name in `meta.data` (or marker table) defining cell-type groups.
#' @param markers Optional `FindAllMarkers()` data.frame associated with a `Seurat` or `ArchRProject` object.
#' @param min_log2fc Optional minimum log2 fold-change threshold when filtering marker tables.
#' @param max_padj Optional maximum adjusted p-value / FDR threshold when filtering marker tables.
#' @param top_n Optional maximum number of peaks retained per group.
#' @param min_pct_cells Minimum fraction of cells in a group with >0 counts when extracting peaks directly from a `Seurat` assay.
#' @param resolution Assay resolution label stored in [groupInfo()] (default `"single-cell"`).
#' @method as.regionAnnoList Seurat
#' @export
as.regionAnnoList.Seurat <- function(x, TxDb = NULL, assay = NULL, group.by = NULL,
                                     markers = NULL, min_log2fc = NULL, max_padj = NULL,
                                     top_n = NULL, min_pct_cells = 0.05,
                                     resolution = "single-cell", ...) {
    if (!is.null(markers)) {
        return(as.regionAnnoList.data.frame(
            markers, TxDb = TxDb, group.by = group.by,
            min_log2fc = min_log2fc, max_padj = max_padj, top_n = top_n,
            resolution = resolution, ...
        ))
    }
    grl <- .seurat_to_grl(x, assay = assay, group.by = group.by,
                          min_pct_cells = min_pct_cells, top_n = top_n)
    regionAnnoList(annotateGroups(grl, TxDb = TxDb, resolution = resolution, ...))
}

#' @rdname as.regionAnnoList
#' @method as.regionAnnoList ArchRProject
#' @export
as.regionAnnoList.ArchRProject <- function(x, TxDb = NULL, markers = NULL, group.by = NULL,
                                           min_log2fc = NULL, max_padj = NULL, top_n = NULL,
                                           resolution = "single-cell", ...) {
    if (!is.null(markers)) {
        return(as.regionAnnoList(markers, TxDb = TxDb, group.by = group.by,
                                 min_log2fc = min_log2fc, max_padj = max_padj,
                                 top_n = top_n, resolution = resolution, ...))
    }
    pks <- if (.has_opt_pkg("ArchR") && isS4(x)) {
        .opt_pkg_call("ArchR", "getPeakSet", x)
    } else if (is.list(x) && !is.null(x$peakSet)) {
        x$peakSet
    } else if (isS4(x) && "peakSet" %in% methods::slotNames(x)) {
        methods::slot(x, "peakSet")
    } else {
        stop("Provide `markers` or install `ArchR` to extract peaks from an ArchRProject.")
    }
    if (is(pks, "GRanges")) {
        grp_col <- group.by
        if (is.null(grp_col)) {
            mc_n <- names(S4Vectors::mcols(pks))
            grp_col <- intersect(c("GroupReplicate", "cluster", "group", "celltype", "cell_type"), mc_n)[1]
        }
        if (!is.na(grp_col) && !is.null(grp_col) && grp_col %in% names(S4Vectors::mcols(pks))) {
            grp <- as.character(S4Vectors::mcols(pks)[[grp_col]])
            grl <- split(pks, factor(grp, levels = unique(grp)))
        } else if (!is.null(names(pks)) && any(nzchar(names(pks)))) {
            grp <- names(pks)
            grl <- split(unname(pks), factor(grp, levels = unique(grp)))
        } else {
            grl <- GenomicRanges::GRangesList(ArchR_peaks = pks)
        }
        return(regionAnnoList(annotateGroups(grl, TxDb = TxDb, resolution = resolution, ...)))
    }
    as.regionAnnoList(pks, TxDb = TxDb, group.by = group.by,
                      min_log2fc = min_log2fc, max_padj = max_padj,
                      top_n = top_n, resolution = resolution, ...)
}

#' @rdname as.regionAnnoList
#' @method as.regionAnnoList data.frame
#' @export
as.regionAnnoList.data.frame <- function(x, TxDb = NULL, group.by = NULL,
                                         min_log2fc = NULL, max_padj = NULL, top_n = NULL,
                                         resolution = "single-cell", ...) {
    df <- as.data.frame(x, check.names = FALSE)
    if (!nrow(df)) stop("Input peak table has 0 rows.")

    ## Wide SnapATAC2 marker_regions format: columns are cell types containing "chr:start-end" strings
    if (.is_wide_region_df(df)) {
        gr_list <- lapply(names(df), function(cl) {
            vals <- as.character(df[[cl]])
            vals <- vals[!is.na(vals) & nzchar(vals)]
            if (!is.null(top_n) && is.finite(top_n) && top_n > 0L) vals <- utils::head(vals, as.integer(top_n))
            .parse_region_strings(vals)
        })
        grl <- GenomicRanges::GRangesList(stats::setNames(gr_list, names(df)))
        return(regionAnnoList(annotateGroups(grl, TxDb = TxDb, resolution = resolution, ...)))
    }

    ## Standardize column aliases from Seurat/Signac FindAllMarkers, ArchR, and SnapATAC2
    if ("chrom" %in% names(df) && !"chr" %in% names(df) && !"seqnames" %in% names(df)) {
        df$chr <- df$chrom
    }
    if (!"feature" %in% names(df) && !"peak" %in% names(df) &&
        !all(c("seqnames", "start", "end") %in% names(df)) &&
        !all(c("chr", "start", "end") %in% names(df))) {
        id_col <- intersect(c("gene", "Feature", "region", "name", "peak_id", "peaks"), names(df))[1]
        if (!is.na(id_col)) df$feature <- as.character(df[[id_col]])
    }

    grp_col <- group.by
    if (is.null(grp_col)) {
        grp_col <- intersect(c("cluster", "group", "cell_type", "celltype", "group_name", "Cluster", "cell_cluster", "domain"), names(df))[1]
    }
    fc_cols <- grep("^Cluster .+ Log2 fold change$", names(df), value = TRUE)
    if (!is.na(grp_col) && !is.null(grp_col) && grp_col %in% names(df)) {
        df <- .filter_marker_df(df, grp_col, min_log2fc = min_log2fc, max_padj = max_padj, top_n = top_n)
        grl <- peaksToGroups(df, group_col = grp_col)
    } else if (length(fc_cols)) {
        grl <- peaksToGroups(df,
                             min_log2fc = if (is.null(min_log2fc)) 1 else min_log2fc,
                             max_padj = if (is.null(max_padj)) 0.05 else max_padj)
        if (!is.null(top_n) && is.finite(top_n) && top_n > 0L) {
            grl <- GenomicRanges::GRangesList(lapply(grl, function(g) utils::head(g, as.integer(top_n))))
        }
    } else {
        stop("Could not identify a group column in `x`; specify `group.by`.")
    }
    regionAnnoList(annotateGroups(grl, TxDb = TxDb, resolution = resolution, ...))
}

#' @rdname as.regionAnnoList
#' @method as.regionAnnoList SimpleList
#' @export
as.regionAnnoList.SimpleList <- function(x, TxDb = NULL, top_n = NULL,
                                         resolution = "single-cell", ...) {
    as.regionAnnoList.list(as.list(x), TxDb = TxDb, top_n = top_n, resolution = resolution, ...)
}

#' @rdname as.regionAnnoList
#' @method as.regionAnnoList GRangesList
#' @export
as.regionAnnoList.GRangesList <- function(x, TxDb = NULL, top_n = NULL,
                                          resolution = "single-cell", ...) {
    if (!is.null(top_n) && is.finite(top_n) && top_n > 0L) {
        x <- GenomicRanges::GRangesList(lapply(x, function(g) utils::head(g, as.integer(top_n))))
    }
    regionAnnoList(annotateGroups(x, TxDb = TxDb, resolution = resolution, ...))
}

#' @rdname as.regionAnnoList
#' @method as.regionAnnoList list
#' @export
as.regionAnnoList.list <- function(x, TxDb = NULL, top_n = NULL,
                                   resolution = "single-cell", ...) {
    if (!length(x)) stop("Input list is empty.")
    if (all(vapply(x, is, logical(1), "csAnno"))) {
        return(regionAnnoList(x))
    }
    nms <- names(x)
    if (is.null(nms) || any(!nzchar(nms))) {
        nms <- paste0("Group", seq_along(x))
        names(x) <- nms
    }
    gr_list <- lapply(x, function(el) {
        g <- .coerce_one_group_gr(el)
        if (!is.null(top_n) && is.finite(top_n) && top_n > 0L) g <- utils::head(g, as.integer(top_n))
        g
    })
    grl <- GenomicRanges::GRangesList(gr_list)
    regionAnnoList(annotateGroups(grl, TxDb = TxDb, resolution = resolution, ...))
}

#' @rdname as.regionAnnoList
#' @method as.regionAnnoList default
#' @export
as.regionAnnoList.default <- function(x, TxDb = NULL, ...) {
    if (is(x, "GRangesList")) {
        return(as.regionAnnoList.GRangesList(x, TxDb = TxDb, ...))
    }
    if (is(x, "Seurat") || inherits(x, "Seurat")) {
        return(as.regionAnnoList.Seurat(x, TxDb = TxDb, ...))
    }
    if (is(x, "ArchRProject") || inherits(x, "ArchRProject")) {
        return(as.regionAnnoList.ArchRProject(x, TxDb = TxDb, ...))
    }
    if (is(x, "SimpleList")) {
        return(as.regionAnnoList.SimpleList(x, TxDb = TxDb, ...))
    }
    if (is(x, "DataFrame")) {
        return(as.regionAnnoList.data.frame(as.data.frame(x), TxDb = TxDb, ...))
    }
    if (is(x, "GRanges")) {
        grl <- peaksToGroups(x, ...)
        return(regionAnnoList(annotateGroups(grl, TxDb = TxDb, resolution = "single-cell")))
    }
    stop("Cannot coerce object of class '", paste(class(x), collapse = "/"), "' to regionAnnoList.")
}

## Resolve BSgenome / DNAStringSet reference object without adding BSgenome to hard Imports
.resolve_reference_genome <- function(BSgenome) {
    if (is.null(BSgenome)) return(NULL)
    if (is.character(BSgenome) && length(BSgenome) == 1L) {
        if (!requireNamespace(BSgenome, quietly = TRUE)) {
            stop("Requested BSgenome package '", BSgenome, "' is not installed.")
        }
        return(getExportedValue(BSgenome, BSgenome))
    }
    BSgenome
}

## Extract canonical reference motif positions (CG for 5mC/5hmC; A/T for m6A) within genomic windows
.ref_motif_positions <- function(BSgenome, windows, type = "5mC") {
    ref <- .resolve_reference_genome(BSgenome)
    wins <- GenomicRanges::reduce(GenomicRanges::granges(windows), ignore.strand = TRUE)
    if (!length(wins)) return(GenomicRanges::GRanges())
    seq_lens <- tryCatch(GenomeInfoDb::seqlengths(ref), error = function(e) NULL)
    if (is.null(seq_lens) && is(ref, "DNAStringSet")) {
        seq_lens <- stats::setNames(Biostrings::width(ref), names(ref))
    }
    avail <- if (!is.null(seq_lens)) names(seq_lens) else names(ref)
    keep_chr <- as.character(GenomicRanges::seqnames(wins)) %in% avail
    wins <- wins[keep_chr]
    if (!length(wins)) return(GenomicRanges::GRanges())
    if (!is.null(seq_lens)) {
        sl <- seq_lens[as.character(GenomicRanges::seqnames(wins))]
        GenomicRanges::start(wins) <- pmax(1L, GenomicRanges::start(wins))
        GenomicRanges::end(wins) <- pmin(as.integer(sl), GenomicRanges::end(wins))
        wins <- wins[GenomicRanges::width(wins) >= 2L]
    }
    if (!length(wins)) return(GenomicRanges::GRanges())

    seqs <- if (is(ref, "DNAStringSet")) {
        Biostrings::subseq(ref[as.character(GenomicRanges::seqnames(wins))],
                           start = GenomicRanges::start(wins),
                           end = GenomicRanges::end(wins))
    } else if (requireNamespace("BSgenome", quietly = TRUE)) {
        BSgenome::getSeq(ref, wins)
    } else {
        stop("Package 'BSgenome' is required when passing a BSgenome object.")
    }

    motifs <- if (type %in% c("5mC", "5hmC")) "CG" else if (type == "m6A") c("A", "T") else "CG"
    chrs <- as.character(GenomicRanges::seqnames(wins))
    wstarts <- GenomicRanges::start(wins)
    out_gr <- lapply(motifs, function(m) {
        hits <- Biostrings::vmatchPattern(m, seqs, fixed = TRUE)
        st_l <- IRanges::start(hits)
        n_l <- lengths(st_l)
        if (!sum(n_l)) return(GenomicRanges::GRanges())
        pos <- unlist(st_l, use.names = FALSE) + rep.int(wstarts - 1L, n_l)
        GenomicRanges::GRanges(rep.int(chrs, n_l), IRanges::IRanges(pos, width = 1L))
    })
    unique(do.call(c, out_gr))
}

## Compute exact per-read reference-motif denominator normalization for fibertools/modkit calls
.normalize_read_ref_denominator <- function(calls, BSgenome, type = "5mC",
                                            min_span = 0L, min_ref_sites = 1L) {
    reads <- S4Vectors::metadata(calls)$reads
    if (is.null(reads) || !nrow(reads)) {
        return(data.frame(read_id = character(0), chr = character(0), start = numeric(0),
                          end = numeric(0), span_bp = numeric(0), n_mod = integer(0),
                          n_ref_sites = integer(0), ref_motif = character(0),
                          mod_frac = numeric(0), pass_filter = logical(0),
                          stringsAsFactors = FALSE))
    }
    rg <- GenomicRanges::GRanges(reads$chr, IRanges::IRanges(reads$start, reads$end))
    ref_pos <- .ref_motif_positions(BSgenome, rg, type = type)
    n_ref <- GenomicRanges::countOverlaps(rg, ref_pos, ignore.strand = TRUE)

    y <- calls[calls$type == type & !is.na(calls$modified) & calls$modified]
    n_mod <- integer(nrow(reads))
    if (length(y) && length(ref_pos)) {
        ## For canonical CG dinucleotides, snap - strand G (pos - 1) and + strand C (pos) to canonical CG start
        y_pos <- GenomicRanges::start(y)
        y_chr <- as.character(GenomicRanges::seqnames(y))
        if (type %in% c("5mC", "5hmC")) {
            is_minus <- as.character(GenomicRanges::strand(y)) == "-"
            canon_pos <- ifelse(is_minus, y_pos - 1L, y_pos)
            ## Also snap calls sitting at C+1 (G position) when strand is "*"
            y_gr <- GenomicRanges::GRanges(y_chr, IRanges::IRanges(canon_pos, width = 1L))
            on_ref <- IRanges::overlapsAny(y_gr, ref_pos, ignore.strand = TRUE)
            if (any(!on_ref)) {
                y_shift <- GenomicRanges::GRanges(y_chr[!on_ref], IRanges::IRanges(pmax(1L, y_pos[!on_ref] - 1L), width = 1L))
                sh_ok <- IRanges::overlapsAny(y_shift, ref_pos, ignore.strand = TRUE)
                canon_pos[!on_ref][sh_ok] <- y_pos[!on_ref][sh_ok] - 1L
                on_ref[!on_ref] <- sh_ok
            }
            y_key <- paste(y$read_id[on_ref], y_chr[on_ref], canon_pos[on_ref], sep = "\r")
            rid_u <- y$read_id[on_ref][!duplicated(y_key)]
        } else {
            y_gr <- GenomicRanges::GRanges(y_chr, IRanges::IRanges(y_pos, width = 1L))
            on_ref <- IRanges::overlapsAny(y_gr, ref_pos, ignore.strand = TRUE)
            y_key <- paste(y$read_id[on_ref], y_chr[on_ref], y_pos[on_ref], sep = "\r")
            rid_u <- y$read_id[on_ref][!duplicated(y_key)]
        }
        tab_m <- table(rid_u)
        m_idx <- match(names(tab_m), reads$read_id)
        ok_m <- !is.na(m_idx)
        n_mod[m_idx[ok_m]] <- as.integer(tab_m[ok_m])
    }
    span_bp <- reads$end - reads$start + 1
    pass_f <- span_bp >= as.numeric(min_span) & n_ref >= as.integer(min_ref_sites)
    mod_frac <- ifelse(n_ref > 0L, pmin(1.0, n_mod / n_ref), NA_real_)
    data.frame(
        read_id = reads$read_id,
        chr = reads$chr,
        start = reads$start,
        end = reads$end,
        span_bp = span_bp,
        n_mod = as.integer(n_mod),
        n_ref_sites = as.integer(n_ref),
        ref_motif = if (type %in% c("5mC", "5hmC")) "CG" else if (type == "m6A") "A/T" else "CG",
        mod_frac = mod_frac,
        pass_filter = pass_f,
        stringsAsFactors = FALSE
    )
}

#' Read single-molecule or pileup base modifications with reference-motif normalization
#'
#' Unified reader supporting `modkit` (`modkit extract` per-read tables or `modkit pileup`
#' bedMethyl) and `fibertools` (`ft extract --all` per-read Fiber-seq m6A / 5mC / MSP /
#' nucleosome tables). When `BSgenome` (or a `DNAStringSet` reference) is supplied,
#' automatically normalizes per-read modification fractions and optional summarized
#' [baseModData-class] outputs against **all canonical reference dinucleotides/bases**
#' (`CG` for `5mC`/`5hmC`; `A`/`T` for `m6A`) spanned by each read rather than only
#' positive call rows.
#'
#' @title readBaseMod
#' @param file Path to a `fibertools` (`ft extract`) or `modkit` modification table (plain or `.gz`).
#' @param format Input format: `"auto"` (inferred from header), `"modkit"`, or `"fibertools"`.
#' @param type Modification type used for `BSgenome` reference normalization and optional
#'   summarization (`"5mC"`, `"m6A"`, or `"5hmC"`).
#' @param BSgenome Optional `BSgenome` object, `BSgenome` package name (e.g.
#'   `"BSgenome.Hsapiens.UCSC.hg38"`), or named `DNAStringSet` reference sequence for exact
#'   canonical reference `CG` / `A` denominator normalization.
#' @param region Optional `GRanges` restricting reads and calls to a target locus.
#' @param min_prob Minimum modification probability for calling a base modified (default `0.5`).
#' @param min_span Minimum read alignment span in bp flagged as `pass_filter = TRUE` in
#'   `metadata(x)$read_ref_stats` (default `0L`).
#' @param min_ref_sites Minimum reference motif sites spanned by a read for `pass_filter = TRUE`
#'   (default `1L`).
#' @param summarize Logical; if `TRUE`, immediately summarize into a [baseModData-class] container
#'   via [summarizeModCalls()] (including unmethylated `0`-call covered reference sites when
#'   `BSgenome` is supplied).
#' @param sampleName Sample name used when `summarize = TRUE` or when reading a `bedMethyl` pileup.
#' @return A per-read `GRanges` (with `metadata()$reads`, `metadata()$modSource`, and, when
#'   `BSgenome` is supplied, `metadata()$read_ref_stats`), or a [baseModData-class] container
#'   when `summarize = TRUE` (or when `file` is a `modkit pileup` bedMethyl file).
#' @seealso [readModCalls()], [readBedMethyl()], [summarizeModCalls()], [baseModData()]
#' @examples
#' f <- tempfile(fileext = ".tsv")
#' writeLines(c(
#'     "#ct\tst\ten\tfiber\tstrand\tHP\tref_m6a\tm6a_qual\tref_5mC\t5mC_qual",
#'     "chr1\t0\t20\tr1\t+\t1\t2,10\t250,250\t4\t240"
#' ), f)
#' ref <- Biostrings::DNAStringSet(c(chr1 = "TTAACGTACGATCGTTCGAA"))
#' x <- readBaseMod(f, format = "fibertools", type = "5mC", BSgenome = ref)
#' S4Vectors::metadata(x)$read_ref_stats
#' @export
readBaseMod <- function(file, format = c("auto", "modkit", "fibertools"),
                        type = c("5mC", "m6A", "5hmC"), BSgenome = NULL,
                        region = NULL, min_prob = 0.5, min_span = 0L,
                        min_ref_sites = 1L, summarize = FALSE,
                        sampleName = "sample") {
    format <- match.arg(format)
    type <- match.arg(type)
    con <- if (grepl("\\.gz$", file)) gzfile(file) else file(file)
    first_line <- readLines(con, n = 1L)
    close(con)
    cols <- strsplit(sub("^#", "", first_line), "\t", fixed = TRUE)[[1]]
    is_bedmethyl <- (format %in% c("auto", "modkit")) &&
        !any(c("read_id", "ref_position", "mod_qual", "call_prob", "fiber", "ct") %in% cols) &&
        length(strsplit(trimws(first_line), "[[:space:]]+")[[1]]) >= 11L
    if (is_bedmethyl) {
        mod_code <- c("5mC" = "m", "5hmC" = "h", "m6A" = "a")[[type]]
        bm <- tryCatch(
            readBedMethyl(file, mod = mod_code, sampleName = sampleName),
            error = function(e) readBedMethyl(file, mod = NULL, sampleName = sampleName)
        )
        return(baseModData(bm))
    }

    calls <- readModCalls(file, format = format, region = region, min_prob = min_prob)
    if (!is.null(BSgenome)) {
        stats_df <- .normalize_read_ref_denominator(
            calls, BSgenome = BSgenome, type = type,
            min_span = min_span, min_ref_sites = min_ref_sites
        )
        S4Vectors::metadata(calls)$read_ref_stats <- stats_df
        S4Vectors::metadata(calls)$modSource$ref_denominator <- list(
            type = type,
            motif = if (type %in% c("5mC", "5hmC")) "CG" else "A/T",
            n_reads = nrow(stats_df),
            n_passing = sum(stats_df$pass_filter)
        )
    }
    if (isTRUE(summarize)) {
        return(summarizeModCalls(calls, type = type, sampleName = sampleName, BSgenome = BSgenome))
    }
    calls
}
