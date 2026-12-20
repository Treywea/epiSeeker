library(epiSeeker)

context("v5.2 (1.1.6): WP-A single-cell/long-read bridges, WP-B 3-tier seq2gene, WP-C 2D widthxGC CMH & nullranges interop, aliases")

mock_tx_v52 <- function() {
    gr <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(c(10000, 60000, 150000), c(15000, 65000, 155000)),
        strand = c("+", "+", "+"),
        gene_id = c("GENE_PROM", "GENE_BYSTANDER", "GENE_DISTAL_TARGET")
    )
    GenomeInfoDb::seqlengths(gr) <- c(chr1 = 500000L)
    gr
}

test_that("WP-A: as.regionAnnoList() and annotateSeq() bridge Seurat/Signac, ArchR, and SnapATAC2 in 1 line", {
    tx <- mock_tx_v52()

    ## 1. Seurat / Signac FindAllMarkers table
    markers_df <- data.frame(
        gene = c("chr1-10100-10400", "chr1-59800-60300", "chr1:150100-150500"),
        cluster = c("Tcell", "Tcell", "Mono"),
        avg_log2FC = c(1.6, 0.9, 2.1),
        p_val_adj = c(1e-5, 0.01, 1e-6),
        stringsAsFactors = FALSE
    )
    ral_markers <- suppressMessages(as.regionAnnoList(markers_df, TxDb = tx, min_log2fc = 0.5, max_padj = 0.05))
    expect_s4_class(ral_markers, "regionAnnoList")
    expect_s4_class(ral_markers, "csAnnoList")
    expect_equal(names(ral_markers), c("Tcell", "Mono"))
    expect_equal(ral_markers[["Tcell"]]@peakNum, 2L)
    expect_equal(ral_markers[["Mono"]]@peakNum, 1L)

    ## Polymorphic annotateSeq() on FindAllMarkers data.frame + 1-line seq2gene() -> compareCluster list
    ral_poly <- suppressMessages(annotateSeq(markers_df, TxDb = tx))
    expect_s4_class(ral_poly, "regionAnnoList")
    gene_clusters <- seq2gene(ral_poly, TxDb = tx)
    expect_true(is.list(gene_clusters))
    expect_equal(names(gene_clusters), c("Tcell", "Mono"))
    expect_true(all(vapply(gene_clusters, is.character, logical(1))))

    ## 2. Mock Seurat/Signac object with peak assay + meta.data cell types
    cnt <- matrix(c(2, 0, 1, 0, 0, 3,
                    0, 0, 2, 3, 2, 1),
                  nrow = 2, byrow = TRUE,
                  dimnames = list(c("chr1-10100-10400", "chr1-150100-150500"),
                                  paste0("cell", 1:6)))
    mock_seurat <- structure(
        list(
            active.assay = "peaks",
            assays = list(peaks = list(counts = cnt)),
            meta.data = data.frame(
                celltype = c("Tcell", "Tcell", "Tcell", "Mono", "Mono", "Mono"),
                row.names = paste0("cell", 1:6),
                stringsAsFactors = FALSE
            )
        ),
        class = "Seurat"
    )
    ral_seurat <- suppressMessages(as.regionAnnoList(mock_seurat, TxDb = tx, group.by = "celltype", min_pct_cells = 0.5))
    expect_s4_class(ral_seurat, "regionAnnoList")
    expect_equal(sort(names(ral_seurat)), c("Mono", "Tcell"))
    gi <- groupInfo(ral_seurat)
    expect_true(all(gi$n_members == 3))

    ## 3. ArchR marker SimpleList & ArchRProject mock
    archr_markers <- S4Vectors::SimpleList(
        C1 = S4Vectors::DataFrame(seqnames = "chr1", start = 10100L, end = 10400L, Log2FC = 1.4, FDR = 0.001),
        C2 = S4Vectors::DataFrame(seqnames = "chr1", start = 150100L, end = 150400L, Log2FC = 1.9, FDR = 0.002)
    )
    ral_archr <- suppressMessages(as.regionAnnoList(archr_markers, TxDb = tx))
    expect_s4_class(ral_archr, "regionAnnoList")
    expect_equal(names(ral_archr), c("C1", "C2"))

    mock_archr_proj <- structure(
        list(peakSet = GenomicRanges::GRanges("chr1", IRanges::IRanges(c(10100, 150100), width = 300),
                                              GroupReplicate = c("C1", "C2"))),
        class = "ArchRProject"
    )
    ral_archr2 <- suppressMessages(as.regionAnnoList(mock_archr_proj, TxDb = tx))
    expect_s4_class(ral_archr2, "regionAnnoList")
    expect_equal(names(ral_archr2), c("C1", "C2"))

    ## 4. SnapATAC2 wide marker_regions data.frame & named list of strings
    snap_wide <- data.frame(
        CD4_T = c("chr1:10100-10400", "chr1:60100-60400"),
        NK = c("chr1:150100-150400", ""),
        stringsAsFactors = FALSE
    )
    ral_snap <- suppressMessages(as.regionAnnoList(snap_wide, TxDb = tx))
    expect_s4_class(ral_snap, "regionAnnoList")
    expect_equal(names(ral_snap), c("CD4_T", "NK"))
    expect_equal(ral_snap[["NK"]]@peakNum, 1L)
})

test_that("WP-A: readBaseMod() ingests fibertools and modkit with automatic BSgenome CG/A denominator normalization", {
    ## Reference sequence of length 40 containing exactly 4 CG dinucleotides (at 5, 11, 21, 31)
    ref_seq <- Biostrings::DNAStringSet(c(chr1 = "AAAACGTAAACGTAAAAAAACGTAAAAAAACGTTTTTTTT"))
    ## fibertools ft extract row: read r1 spans 1..40, positive 5mC call at 0-based pos 4 (1-based 5, CG#1)
    ## and m6A calls at 0-based pos 0, 1 (1-based 1, 2)
    ft_file <- tempfile(fileext = ".tsv")
    writeLines(c(
        "#ct\tst\ten\tfiber\tstrand\tHP\tref_m6a\tm6a_qual\tref_5mC\t5mC_qual\tref_nuc_starts\tref_nuc_lengths\tref_msp_starts\tref_msp_lengths\tfire",
        "chr1\t0\t40\tr1\t+\t1\t0,1\t250,250\t4\t240\t10\t10\t20\t15\t245",
        "chr1\t0\t40\tr2\t-\t2\t0\t250\t5,11\t240,240\t10\t10\t20\t15\t100"
    ), ft_file)

    calls_5mc <- readBaseMod(ft_file, format = "auto", type = "5mC", BSgenome = ref_seq)
    expect_s4_class(calls_5mc, "GRanges")
    st_5mc <- S4Vectors::metadata(calls_5mc)$read_ref_stats
    expect_equal(nrow(st_5mc), 2L)
    expect_equal(st_5mc$n_ref_sites, c(4L, 4L))
    ## r1: 1/4 = 0.25 (not 1/1 = 1.0 positive-only!); r2 (- strand G at 1-based 6 & 12 snaps to CG 5 & 11): 2/4 = 0.50
    expect_equal(st_5mc$n_mod, c(1L, 2L))
    expect_equal(st_5mc$mod_frac, c(0.25, 0.50))

    ## Summarize into baseModData with all 4 covered reference CGs (including 2 unmodified CGs at 0.0!)
    bm_5mc <- readBaseMod(ft_file, format = "fibertools", type = "5mC", BSgenome = ref_seq, summarize = TRUE)
    expect_s4_class(bm_5mc, "baseModData")
    expect_equal(nrow(bm_5mc), 4L)
    meth_vals <- as.numeric(SummarizedExperiment::assays(bm_5mc)$Methylation[, 1])
    expect_equal(sort(meth_vals), c(0.0, 0.0, 0.5, 1.0))

    ## m6A reference A/T denominator normalization
    calls_m6a <- readBaseMod(ft_file, format = "fibertools", type = "m6A", BSgenome = ref_seq)
    st_m6a <- S4Vectors::metadata(calls_m6a)$read_ref_stats
    expect_equal(st_m6a$ref_motif, c("A/T", "A/T"))
    expect_true(all(st_m6a$n_ref_sites > 20L))
    expect_equal(st_m6a$n_mod, c(2L, 1L))
})

test_that("WP-B: seq2gene(..., tier = TRUE) and linkPeaksToGenes(..., tier = TRUE) classify 3 tiers and flag skipped bystanders", {
    tx <- mock_tx_v52()
    ## Peak 1: promoter of GENE_PROM (10100) -> Tier1_Promoter
    ## Peak 2: distal enhancer at 35000 (closest linear TSS is GENE_BYSTANDER at 60000, dist=25kb,
    ##         or GENE_PROM at 10000, dist=25kb; let's place at 45000 -> closest is GENE_BYSTANDER at 60000!)
    ##         looped physically to GENE_DISTAL_TARGET (150000) -> Tier2_3DLoop with skipped_bystander = TRUE!
    ## Peak 3: distal unlooped peak at 260000 -> Tier3_Distal1D with distance-decay caution
    pks <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(10100, 45000, 260000), width = 400))
    pa <- suppressMessages(annotateSeq(pks, TxDb = tx, tssRegion = c(-3000, 3000), verbose = FALSE))
    lp_df <- data.frame(c1 = "chr1", s1 = 44500, e1 = 45500, c2 = "chr1", s2 = 149500, e2 = 150500, score = 15)
    la <- suppressMessages(annotateLoops(lp_df, TxDb = tx, tssRegion = c(-3000, 3000), verbose = FALSE))

    ## Legacy default (tier = FALSE) remains 100% backward-compatible
    g_legacy <- seq2gene(pa, TxDb = tx)
    expect_true(is.character(g_legacy))
    lnk_legacy <- seq2gene(pa, loops = la)
    expect_true(is.data.frame(lnk_legacy) && "loop_genes" %in% names(lnk_legacy))

    ## Tiered mode (tier = TRUE)
    td <- seq2gene(pa, loops = la, TxDb = tx, tier = TRUE)
    expect_true(is.data.frame(td))
    expect_true(all(c("evidence_tier", "skipped_bystander", "skipped_bystander_gene", "loop_span_bp") %in% names(td)))
    expect_equal(as.character(td$evidence_tier), c("Tier1_Promoter", "Tier2_3DLoop", "Tier3_Distal1D"))
    expect_equal(td$geneId, c("GENE_PROM", "GENE_DISTAL_TARGET", "GENE_DISTAL_TARGET"))
    expect_equal(td$skipped_bystander, c(FALSE, TRUE, FALSE))
    expect_equal(td$skipped_bystander_gene[2], "GENE_BYSTANDER")
    expect_true(is.finite(td$loop_span_bp[2]) && td$loop_span_bp[2] > 100000)

    ## Identical interface via linkPeaksToGenes(..., tier = TRUE)
    td2 <- linkPeaksToGenes(pa, la, TxDb = tx, tier = TRUE)
    expect_equal(td2$evidence_tier, td$evidence_tier)
    expect_equal(td2$skipped_bystander, td$skipped_bystander)
})

test_that("WP-C: enrichPeakOverlap(method = 'cmh', stratify_by = 'width_gc') and native MatchedGRanges work", {
    skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene

    ## Construct synthetic 400-region universe on chr1 with varying widths & GC content
    set.seed(42)
    n_u <- 400L
    starts <- seq(1000L, by = 1000L, length.out = n_u)
    widths <- rep(c(100L, 200L, 400L, 600L), length.out = n_u)
    bg <- GenomicRanges::GRanges("chr1", IRanges::IRanges(starts, width = widths))

    ## Synthetic DNAStringSet with strong GC variation across odd/even regions
    chr_len <- max(GenomicRanges::end(bg)) + 1000L
    chunks <- vapply(seq_len(n_u + 2L), function(i) {
        if (i %% 2L == 0L) paste(rep("GC", 500L), collapse = "") else paste(rep("AT", 500L), collapse = "")
    }, character(1))
    ref_dna <- Biostrings::DNAStringSet(c(chr1 = paste(chunks, collapse = "")))

    q <- bg[seq(2L, 200L, by = 2L)]
    t_same <- bg[seq(2L, 200L, by = 2L)]
    t_rand <- bg[sample(n_u, 100L)]

    ## method = "cmh" equals method = "fisher" under stratify_by = "width"
    res_cmh_w <- enrichPeakOverlap(q, list(same = t_same, rand = t_rand), TxDb = txdb,
                                   background = bg, method = "cmh", stratify_by = "width",
                                   strata = 20, verbose = FALSE)
    res_fsh_w <- enrichPeakOverlap(q, list(same = t_same, rand = t_rand), TxDb = txdb,
                                   background = bg, method = "fisher", stratify_by = "width",
                                   strata = 20, verbose = FALSE)
    expect_equal(res_cmh_w$pvalue, res_fsh_w$pvalue)
    expect_equal(res_cmh_w$odds_ratio, res_fsh_w$odds_ratio)
    expect_equal(attr(res_cmh_w, "params")$stratify_by, "width")

    ## 2D (width x GC) analytical CMH stratification
    res_cmh_wgc <- enrichPeakOverlap(q, list(same = t_same, rand = t_rand), TxDb = txdb,
                                     background = bg, method = "cmh", stratify_by = "width_gc",
                                     BSgenome = ref_dna, strata = 20, verbose = FALSE)
    expect_equal(attr(res_cmh_wgc, "params")$stratify_by, "width_gc")
    expect_true(grepl("width x GC", attr(res_cmh_wgc, "params")$null, fixed = TRUE))
    expect_true(res_cmh_wgc$pvalue[1] < 1e-6)

    ## Native MatchedGRanges compatibility (mock S4 class inheriting GRanges)
    if (!methods::isClass("MatchedGRanges")) {
        methods::setClass("MatchedGRanges", contains = "GRanges", slots = c(focal = "GRanges"))
    }
    mg_bg <- methods::new("MatchedGRanges", bg[101:400], focal = q)
    res_mg <- enrichPeakOverlap(q, list(same = t_same), TxDb = txdb,
                                background = mg_bg, method = "cmh", verbose = FALSE)
    expect_equal(attr(res_mg, "params")$background_class, "MatchedGRanges")
    expect_true(is.finite(res_mg$pvalue[1]))
})

test_that("Backward-compatibility aliases annotatePeak() and verify_interpretation() work identically", {
    tx <- mock_tx_v52()
    pks <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(10100, 60100), width = 300))
    a1 <- suppressMessages(annotateSeq(pks, TxDb = tx, verbose = FALSE))
    a2 <- suppressMessages(annotatePeak(pks, TxDb = tx, verbose = FALSE))
    expect_identical(as.data.frame(a1), as.data.frame(a2))

    rec_path <- system.file("extdata", "cached_interpret_record.rds", package = "epiSeeker")
    if (nzchar(rec_path) && file.exists(rec_path)) {
        rec <- readRDS(rec_path)
        aud1 <- seq_evidence_status(rec)
        aud2 <- verify_interpretation(rec)
        expect_identical(aud1, aud2)
    }
})
