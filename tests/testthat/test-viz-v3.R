test_that("plotSpatialGroups supports multi-modality named list values", {
    pos <- data.frame(barcode = c("a", "b", "c", "d"), x = c(1, 2, 1, 2), y = c(1, 1, 2, 2))
    p1 <- plotSpatialGroups(pos, value = c(a = 1, b = 2, c = 3, d = 4))
    expect_s3_class(p1, "ggplot")
    p2 <- plotSpatialGroups(pos, value = list(RNA = c(a = 1, b = 2, c = 3, d = 4),
                                              ATAC = c(a = 4, b = 3, c = 2, d = 1)))
    expect_true(inherits(p2, c("aplot", "gglist", "patchwork", "gg", "ggplot")))
    expect_error(plotSpatialGroups(pos, value = list(c(a = 1), c(a = 2))), "named")
})

test_that("plotModReads supports order_region, highlight, motifs, and show_aggregate", {
    f <- tempfile(fileext = ".tsv")
    writeLines(c(
        "#ct\tst\ten\tfiber\tstrand\tHP\tref_m6a\tm6a_qual\tref_5mC\t5mC_qual\tref_nuc_starts\tref_nuc_lengths\tref_msp_starts\tref_msp_lengths\tfire",
        "chr8\t1000\t2000\tr1\t+\t1\t1100,1200\t250,250\t1150,1500\t240,240\t1600\t150\t1100\t300\t240",
        "chr8\t1000\t2000\tr2\t+\t1\t1700\t250\t1150,1500\t240,100\t1100,1400\t150,150\t1650\t200\t180"
    ), f)
    x <- readModCalls(f)
    reg <- GenomicRanges::GRanges("chr8:1000-2000")
    ord_reg <- GenomicRanges::GRanges("chr8:1100-1400")
    mots <- GenomicRanges::GRanges("chr8", IRanges::IRanges(c(1200, 1750), width = 12), motif = c("CTCF", "Ebox"))
    p_basic <- plotModReads(x, reg, order_by = "open", order_region = ord_reg, highlight = ord_reg)
    expect_s3_class(p_basic, "ggplot")
    p_multi <- plotModReads(x, reg, order_by = "open", order_region = ord_reg,
                            highlight = ord_reg, show_aggregate = TRUE, aggregate_bin = 200L, motifs = mots)
    expect_true(inherits(p_multi, c("aplot", "gglist", "patchwork", "gg", "ggplot")))
})

test_that("plotLoopRegion draws primary, comparison, peaks, and feature tracks", {
    skip_if_not_installed("InteractionSet")
    gi <- InteractionSet::GInteractions(
        GenomicRanges::GRanges("chr11", IRanges::IRanges(c(5230000, 5250000), width = 1000)),
        GenomicRanges::GRanges("chr11", IRanges::IRanges(c(5280000, 5295000), width = 1000))
    )
    cmp <- InteractionSet::GInteractions(
        GenomicRanges::GRanges("chr11", IRanges::IRanges(5240000, width = 5000)),
        GenomicRanges::GRanges("chr11", IRanges::IRanges(5290000, width = 5000))
    )
    reg <- GenomicRanges::GRanges("chr11:5220000-5310000")
    pks <- GenomicRanges::GRanges("chr11", IRanges::IRanges(c(5230500, 5280500), width = 400))
    fts <- data.frame(start = c(5230500, 5280500), end = c(5230900, 5280900),
                      gene = c("HBE1", "HBG1"), kd = c(40, 25), status = c("regulated", "tested"))
    p1 <- plotLoopRegion(gi, reg, highlight = c(TRUE, FALSE))
    expect_s3_class(p1, "ggplot")
    p2 <- plotLoopRegion(gi, reg, compare_loops = cmp, highlight = c(TRUE, FALSE),
                         peaks = pks, features = fts, feature_y = "gene",
                         feature_size = "kd", feature_colour = "status")
    expect_true(inherits(p2, c("aplot", "gglist", "patchwork", "gg", "ggplot")))
})

test_that("rewireLoops preserves anchor count and chromosome/span structure", {
    skip_if_not_installed("InteractionSet")
    gi <- InteractionSet::GInteractions(
        GenomicRanges::GRanges("chr11", IRanges::IRanges(seq(1e5, 5e5, by = 5e4), width = 1000)),
        GenomicRanges::GRanges("chr11", IRanges::IRanges(seq(1.5e5, 5.5e5, by = 5e4), width = 1000))
    )
    rw1 <- rewireLoops(gi, span_bins = 2L, n_draws = 1L, seed = 42)
    expect_s4_class(rw1, "GInteractions")
    expect_equal(length(rw1), length(gi))
    rw3 <- rewireLoops(gi, span_bins = 2L, n_draws = 3L, seed = 42)
    expect_length(rw3, 3L)
})

test_that("enrichPeakOverlap accepts a named list of query GRanges", {
    skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
    q1 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(10000, 20000, 30000), width = 500))
    q2 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(10100, 50000, 60000), width = 500))
    bg <- GenomicRanges::GRanges("chr1", IRanges::IRanges(seq(5000, 100000, by = 1000), width = 500))
    res <- enrichPeakOverlap(list(A = q1, B = q2), list(A = q1, B = q2), TxDb = txdb,
                             background = bg, method = "fisher", strata = 2, mc.cores = 1, verbose = FALSE)
    expect_equal(nrow(res), 4L)
    expect_setequal(unique(res$qSample), c("A", "B"))
})
