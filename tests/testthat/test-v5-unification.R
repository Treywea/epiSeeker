library(epiSeeker)

context("v5 YuLab B+ architectural unification: self-explanatory classes, fortify, dplyr, polymorphic verbs")

expect_ggplot_builds <- function(p) {
    expect_s3_class(p, "ggplot")
    expect_error(ggplot2::ggplot_build(p), NA)
}

mock_tx_gr <- function() {
    gr <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(c(10000, 100000, 300000), c(20000, 110000, 310000)),
        strand = c("+", "+", "-"),
        gene_id = c("G1", "G2", "G3")
    )
    GenomeInfoDb::seqlengths(gr) <- c(chr1 = 500000L)
    gr
}

mock_loops_df <- function() {
    data.frame(
        c1 = c("chr1", "chr1", "chr1"),
        s1 = c(9500, 40000, 140000),
        e1 = c(10500, 45000, 145000),
        c2 = c("chr1", "chr1", "chr1"),
        s2 = c(99500, 99500, 220000),
        e2 = c(100500, 100500, 225000),
        score = c(10, 8, 4)
    )
}

test_that("regionAnno, regionAnnoList, and baseModData are self-explanatory and 100% backward-compatible", {
    skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
    pk <- readPeakFile(system.file("extdata", "sample_peaks.txt", package = "epiSeeker"))[1:30]

    ra <- annotateSeq(pk, TxDb = txdb, verbose = FALSE)
    expect_s4_class(ra, "regionAnno")
    expect_s4_class(ra, "csAnno")
    expect_equal(class(ra)[1], "regionAnno")
    expect_equal(methods::slotNames("regionAnno"), methods::slotNames("csAnno"))

    ral <- regionAnnoList(g1 = ra, g2 = ra)
    expect_s4_class(ral, "regionAnnoList")
    expect_s4_class(ral, "csAnnoList")
    expect_s4_class(ral[1], "regionAnnoList")
    expect_equal(names(ral[2]), "g2")

    ## Hyphenated sample names work without eval(parse()) errors
    loci <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100, 250, 400), width = 1L))
    GenomeInfoDb::seqlengths(loci) <- c(chr1 = 10000L)
    bm <- baseModData(
        value1 = cbind(`K562-rep1` = c(12, 20, 8), `K562-rep2` = c(15, 18, 9)),
        value2 = cbind(`K562-rep1` = c(0.8, 0.2, 0.5), `K562-rep2` = c(0.75, 0.25, 0.4)),
        gr = loci,
        valueNames = c("Cov", "Methylation")
    )
    expect_s4_class(bm, "baseModData")
    expect_s4_class(bm, "bmData")
    expect_s4_class(bm, "RangedSummarizedExperiment")
    expect_equal(colnames(bm), c("K562-rep1", "K562-rep2"))

    ## Direct coercion from RangedSummarizedExperiment / BSseq-compatible objects
    se_coerced <- baseModData(SummarizedExperiment::SummarizedExperiment(
        assays = SummarizedExperiment::assays(bm),
        rowRanges = SummarizedExperiment::rowRanges(bm),
        colData = SummarizedExperiment::colData(bm)
    ))
    expect_s4_class(se_coerced, "baseModData")
    expect_equal(colnames(se_coerced), c("K562-rep1", "K562-rep2"))
})

test_that("annotateSeq() dispatches polymorphically across 1D GRanges, GRangesList, and 2D GInteractions", {
    tx <- mock_tx_gr()
    g1 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(10100, 42000), width = 300))
    g2 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100200, 210000), width = 300))

    r_single <- suppressMessages(annotateSeq(g1, TxDb = tx, verbose = FALSE))
    expect_s4_class(r_single, "regionAnno")

    grl <- GenomicRanges::GRangesList(clusterA = g1, clusterB = g2)
    r_groups <- suppressMessages(annotateSeq(grl, TxDb = tx, verbose = FALSE))
    expect_s4_class(r_groups, "regionAnnoList")
    expect_equal(names(r_groups), c("clusterA", "clusterB"))

    gi <- readLoops(mock_loops_df())
    r_loops <- suppressMessages(annotateSeq(gi, TxDb = tx, verbose = FALSE))
    expect_s4_class(r_loops, "loopAnno")
})

test_that("fortify(), as.data.frame(), and as.GRanges() work across all four core S4 classes", {
    skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
    pk <- readPeakFile(system.file("extdata", "sample_peaks.txt", package = "epiSeeker"))[1:25]
    ra <- annotateSeq(pk, TxDb = txdb, verbose = FALSE)
    ral <- regionAnnoList(A = ra, B = ra)
    la <- suppressMessages(annotateLoops(mock_loops_df(), TxDb = mock_tx_gr(), verbose = FALSE))
    loci <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100, 250), width = 1L))
    bm <- baseModData(
        value1 = cbind(s1 = c(10, 15), s2 = c(12, 18)),
        value2 = cbind(s1 = c(0.8, 0.1), s2 = c(0.7, 0.2)),
        gr = loci,
        valueNames = c("Cov", "Methylation")
    )

    ## as.GRanges
    expect_s4_class(as.GRanges(ra), "GRanges")
    expect_s4_class(as.GRanges(ral), "GRanges")
    expect_true(".id" %in% names(S4Vectors::mcols(as.GRanges(ral))))
    expect_s4_class(as.GRanges(la), "GRanges")
    expect_s4_class(as.GRanges(bm), "GRanges")

    ## as.data.frame
    expect_true(is.data.frame(as.data.frame(ra)))
    expect_true(is.data.frame(as.data.frame(ral)))
    expect_equal(unique(as.data.frame(ral)$.id), c("A", "B"))
    expect_true(is.data.frame(as.data.frame(la)))
    expect_true(is.data.frame(as.data.frame(bm)))

    ## fortify contract -> ggplot2 build verification
    f_ra <- fortify(ra)
    expect_true(all(c("distanceToTSS", "Feature") %in% names(f_ra)))
    f_ra_stat <- fortify(ra, type = "stat")
    expect_true(all(c("Feature", "Frequency") %in% names(f_ra_stat)))

    f_ral <- fortify(ral, type = "stat")
    expect_true(all(c(".id", "Feature", "Frequency") %in% names(f_ral)))

    f_la <- fortify(la, type = "stat")
    expect_equal(nrow(f_la), 3L)

    f_bm <- fortify(bm)
    expect_equal(nrow(f_bm), 4L)
    expect_true(all(c("seqnames", "pos", "sample", "Cov", "Methylation") %in% names(f_bm)))
    expect_ggplot_builds(ggplot2::ggplot(f_bm, ggplot2::aes(x = pos, y = Methylation, color = sample)) +
                         ggplot2::geom_point())
})

test_that("dplyr verbs work directly on regionAnno, regionAnnoList, loopAnno, and baseModData", {
    skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
    pk <- readPeakFile(system.file("extdata", "sample_peaks.txt", package = "epiSeeker"))[1:40]
    ra <- annotateSeq(pk, TxDb = txdb, verbose = FALSE)

    ra_sub <- ra |>
        dplyr::filter(abs(distanceToTSS) <= 3000) |>
        dplyr::mutate(abs_dist = abs(distanceToTSS)) |>
        dplyr::arrange(abs_dist) |>
        dplyr::slice(1:5)
    expect_s4_class(ra_sub, "regionAnno")
    expect_equal(ra_sub@peakNum, length(ra_sub@anno))
    expect_lte(ra_sub@peakNum, 5L)
    expect_true("abs_dist" %in% names(S4Vectors::mcols(ra_sub@anno)))
    expect_false(is.null(annoSource(ra_sub)$TxDb))

    ral <- regionAnnoList(A = ra, B = ra)
    ral_sub <- ral |> dplyr::slice(1:3)
    expect_s4_class(ral_sub, "regionAnnoList")
    expect_equal(ral_sub[["A"]]@peakNum, 3L)

    skip_if_not_installed("org.Hs.eg.db")
    f_bedpe <- tempfile(fileext = ".bedpe")
    writeLines(c("chr17\t7685000\t7690000\tchr17\t7740000\t7745000",
                 "chr17\t7500000\t7505000\tchr17\t7600000\t7605000"), f_bedpe)
    la <- annotateLoops(f_bedpe, TxDb = txdb, verbose = FALSE)
    la_sub <- la |>
        dplyr::mutate(span_kb = span / 1000) |>
        dplyr::filter(span > 50000)
    expect_s4_class(la_sub, "loopAnno")
    expect_equal(sum(la_sub@loopStat$n), length(la_sub@loops))
    expect_true("span_kb" %in% names(S4Vectors::mcols(la_sub@loops)))

    loci <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100, 250, 500), width = 1L))
    bm <- baseModData(value1 = cbind(s1 = c(10, 20, 30)), gr = loci, valueNames = "Cov")
    bm_sub <- bm |> dplyr::filter(pos >= 200) |> dplyr::mutate(tag = "kept") |> dplyr::slice(1)
    expect_s4_class(bm_sub, "baseModData")
    expect_equal(nrow(bm_sub), 1L)
    expect_equal(S4Vectors::mcols(SummarizedExperiment::rowRanges(bm_sub))$tag, "kept")
})

test_that("unified downstream generics annoChecks(), seq2gene(), and plotAnnoBar() span modalities", {
    skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
    pk <- readPeakFile(system.file("extdata", "sample_peaks.txt", package = "epiSeeker"))[1:25]
    ra <- annotateSeq(pk, TxDb = txdb, verbose = FALSE)

    f_bedpe <- tempfile(fileext = ".bedpe")
    writeLines(c("chr17\t7668000\t7688000\tchr17\t7740000\t7745000",
                 "chr17\t7500000\t7505000\tchr17\t7600000\t7605000"), f_bedpe)
    la <- annotateLoops(f_bedpe, TxDb = txdb, verbose = FALSE)

    ## plotAnnoBar works on loopAnno as well as regionAnno / regionAnnoList
    expect_ggplot_builds(plotAnnoBar(ra))
    expect_ggplot_builds(plotAnnoBar(la))

    ## annoChecks works across loopAnno, baseModData, and raw GRanges + TxDb
    ck_la <- annoChecks(la)
    expect_equal(ck_la$n_loops, 2L)
    expect_false(ck_la$build$suspect)

    loci <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100000, 200000), width = 1L))
    bm <- baseModData(value1 = cbind(s1 = c(10, 12)), gr = loci, valueNames = "Cov")
    ck_bm <- annoChecks(bm, TxDb = txdb)
    expect_equal(ck_bm$n_sites, 2L)
    expect_false(ck_bm$build$suspect)

    ck_raw <- annoChecks(pk, TxDb = txdb)
    expect_false(ck_raw$build$suspect)

    ## seq2gene works directly on regionAnno, loopAnno, and regionAnno + loops
    g_ra <- seq2gene(ra)
    expect_true(is.character(g_ra) && length(g_ra) >= 1L)
    g_la <- seq2gene(la)
    expect_true(is.character(g_la))
    pa17 <- annotateSeq(GenomicRanges::GRanges("chr17", IRanges::IRanges(7741000, 7741500)),
                        TxDb = txdb, verbose = FALSE)
    lnk <- seq2gene(pa17, loops = la)
    expect_true(is.data.frame(lnk) && "loop_genes" %in% names(lnk))
})
