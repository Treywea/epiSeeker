library(epiSeeker)

context("test the single-molecule adapter")

## two Fiber-seq reads on chr1: r1 opens 1101-1160 (FIRE) with m6A in it, r2 is closed there
ft_table <- function() {
    f <- tempfile(fileext = ".tsv")
    writeLines(c(
        paste("#ct", "st", "en", "fiber", "score", "strand", "HP", "ref_m6a", "m6a_qual", "ref_5mC", "5mC_qual",
              "ref_nuc_starts", "ref_nuc_lengths", "ref_msp_starts", "ref_msp_lengths", "fire", sep = "\t"),
        paste("chr1", 1000, 2000, "r1", 0, "+", 1, "1110,1120,1130,-1", "250,250,100,250", "1500", "240",
              "1300", "147", "1100", "60", "240", sep = "\t"),
        paste("chr1", 1000, 2000, "r2", 0, "-", 2, "1700", "250", "1500,1600", "10,250",
              "1080", "147", "1700", "50", "100", sep = "\t")
    ), f)
    f
}

test_that("fibertools tables become 1-based per-call ranges, with -1 dropped and counted", {
    x <- readModCalls(ft_table())
    expect_s4_class(x, "GRanges")
    expect_equal(sort(unique(x$type)), c("5mC", "m6A", "msp", "nuc"))
    m6a <- x[x$type == "m6A"]
    expect_equal(GenomicRanges::start(m6a[m6a$read_id == "r1"]), c(1111, 1121, 1131))
    expect_equal(m6a$modified[m6a$read_id == "r1"], c(TRUE, TRUE, FALSE))     # 100/255 < 0.5
    expect_equal(S4Vectors::metadata(x)$modSource$n_unplaced, 1)
    msp <- x[x$type == "msp"]
    expect_equal(GenomicRanges::start(msp), c(1101, 1701))
    expect_equal(GenomicRanges::end(msp), c(1160, 1750))
    expect_equal(msp$modified, c(TRUE, FALSE))                               # FIRE score > 230
    reads <- S4Vectors::metadata(x)$reads
    expect_equal(reads$start, c(1001, 1001))
    expect_equal(reads$HP, c(1L, 2L))
    ## region filter keeps reads overlapping it and only their calls inside it
    y <- readModCalls(ft_table(), region = GenomicRanges::GRanges("chr1:1100-1200"))
    expect_true(all(GenomicRanges::start(y) <= 1200 & GenomicRanges::end(y) >= 1100))
})

test_that("modkit extract full and extract calls are read", {
    f <- tempfile(fileext = ".tsv")
    writeLines(c(
        paste("read_id", "forward_read_position", "ref_position", "chrom", "mod_strand", "ref_strand",
              "ref_mod_strand", "fw_soft_clipped_start", "fw_soft_clipped_end", "alignment_start",
              "alignment_end", "read_length", "mod_qual", "mod_code", "base_qual", "ref_kmer", "query_kmer",
              "canonical_base", "modified_primary_base", "inferred", "flag", sep = "\t"),
        paste("a", 5, 99, "chr2", "+", "+", "+", 0, 0, 90, 300, 210, 0.9, "m", 30, "ACGTA", "ACGTA", "C", "C", "false", 0, sep = "\t"),
        paste("a", 9, 109, "chr2", "+", "+", "+", 0, 0, 90, 300, 210, 0.1, "m", 30, "ACGTA", "ACGTA", "C", "C", "false", 0, sep = "\t"),
        paste("b", 3, -1, "chr2", "+", "+", "+", 0, 0, 90, 300, 210, 0.9, "m", 30, "ACGTA", "ACGTA", "C", "C", "false", 0, sep = "\t")
    ), f)
    x <- readModCalls(f)
    expect_equal(S4Vectors::metadata(x)$modSource$format, "modkit")
    expect_equal(GenomicRanges::start(x), c(100, 110))
    expect_equal(x$type, c("5mC", "5mC"))
    expect_equal(x$modified, c(TRUE, FALSE))
    expect_equal(S4Vectors::metadata(x)$modSource$n_unplaced, 1)
    expect_equal(S4Vectors::metadata(x)$reads$start, 91)

    g <- tempfile(fileext = ".tsv")
    writeLines(c(
        paste("read_id", "ref_position", "chrom", "ref_strand", "call_prob", "call_code", "canonical_base", "fail", sep = "\t"),
        paste("a", 99, "chr2", "+", 0.95, "m", "C", "false", sep = "\t"),
        paste("a", 109, "chr2", "+", 0.90, "-", "C", "false", sep = "\t"),
        paste("a", 119, "chr2", "+", 0.55, "m", "C", "true", sep = "\t")
    ), g)
    y <- readModCalls(g, format = "modkit")
    expect_equal(length(y), 2)                                               # the failed call is dropped
    expect_equal(y$type, c("5mC", "5mC"))
    expect_equal(y$modified, c(TRUE, FALSE))
})

test_that("calls summarise to a bmData that the existing functions take", {
    x <- readModCalls(ft_table())
    b <- summarizeModCalls(x, type = "5mC", sampleName = "s")
    expect_s4_class(b, "bmData")
    expect_equal(SummarizedExperiment::assayNames(b), c("Cov", "Methylation"))
    ## fibertools lists only calls above its ML filter -> coverage = reads spanning, of the strands
    ## that gave 5mC calls: 1501 has calls from r1 (+, modified) and r2 (-), 1601 only from r2 (-)
    v <- SummarizedExperiment::assay(b, "Methylation")[GenomicRanges::start(b) == 1501, 1]
    expect_equal(unname(v), 0.5)
    cv <- SummarizedExperiment::assay(b, "Cov")[, 1]
    expect_equal(unname(cv[GenomicRanges::start(b) == 1501]), 2)
    expect_equal(unname(cv[GenomicRanges::start(b) == 1601]), 1)
    ## the same calls from a tool that lists unmodified calls -> coverage = calls
    xm <- x; S4Vectors::metadata(xm)$modSource$format <- "modkit"
    expect_true(epiSeeker:::.sm_lists_negatives(xm[xm$type == "5mC"]))
    expect_false(epiSeeker:::.sm_lists_negatives(x[x$type == "5mC"]))
    bm <- summarizeModCalls(xm, type = "5mC")
    expect_equal(unname(SummarizedExperiment::assay(bm, "Cov")[GenomicRanges::start(bm) == 1501, 1]), 2)
    ## m6A of Fiber-seq lists only modified bases -> coverage = reads spanning the position
    expect_equal(epiSeeker:::.sm_lists_negatives(x[x$type == "m6A" & x$modified]), FALSE)
    a <- summarizeModCalls(x[x$type != "m6A" | x$modified], type = "m6A")
    expect_true(all(SummarizedExperiment::assay(a, "Cov") == 2))
    f <- tempfile(fileext = ".rds"); saveRDS(x, f); expect_identical(readRDS(f), x)
})

test_that("bedMethyl reads as bmData", {
    f <- tempfile(fileext = ".bed")
    writeLines(c(
        "chr1\t99\t100\tm\t10\t+\t99\t100\t255,0,0\t10\t80.00\t8\t2\t0\t0\t0\t0\t0",
        "chr1\t149\t150\tm\t5\t+\t149\t150\t255,0,0\t5\t20.00\t1\t4\t0\t0\t0\t0\t0",
        "chr1\t149\t150\th\t5\t+\t149\t150\t255,0,0\t5\t0.00\t0\t5\t0\t0\t0\t0\t0"
    ), f)
    expect_error(readBedMethyl(f), "several modification codes")
    b <- readBedMethyl(f, mod = "m", sampleName = "s1")
    expect_s4_class(b, "bmData")
    expect_equal(GenomicRanges::start(b), c(100, 150))
    expect_equal(unname(SummarizedExperiment::assay(b, "Methylation")[, 1]), c(0.8, 0.2))
    expect_equal(unname(SummarizedExperiment::assay(b, "Cov")[, 1]), c(10, 5))
})

test_that("modReadMatrix values by type, NA for reads not spanning the region", {
    x <- readModCalls(ft_table())
    rr <- GenomicRanges::GRanges(c("chr1:1101-1160", "chr1:1701-1800", "chr1:900-1100"))
    m <- modReadMatrix(x, rr, type = "msp")
    expect_equal(unname(m["r1", ]), c(1, 0, NA))
    expect_equal(unname(m["r2", ]), c(0, 0.5, NA))
    expect_equal(unname(modReadMatrix(x, rr[1], type = "nuc")[, 1]), c(0, 60 / 60))   # r2 nucleosome 1081-1227
    ## fibertools (only calls above its ML filter): modified calls per kb
    m6 <- GenomicRanges::GRanges("chr1:1101-1200")
    expect_equal(unname(modReadMatrix(x, m6, type = "m6A")[, 1]), c(20, 0))
    ## a table that lists unmodified calls: fraction modified, NA where a read has no call
    xm <- x; S4Vectors::metadata(xm)$modSource$format <- "modkit"
    expect_equal(unname(modReadMatrix(xm, m6, type = "m6A")[, 1]), c(2 / 3, NA))
    m5 <- modReadMatrix(xm, GenomicRanges::GRanges(c("chr1:1450-1650", "chr1:1700-1800")), type = "5mC")
    expect_equal(unname(m5[, 1]), c(1, 0.5))
    expect_true(all(is.na(m5[, 2])))
    ## plotModReads keeps the reads covering most of the region
    expect_s3_class(plotModReads(x, GenomicRanges::GRanges("chr1:1001-2000"), max_reads = 1), "ggplot")
})

test_that("per-read matrix and co-occurrence go in the right direction", {
    ## 20 reads: in 10 both regions are open, in 10 both closed -> positive association
    rows <- vapply(seq_len(20), function(i) {
        open <- i <= 10
        paste("chr1", 0, 3000, paste0("r", i), 0, "+", ".",
              if (open) "100,1100" else ".", if (open) "250,250" else ".",
              if (open) "100,1100" else "2500", if (open) "50,50" else "50", if (open) "240,240" else "100", sep = "\t")
    }, "")
    f <- tempfile(fileext = ".tsv")
    writeLines(c(paste("#ct", "st", "en", "fiber", "score", "strand", "HP", "ref_m6a", "m6a_qual",
                       "ref_msp_starts", "ref_msp_lengths", "fire", sep = "\t"), rows), f)
    x <- readModCalls(f)
    r1 <- GenomicRanges::GRanges("chr1:101-150"); r2 <- GenomicRanges::GRanges("chr1:1101-1150")
    rr <- c(r1, r2); names(rr) <- c("a", "b")
    m <- modReadMatrix(x, rr, type = "msp")
    expect_equal(dim(m), c(20, 2))
    expect_equal(unname(m[1:10, 1]), rep(1, 10))
    expect_equal(unname(m[11:20, 1]), rep(0, 10))
    co <- modCooccurrence(x, r1, r2, type = "msp")
    expect_equal(co$n_reads, 20)
    expect_equal(as.vector(co$table), c(10, 0, 0, 10))
    expect_lt(co$p_value, 0.001)
    ## independence: region 2 open in half of each group
    rows2 <- vapply(seq_len(20), function(i) {
        o1 <- i <= 10; o2 <- i %% 2 == 0
        st <- c(if (o1) 100, if (o2) 1100)
        paste("chr1", 0, 3000, paste0("q", i), 0, "+", ".", ".", ".",
              if (length(st)) paste(st, collapse = ",") else ".",
              if (length(st)) paste(rep(50, length(st)), collapse = ",") else ".",
              if (length(st)) paste(rep(240, length(st)), collapse = ",") else ".", sep = "\t")
    }, "")
    g <- tempfile(fileext = ".tsv")
    writeLines(c(paste("#ct", "st", "en", "fiber", "score", "strand", "HP", "ref_m6a", "m6a_qual",
                       "ref_msp_starts", "ref_msp_lengths", "fire", sep = "\t"), rows2), g)
    co2 <- modCooccurrence(readModCalls(g), r1, r2, type = "msp")
    expect_gt(co2$p_value, 0.5)
    expect_s3_class(plotModReads(x, GenomicRanges::GRanges("chr1:1-3000"), peaks = c(r1, r2)), "ggplot")
})

## fibertools-like table: read i spans 0-6000, MSPs given as 0-based starts and lengths
sm_reads_table <- function(msps) {
    rows <- vapply(seq_along(msps), function(i) {
        s <- msps[[i]]
        paste("chr1", 0, 6000, paste0("r", i), 0, "+", ".", ".", ".",
              if (length(s)) paste(s[, 1], collapse = ",") else ".",
              if (length(s)) paste(s[, 2], collapse = ",") else ".",
              if (length(s)) paste(rep(100, nrow(s)), collapse = ",") else ".", sep = "\t")
    }, "")
    f <- tempfile(fileext = ".tsv")
    writeLines(c(paste("#ct", "st", "en", "fiber", "score", "strand", "HP", "ref_m6a", "m6a_qual",
                       "ref_msp_starts", "ref_msp_lengths", "fire", sep = "\t"), rows), f)
    readModCalls(f)
}

test_that("modCooccurrence(adjust = \"read\") removes an association made by per-read openness", {
    r1 <- GenomicRanges::GRanges("chr1:1001-1100"); r2 <- GenomicRanges::GRanges("chr1:3001-3100")
    ## per-read confound: "high" reads carry MSPs over much of the read and open each region in
    ## 80% of reads, "low" reads in 10%; within each kind the two regions are exactly independent
    n <- 400
    high <- rep(c(TRUE, FALSE), each = n / 2)
    k <- seq_len(n / 2)
    o1 <- c(k <= 160, k <= 20)
    o2 <- c(k <= 128 | (k > 160 & k <= 192), k <= 2 | (k > 20 & k <= 38))
    msps <- lapply(seq_len(n), function(i) {
        bg <- if (high[i]) seq(4000, 5800, by = 200) else c(4000, 5000)  # background MSPs outside the regions
        rbind(if (o1[i]) c(1000, 100), if (o2[i]) c(3000, 100), cbind(bg, if (high[i]) 150 else 60))
    })
    x <- sm_reads_table(msps)
    expect_warning(old <- modCooccurrence(x, r1, r2, adjust = "none"), "per-read openness")
    expect_equal(old$adjust, "none")
    expect_null(old$adj_p_value)
    expect_lt(old$p_value, 0.01)
    expect_gt(old$odds_ratio, 1)
    lg <- modCooccurrence(x, r1, r2)
    expect_equal(lg$adjust, "read")
    expect_identical(lg$table, old$table)
    expect_equal(lg$p_value, old$p_value)
    expect_gt(lg$adj_p_value, 0.05)
    expect_equal(lg$adjust_method, "logistic")
    expect_match(lg$covariate$how, "outside the two regions")
    cm <- modCooccurrence(x, r1, r2, adjust = "read", method = "cmh")
    expect_gt(cm$adj_p_value, 0.05)
    ## the "outside" covariate leaves out both regions: read 201 ("low", both regions open) has
    ## background MSPs of 2 x 60 bp over 6000 - 200 bp; the whole read adds the two 100-bp MSPs
    cv <- epiSeeker:::.sm_read_openness(x, "msp", exclude = c(r1, r2))
    expect_equal(unname(cv["r201"]), 120 / 5800)
    cv_all <- epiSeeker:::.sm_read_openness(x, "msp")
    expect_equal(unname(cv_all["r201"]), 320 / 6000)
    expect_gt(modCooccurrence(x, r1, r2, adjust = "read", covariate = "all")$adj_p_value, 0.05)
    ## a numeric covariate is used as given
    nm <- modCooccurrence(x, r1, r2, adjust = "read", covariate = stats::setNames(as.numeric(high), paste0("r", seq_len(n))))
    expect_gt(nm$adj_p_value, 0.05)
    expect_match(nm$covariate$how, "given by the user")
    expect_error(modCooccurrence(x, r1, r2, adjust = "read", covariate = 1:3), "named by read id")
})

test_that("modCooccurrence(adjust = \"read\") with a numeric covariate equals glm(open2 ~ open1 + covariate)", {
    ## the base-singlemolecule skill passes its own per-read covariate and used to fit this glm itself
    r1 <- GenomicRanges::GRanges("chr1:1001-1100"); r2 <- GenomicRanges::GRanges("chr1:3001-3100")
    set.seed(11)
    n <- 150
    z <- stats::rnorm(n)
    msps <- lapply(seq_len(n), function(i) {
        o1 <- stats::runif(1) < stats::plogis(z[i]); o2 <- stats::runif(1) < stats::plogis(z[i])
        rbind(if (o1) c(1000, 100), if (o2) c(3000, 100), c(4000, 60))
    })
    x <- sm_reads_table(msps)
    cv <- stats::setNames(z + stats::rnorm(n, sd = 0.5), paste0("r", seq_len(n)))
    co <- modCooccurrence(x, r1, r2, adjust = "read", method = "logistic", covariate = cv)
    m <- modReadMatrix(x, c(r1, r2), type = "msp")
    ok <- stats::complete.cases(m)
    d <- data.frame(o1 = m[ok, 1] >= 0.5, o2 = m[ok, 2] >= 0.5, cv = cv[rownames(m)[ok]])
    cf <- summary(stats::glm(o2 ~ o1 + cv, family = stats::binomial, data = d))$coefficients
    expect_equal(co$adj_odds_ratio, exp(cf["o1TRUE", 1]))
    expect_equal(co$adj_p_value, cf["o1TRUE", 4])
    expect_equal(co$n_reads, nrow(d))
})

test_that("modCooccurrence(adjust = \"read\") keeps a real same-molecule association", {
    r1 <- GenomicRanges::GRanges("chr1:1001-1100"); r2 <- GenomicRanges::GRanges("chr1:3001-3100")
    set.seed(7)
    n <- 200
    msps <- lapply(seq_len(n), function(i) {
        o1 <- runif(1) < 0.5
        o2 <- if (runif(1) < 0.85) o1 else !o1          # region 2 follows region 1 on the molecule
        nbg <- sample(1:8, 1)                             # openness elsewhere, unrelated to the pair
        rbind(if (o1) c(1000, 100), if (o2) c(3000, 100), cbind(4000 + 200 * seq_len(nbg), 100))
    })
    x <- sm_reads_table(msps)
    for (m in c("logistic", "cmh")) {
        co <- modCooccurrence(x, r1, r2, adjust = "read", method = m)
        expect_lt(co$adj_p_value, 0.01)
        expect_gt(co$adj_odds_ratio, 1)
    }
})

test_that("modControlPairs draws distance-matched pairs away from `exclude`, inside the window", {
    win <- GenomicRanges::GRanges(c("chr1:1-200000", "chr2:5001-90000"))
    ## 20 pairs: odd-width and even-width regions, half-integer and integer centre distances,
    ## region2 on either side of region1, on two chromosomes
    set.seed(3)
    s1 <- c(sample(20000:180000, 14), sample(20000:80000, 6))
    w1 <- sample(150:450, 20)
    w2 <- sample(150:450, 20)
    dd <- sample(c(-1, 1), 20, replace = TRUE) * sample(1000:9000, 20)
    chr <- rep(c("chr1", "chr2"), c(14, 6))
    r1 <- GenomicRanges::GRanges(chr, IRanges::IRanges(s1, width = w1))
    r2 <- GenomicRanges::GRanges(chr, IRanges::IRanges(s1 + dd, width = w2))
    peaks <- c(r1, r2, GenomicRanges::GRanges(chr, IRanges::IRanges(s1 + 3 * dd, width = 300)))
    gap <- 1000
    cp <- modControlPairs(r1, r2, window = win, exclude = peaks, n = 20, gap = gap, seed = 1)
    expect_equal(nrow(cp), 400)
    expect_equal(sort(unique(cp$control)), 1:20)
    g1 <- GenomicRanges::GRanges(cp$seqnames, IRanges::IRanges(cp$start1, cp$end1))
    g2 <- GenomicRanges::GRanges(cp$seqnames, IRanges::IRanges(cp$start2, cp$end2))
    ## A1: no control region within `gap` bp of `exclude`
    expect_false(any(IRanges::overlapsAny(GenomicRanges::resize(g1, GenomicRanges::width(g1) + 2 * gap, fix = "center"), peaks)))
    expect_false(any(IRanges::overlapsAny(GenomicRanges::resize(g2, GenomicRanges::width(g2) + 2 * gap, fix = "center"), peaks)))
    ## A2: centre distance within 0.5 bp, same side; the distance column is the pair's
    i <- as.integer(cp$pair_id)
    cen <- function(s, e) (s + e) / 2
    d_in <- cen(GenomicRanges::start(r2), GenomicRanges::end(r2)) - cen(GenomicRanges::start(r1), GenomicRanges::end(r1))
    d_ct <- cen(cp$start2, cp$end2) - cen(cp$start1, cp$end1)
    expect_true(all(abs(d_ct - d_in[i]) <= 0.5))
    expect_true(all(sign(d_ct) == sign(d_in[i])))
    expect_equal(cp$distance, abs(d_in[i]))
    ## A3: widths of the regions they stand for
    expect_equal(GenomicRanges::width(g1), w1[i])
    expect_equal(GenomicRanges::width(g2), w2[i])
    ## A4: inside the pair's window, same chromosome
    expect_equal(cp$seqnames, chr[i])
    expect_true(all(IRanges::overlapsAny(g1, win, type = "within") & IRanges::overlapsAny(g2, win, type = "within")))
    ## controls of one pair are distinct placements
    expect_false(any(duplicated(paste(cp$pair_id, cp$start1))))
    ## A2/A3: equal widths and whole-number distances give exactly the same distance
    q1 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(50001, 120001), width = 401))
    q2 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(53001, 115001), width = 401))
    cq <- modControlPairs(q1, q2, window = win[1], n = 10, width = 400, seed = 2)
    expect_true(all(cq$end1 - cq$start1 + 1 == 400 & cq$end2 - cq$start2 + 1 == 400))
    expect_equal(cq$start2 - cq$start1, rep(c(3000, -5000), each = 10))
})

test_that("modControlPairs lists exactly the allowed placements", {
    ## window 1-3000, pair of 100-bp regions 500 bp apart (starts s and s + 500, s in 1-2401);
    ## exclude 1201-1300 with gap 1000: a region at s is allowed if s + 99 <= 200 or s >= 2301
    ## left region allowed for s <= 101 or s >= 2301; right one for s + 500 <= 101 (never) or
    ## s + 500 >= 2301 -> s in 2301-2401, all 101 placements
    r1 <- GenomicRanges::GRanges("chr1:20001-20100"); r2 <- GenomicRanges::GRanges("chr1:20501-20600")
    win <- GenomicRanges::GRanges("chr1:1-3000")
    ex <- GenomicRanges::GRanges("chr1:1201-1300")
    expect_error(modControlPairs(r1, r2, window = win, exclude = ex), "no `window` range overlaps")
    win2 <- c(win, GenomicRanges::GRanges("chr1:20001-20100"))   # the pair needs a window: give it the first one
    r1b <- GenomicRanges::GRanges("chr1:2501-2600"); r2b <- GenomicRanges::GRanges("chr1:3001-3100")
    ## r1b overlaps the window; the regions themselves are not excluded here
    cp <- modControlPairs(r1b, r2b, window = win, exclude = ex, n = 101, seed = 1)
    expect_equal(sort(cp$start1), 2301:2401)
    expect_equal(unique(cp$n_allowed), 101)
    ## one more placement than there is
    expect_error(modControlPairs(r1b, r2b, window = win, exclude = ex, n = 102, seed = 1),
                 "pair 1 \\(101 placements\\)")
    ## the boundary: exactly `gap` bp between control and exclude is allowed, `gap` - 1 is not
    ex2 <- GenomicRanges::GRanges("chr1:2000-2000")
    ## (10-bp regions at a and a + 20, window 1-4000: left block a <= 970, right block 3001-3971)
    al <- function(s) {   # allowed starts by brute force
        ok <- function(a) a >= 1 && a + 9 <= 4000 && (a + 9 + 1000 < 2000 || a - 1000 > 2000)
        vapply(s, function(a) ok(a) && ok(a + 20), TRUE)
    }
    expect_equal(sum(al(1:4000)), 970 + 971)
    cp2 <- modControlPairs(GenomicRanges::GRanges("chr1:1-10"), GenomicRanges::GRanges("chr1:21-30"),
                           window = GenomicRanges::GRanges("chr1:1-4000"), exclude = ex2, n = 1941, gap = 1000, seed = 1)
    expect_equal(sort(cp2$start1), which(al(1:4000)))
    expect_true(all(c(970, 3001) %in% cp2$start1))         # right region ends 1000 bp before 2000 / starts 1000 bp after
    expect_false(any(c(971, 3000) %in% cp2$start1))
})

test_that("modControlPairs is reproducible with a seed and checks its input", {
    r1 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(10001, 30001), width = 300))
    r2 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(14001, 31501), width = 300))
    win <- GenomicRanges::GRanges("chr1:1-60000")
    a <- modControlPairs(r1, r2, window = win, seed = 42)
    b <- modControlPairs(r1, r2, window = win, seed = 42)
    expect_identical(a, b)
    expect_false(identical(a$start1, modControlPairs(r1, r2, window = win, seed = 43)$start1))
    ## the caller's random numbers are untouched
    set.seed(99); before <- .Random.seed
    invisible(modControlPairs(r1, r2, window = win, seed = 1))
    expect_identical(.Random.seed, before)
    ## by default the pairs themselves are excluded (with the gap)
    g <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(a$start1, a$start2), c(a$end1, a$end2)))
    expect_false(any(IRanges::overlapsAny(GenomicRanges::resize(g, 300 + 2000, fix = "center"), c(r1, r2))))
    names(r1) <- c("p1", "p2")
    expect_equal(unique(modControlPairs(r1, r2, window = win, seed = 1)$pair_id), c("p1", "p2"))
    expect_error(modControlPairs(r1, r2[1], window = win), "same length")
    expect_error(modControlPairs(r1, GenomicRanges::GRanges(c("chr1:14001-14300", "chr2:1-300")), window = win), "one chromosome")
    expect_error(modControlPairs(r1, r2, window = win, n = 0), "positive")
    ## pair p2 has no room in its window (every placement is within 1000 bp of the pair itself)
    expect_error(modControlPairs(r1, r2, window = GenomicRanges::GRanges(c("chr1:1-16000", "chr1:29001-33000")), n = 5),
                 "not enough room for 5 control pairs .* 1 pair\\(s\\): pair p2 \\(0 placements\\)")
})

test_that("modCooccurrenceTable tests pairs and controls as modCooccurrence does", {
    r1 <- GenomicRanges::GRanges("chr1:1001-1100"); r2 <- GenomicRanges::GRanges("chr1:3001-3100")
    set.seed(5)
    n <- 120
    z <- stats::rnorm(n)
    msps <- lapply(seq_len(n), function(i) {
        o <- stats::runif(4) < stats::plogis(z[i])
        rbind(if (o[1]) c(1000, 100), if (o[2]) c(3000, 100), if (o[3]) c(4300, 100), if (o[4]) c(5000, 300))
    })
    x <- sm_reads_table(msps)
    ctl <- data.frame(pair_id = "1", control = 1:2, seqnames = "chr1", start1 = c(4301, 1001),
                      end1 = c(4400, 1100), start2 = c(5001, 1201), end2 = c(5300, 1300), distance = 2000)
    tb <- modCooccurrenceTable(x, r1, r2, controls = ctl, adjust = "none")
    expect_equal(tb$set, c("pairs", "control", "control"))
    expect_equal(tb$distance, c(2000, 2000, 2000))
    for (k in 1:3) {
        co <- suppressWarnings(modCooccurrence(x, GenomicRanges::GRanges("chr1", IRanges::IRanges(tb$start1[k], tb$end1[k])),
                              GenomicRanges::GRanges("chr1", IRanges::IRanges(tb$start2[k], tb$end2[k])), adjust = "none"))
        expect_equal(tb$odds_ratio[k], co$odds_ratio)
        expect_equal(tb$p_value[k], co$p_value)
        expect_equal(tb$n_reads[k], co$n_reads)
    }
    expect_null(tb$adj_p_value)
    expect_equal(tb$positive[1], tb$odds_ratio[1] > 1 && tb$p_value[1] < 0.05)
    expect_true(is.na(tb$positive[3]))                     # nothing opens at 1201-1300: not testable
    sm <- attr(tb, "summary")
    expect_equal(sm$set, c("pairs", "control"))
    expect_equal(sm$n_pairs, c(1L, 2L))
    expect_equal(sm$n_testable, c(1L, 1L))
    expect_equal(sm$n_positive, c(sum(tb$positive[1]), sum(tb$positive[2])))
    expect_warning(modCooccurrenceTable(x, r1, r2, controls = NULL, adjust = "none"), "modControlPairs")
    ## default adjusted: positive from the adjusted OR and p
    ta <- modCooccurrenceTable(x, r1, r2, controls = ctl, alpha = 0.5)
    co <- modCooccurrence(x, r1, r2)
    expect_equal(ta$adj_odds_ratio[1], co$adj_odds_ratio)
    expect_equal(ta$adj_p_value[1], co$adj_p_value)
    expect_equal(ta$positive[1], co$adj_odds_ratio > 1 && co$adj_p_value < 0.5)
    expect_equal(ta$odds_ratio, tb$odds_ratio)
    ## controls straight from modControlPairs()
    cp <- modControlPairs(r1, r2, window = GenomicRanges::GRanges("chr1:1-6000"), width = 100,
                          gap = 0, n = 3, seed = 1)
    t2 <- modCooccurrenceTable(x, r1, r2, controls = cp)
    expect_equal(nrow(t2), 4)
    expect_equal(attr(t2, "summary")$n_pairs, c(1L, 3L))
    t0 <- modCooccurrenceTable(x, r1[0], r2[0], controls = cp)   # controls only
    expect_equal(t0$odds_ratio, t2$odds_ratio[-1])
    expect_equal(attr(t0, "summary")$set, "control")
    expect_error(modCooccurrenceTable(x, r1, r2, controls = data.frame(a = 1)), "modControlPairs")
})
