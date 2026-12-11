test_that("seq_evidence_status audits csAnno, loopAnno, and bmData records offline without API keys", {
    ## 1. Mock csAnno interpretation with observed + out-of-evidence genes & check contradiction
    ev_cs <- structure(list(
        text = "## Overview\nGENOME BUILD SUSPECT\n## Promoter genes\nMYC, GATA1",
        sections = list(overview = "GENOME BUILD SUSPECT"),
        evidence = list(
            promoter_genes = c("MYC", "GATA1"),
            distal_genes = c("HBE1"),
            all_genes = c("MYC", "GATA1", "HBE1")
        ),
        assay_qc = list(assay = "TF", consistent = FALSE, reasons = "too wide")
    ), class = "seq_digest")

    res_cs <- structure(list(
        answer = "MYC and GATA1 promoter peaks.",
        candidates = list(list(label = "MYC", support = "MYC promoter; TP53 hypothesized")),
        assay_consistency = list(verdict = "Consistent", reason = "Looks fine."),
        narrative = "The build is consistent and MYC regulates downstream genes."
    ), class = c("seq_interpretation", "list"))
    attr(res_cs, "evidence") <- ev_cs
    attr(res_cs, "provenance") <- list(entry_point = "interpret,csAnno", ok = TRUE)

    aud <- seq_evidence_status(res_cs, symbols = c("MYC", "GATA1", "HBE1", "TP53"))
    expect_true(is.data.frame(aud))
    expect_true(all(c("cluster", "field", "gene", "entity_type", "evidence_tier", "status") %in% names(aud)))
    expect_equal(aud$status[aud$gene == "MYC"][1], "observed")
    expect_equal(aud$status[aud$gene == "TP53"][1], "out_of_evidence")

    sa <- attr(aud, "statement_audit")
    expect_true(is.data.frame(sa))
    expect_true(any(sa$audit_class == "check_contradicted"))
    expect_true(any(sa$audit_class == "hypothesis_or_unlinked"))

    ## 2. loopAnno interpretation: safe candidate language vs causal overclaim
    ev_lp <- structure(list(
        text = "## Overview\nLoops: 100\n## Genes at promoter anchors\nHBE1\t103\t54\t49\nHBG2\t94\t49\t45",
        sections = list(peak_links = "HBE1\t13\tOR51B4"),
        evidence = list(gene_hubs = data.frame(gene = c("HBE1", "HBG2", "MALAT1"), loops = c(103L, 94L, 235L)))
    ), class = "seq_digest")

    res_lp_good <- structure(list(
        answer = "HBE1 and HBG2 are loop hubs; partners are candidate genes, not established targets.",
        narrative = "HBE1 connects to distal anchors."
    ), class = c("seq_interpretation", "list"))
    attr(res_lp_good, "evidence") <- ev_lp
    attr(res_lp_good, "provenance") <- list(entry_point = "interpret,loopAnno", ok = TRUE)
    aud_good <- seq_evidence_status(res_lp_good, symbols = c("HBE1", "HBG2", "MALAT1"))
    expect_equal(attr(aud_good, "summary")$n_check_contradicted, 0L)
    expect_equal(attr(aud_good, "summary")$entity_grounding_rate, 1.0)

    res_lp_bad <- structure(list(
        answer = "This loop directly activates HBE1 and proves target regulation.",
        narrative = "ChIA-PET regulates HBG2."
    ), class = c("seq_interpretation", "list"))
    attr(res_lp_bad, "evidence") <- ev_lp
    attr(res_lp_bad, "provenance") <- list(entry_point = "interpret,loopAnno", ok = TRUE)
    aud_bad <- seq_evidence_status(res_lp_bad, symbols = c("HBE1", "HBG2"))
    expect_gt(attr(aud_bad, "summary")$n_check_contradicted, 0L)
    expect_gt(attr(aud_bad, "summary")$n_overclaim_warnings, 0L)

    ## 3. Offline cached record test (zero API key required)
    f <- system.file("extdata", "cached_interpret_record.rds", package = "epiSeeker")
    if (nzchar(f) && file.exists(f)) {
        rec <- readRDS(f)
        aud_cached <- seq_evidence_status(rec)
        expect_true(is.data.frame(aud_cached))
        expect_gte(attr(aud_cached, "summary")$n_observed, 1L)
        expect_equal(attr(aud_cached, "summary")$n_check_contradicted, 0L)
    }
})
