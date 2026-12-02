test_that("loadTxDb returns a user-supplied TxDb without the default hg38 package", {
    txdb <- AnnotationDbi::loadDb(
        system.file("extdata", "hg19_knownGene_sample.sqlite",
                    package = "GenomicFeatures")
    )
    expect_identical(epiSeeker:::loadTxDb(txdb), txdb)
})
