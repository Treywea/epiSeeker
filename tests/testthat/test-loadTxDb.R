test_that("loadTxDb returns a user-supplied TxDb without the default hg38 package", {
    txdb <- AnnotationDbi::loadDb(
        system.file("extdata", "hg19_knownGene_sample.sqlite",
                    package = "GenomicFeatures")
    )
    expect_identical(epiSeeker:::loadTxDb(txdb), txdb)
})

test_that("loadTxDb does not check for the default hg38 package when TxDb is supplied", {
    txdb <- AnnotationDbi::loadDb(
        system.file("extdata", "hg19_knownGene_sample.sqlite",
                    package = "GenomicFeatures")
    )
    testthat::local_mocked_bindings(
        check_installed = function(...) {
            stop("check_installed() must not be called for a user-supplied TxDb")
        },
        .package = "rlang"
    )
    expect_identical(epiSeeker:::loadTxDb(txdb), txdb)
})
