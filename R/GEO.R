########################################
##                                    ##
## data last update: Mar 03, 2015     ##
##                                    ##
########################################


#' Accessing species statistics collecting from GEO database
#'
#' @title getGEOspecies
#' @return data.frame
#' @author G Yu
#' @examples
#' getGEOspecies()
#' @export
getGEOspecies <- function() {
    gsminfo <- get_gsminfo()
    species <- gsminfo$organism
    res <- as.data.frame(table(species))
    return(res)
}

#' Get genome version statistics collecting from GEO ChIPseq data
#'
#' @title getGEOgenomeVersion
#' @return data.frame
#' @author G Yu
#' @examples
#' getGEOgenomeVersion()
#' @export
getGEOgenomeVersion <- function() {
    gsminfo <- get_gsminfo()
    gv <- gsminfo[, c(
        "organism",
        "genomeVersion"
    )]
    genomeVersion <- gv$genomeVersion
    res <- as.data.frame(table(genomeVersion))
    gv <- unique(gv)

    res <- merge(gv, res, by.x = "genomeVersion", by.y = "genomeVersion", all.y = TRUE)
    res <- res[, c("organism", "genomeVersion", "Freq")]
    return(res)
}

#' Get subset of GEO information by genome version keyword
#'
#' @title getGEOInfo
#' @param genome genome version
#' @param simplify simplify result or not
#' @return data.frame
#' @author G Yu
#' @examples
#' hg19 <- getGEOInfo(genome = "hg19", simplify = TRUE)
#' @export
getGEOInfo <- function(genome, simplify = TRUE) {
    gsminfo <- get_gsminfo()
    genomeVersion <- NULL ## to satisfy codetools
    res <- subset(gsminfo, subset = genomeVersion == genome)
    if (simplify) {
        res <- res[, c("series_id", "gsm", "organism", "title", "supplementary_file", "genomeVersion", "pubmed_id")]
    }
    return(res)
}

#' Download all BED files of a particular genome version
#'
#' @title downloadGEObedFiles
#' @param genome genome version
#' @param destDir destination folder
#' @return GEO files
#' @author G Yu
#' @examples
#' gse <- "GSE11431"
#' @export
downloadGEObedFiles <- function(genome, destDir = getwd()) {
    info <- getGEOInfo(genome)
    downloadGEO.internal(info, destDir)
}

#' Download BED supplementary files of a list of GSM accession numbers
#'
#' @title downloadGSMbedFiles
#' @param GSM GSM accession numbers
#' @param destDir destination folder
#' @return GEO data
#' @author G Yu
#' @examples
#' gsm <- "GSM288348"
#' @export
downloadGSMbedFiles <- function(GSM, destDir = getwd()) {
    gsminfo <- get_gsminfo()
    info <- gsminfo[gsminfo$gsm %in% GSM, ]
    downloadGEO.internal(info, destDir)
}

#' Rewrite the FTP urls of GEO supplementary files to HTTPS
#'
#' GEO does not serve the supplementary files of the archived samples via FTP
#' any more; the very same files are available over HTTPS.  `ftp://` URLs are
#' therefore rewritten to `https://` before downloading (issue #254).
#'
#' @param url character vector of remote URLs
#' @return character vector with `ftp://` replaced by `https://`
#' @noRd
#' @author G Yu
geoHttpsUrl <- function(url) {
    url <- as.character(url)
    sub("^ftp://", "https://", url)
}

#' @importFrom utils download.file
downloadGEO.internal <- function(info, destDir) {
    fnames <- geoHttpsUrl(info$supplementary_file)
    destfiles <- sub(".*\\/", paste(destDir, "/", sep = ""), fnames)
    names(destfiles) <- NULL

    for (i in seq_along(fnames)) {
        if (!file.exists(destfiles[i])) {
            tryCatch(
                download.file(fnames[i],
                    destfile = destfiles[i],
                    mode = "wb"
                ),
                error = function(e) message(
                    fnames[i], ": ", conditionMessage(e), ", skip"
                )
            )
        }
    }
}

#' @importFrom RSQLite dbConnect
#' @importFrom RSQLite dbGetQuery
prepareGSMInfo <- function() {
    if (requireNamespace("GEOmetadb", quietly = TRUE)) {
        getSQLiteFile <- eval(parse(text = "getSQLiteFile"))
        ## get the latest version of sql file
        is.dl <- tryCatch(getSQLiteFile(), error = function(e) NULL)
    }

    if (is.null(is.dl)) {
        url <- "http://starbuck1.s3.amazonaws.com/sradb/GEOmetadb.sqlite.gz"
        HEAD <- eval(parse(text = "httr::HEAD"))
        hh <- HEAD(url)
        size <- hh$headers[["content-length"]]
        cmd <- paste("wget -c", url)
        while (file.info("GEOmetadb.sqlite.gz")$size < size) {
            system2(cmd)
        }
        if (file.exists("GEOmetadb.sqlite") && file.exists("GEOmetadb.sqlite.gz")) {
            file.remove("GEOmetadb.sqlite")
        }
        system2("gunzip GEOmetadb.sqlite.gz")
    }

    GEOmetadbFile <- "GEOmetadb.sqlite"
    file.info(GEOmetadbFile)

    if (requireNamespace("RSQLite", quietly = TRUE)) {
        dbConnect <- eval(parse(text = "dbConnect"))
        dbGetQuery <- eval(parse(text = "dbGetQuery"))
        SQLite <- eval(parse(text = "SQLite"))
        con <- dbConnect(SQLite(), GEOmetadbFile)
        ## dbListTables(con)
    }

    if (requireNamespace("GEOquery", quietly = TRUE)) {
        getGEO <- eval(parse(text = "getGEO"))
        Meta <- eval(parse(text = "Meta"))

        ## get all GPL IDs
        ## download soft using gpl = getGEO("GPLXXX")
        ## using Meta(gpl) find the technology match sequencing
        ## get all gsm IDs
        ## parse it

        gpl <- dbGetQuery(con, "select gpl, technology from gpl")
        gpl <- gpl[gpl[, 2] == "high-throughput sequencing", 1]
        gpl <- gpl[!is.na(gpl)]
    }


    ## save the processedGSM vector that contain all the GSM that have been processed.
    ## next time when preparing GSMInfo, filter those have been processed before.
    processed_path <- if (file.exists("data-raw/processedGSM.rda")) {
        "data-raw/processedGSM.rda"
    } else if (file.exists("../data-raw/processedGSM.rda")) {
        "../data-raw/processedGSM.rda"
    } else {
        system.file("extdata/processedGSM.rda", package = "epiSeeker")
    }
    if (nzchar(processed_path) && file.exists(processed_path)) {
        load(processed_path)
        processedGSM <- get("processedGSM")
    } else {
        processedGSM <- character(0)
    }
    newGSM <- c()

    gpldir <- "GPL"
    if (!file.exists(gpldir)) {
        dir.create(gpldir)
    }

    for (gid in gpl) {
        gg <- tryCatch(getGEO(gid, destdir = gpldir), error = function(e) NULL)
        if (is.null(gg)) {
            next
        }
        gsm <- Meta(gg)$sample_id
        gsm <- gsm[!(gsm %in% processedGSM)]
        if (length(gsm) == 0) {
            next
        }
        newGSM <- c(newGSM, gsm)

        sf <- batchGetGSMsuppFile(gsm)
        if (!is.null(sf)) {
            save(sf, file = paste(gid, "_sf.rda", sep = ""))
        }
    }

    processedGSM <- c(processedGSM, newGSM)
    processedGSM <- unique(processedGSM)
    save(processedGSM, file = "../data-raw/processedGSM.rda", compress = "xz", compression_level = -9)


    sfiles <- list.files(pattern = "_sf.rda")
    res <- data.frame(gsm = NULL, remoteFile = NULL)
    for (ff in sfiles) {
        load(ff)
        if (!is.null(sf)) {
            res <- rbind(res, sf)
        }
    }
    colnames(res)[2] <- "supplementary_file"


    GSMInfo <- lapply(unique(as.character(res$gsm)), function(i) {
        dbGetQuery(con, paste("select gsm,series_id,gpl,organism_ch1,title,characteristics_ch1,source_name_ch1,extract_protocol_ch1,description,data_processing,submission_date ",
            "from gsm where gsm='", i, "'",
            sep = ""
        ))
    })

    GSMInfo <- do.call("rbind", GSMInfo)

    colnames(GSMInfo) <- sub("_ch1", "", colnames(GSMInfo))

    gsminfo <- merge(GSMInfo, res, by.x = "gsm", by.y = "gsm")

    tryCatch(utils::data("ucsc_release", package = "epiSeeker"))
    ucsc_release <- get("ucsc_release")

    genVer <- lapply(seq_len(nrow(gsminfo)), function(i) {
        getGenomicVersion(
            ucsc_release,
            gsminfo[i, "data_processing"],
            gsminfo[i, "organism"],
            gsminfo[i, "supplementary_file"]
        )
    })

    gsminfo$genomeVersion <- unlist(genVer)

    gse <- as.character(gsminfo$series_id)
    pubmed <- lapply(gse, function(i) {
        dbGetQuery(con, paste("select gse,pubmed_id ",
            "from gse where gse='", i, "'",
            sep = ""
        ))
    })
    pm <- do.call(rbind, pubmed)
    pm <- unique(pm)
    gsminfo <- merge(gsminfo, pm, by.x = "series_id", by.y = "gse", all.x = TRUE)

    ## remove non-ASCII characters
    for (i in seq_len(ncol(gsminfo))) {
        gsminfo[, i] <- iconv(gsminfo[, i], "latin1", "ASCII", sub = "")
    }
    ## omit bulky wet-lab/pipeline prose columns after genomeVersion inference
    keep_cols <- setdiff(colnames(gsminfo), c("extract_protocol", "data_processing"))
    gsminfo2 <- gsminfo[, keep_cols, drop = FALSE]
    rm(gsminfo)

    utils::data("gsminfo", package = "epiSeeker")
    gsminfo <- get("gsminfo")
    gsminfo2 <- gsminfo2[, colnames(gsminfo), drop = FALSE]
    gsminfo <- rbind(gsminfo, gsminfo2)
    gsminfo <- unique(gsminfo)

    save(gsminfo, file = "../data/gsminfo.rda", compress = "xz", compression_level = -9)
}


getGenomicVersion <- function(ucsc_release, data_processing, organism, supplementary_file) {
    data_processing <- as.character(data_processing)
    organism <- as.character(organism)
    supplementary_file <- as.character(supplementary_file)

    species <- NULL
    gs <- subset(ucsc_release, subset = species == organism)
    if (nrow(gs) == 0) {
        return(NA)
    }

    genMatch <- unlist(lapply(gs$ucsc_version, grep, data_processing))
    if (length(genMatch) == 0) {
        genMatch <- unlist(lapply(gs$ucsc_version, grep, supplementary_file))
        if (length(genMatch) == 0) {
            return(NA)
        }
    }

    genVer <- names(genMatch)
    if (length(genVer) > 1) {
        genVer <- genVer[1]
    }

    return(genVer)
}

## getGSE_ENCODE <- function() {
##     encode=readLines("http://www.ncbi.nlm.nih.gov/geo/info/ENCODE.html")
##     encode.chipseq <- encode[grep("ChIP-Seq", encode)]
##     ## require(gsubfn)
##     ## gse <- sapply(encode.chipseq, function(i) {
##     ##     res <- strapply(i, "(GSE\\d+)")
##     ##     unique(unlist(res))
##     ## })
##     gse <- sapply(encode.chipseq, gsub, pattern='.*(GSE\\d+).*', replacement='\\1')
##     names(gse) <- NULL
##     return(gse)
## }

## GSE2GSM <- function(GSE) {
##     info <- getGEO(GSE, GSEMatrix=FALSE)
##     metaInfo <- Meta(info)
##     gsm <- metaInfo$sample_id
##     return(gsm)
## }

#' @importFrom parallel mclapply
#' @importFrom parallel detectCores
batchGetGSMsuppFile <- function(gsm) {
    suppfiles <- mclapply(seq_along(gsm), function(i) {
        message("processing ", gsm[i], "\t", i, " of ", length(gsm), "\n")
        tryCatch(getGSMsuppFile(gsm[i]), error = function(e) NULL)
    }, mc.cores = detectCores())

    suppfiles <- suppfiles[!unlist(lapply(suppfiles, is.null))]

    sf <- do.call("rbind", suppfiles)
    return(sf)
}

getGSMsuppFile <- function(GSM) {
    if (requireNamespace("GEOquery", quietly = TRUE)) {
        getGEO <- eval(parse(text = "getGEO"))
        Meta <- eval(parse(text = "Meta"))
    }


    destdir <- "geo_soft"
    if (!file.exists(destdir)) {
        dir.create(destdir)
    }
    info <- getGEO(GSM, GSEMatrix = FALSE, destdir = destdir)
    ## http://www.ncbi.nlm.nih.gov/geo/info/soft2.html
    metaInfo <- Meta(info)

    ## suppmentary file names
    fnames <- unlist(metaInfo[grep("supplementary", names(metaInfo))])
    names(fnames) <- NULL
    i <- c(grep("bed.gz", fnames), grep("Peak.gz", fnames), grep("bedGraph.gz", fnames))

    if (length(i) == 0) {
        message("No bed files found")
        return(NULL)
    }
    fnames <- fnames[i]
    res <- data.frame(gsm = GSM, remoteFile = fnames)
    return(res)
}

get_gsminfo <- function() {
    tryCatch(utils::data("gsminfo", package = "epiSeeker"))
    gsminfo <- get("gsminfo")
    return(gsminfo)
}
