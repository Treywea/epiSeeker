# epiSeeker: Multi-Scale Epigenomic Annotation, Context Verification, and Visualization

`epiSeeker` provides a unified **three-coordinate × four-resolution** framework in R/Bioconductor for annotating, calibrating, comparing, visualizing, and auditably interpreting multi-omics epigenomic datasets while intercepting silent analytical errors.

## Unified Coordinate & Resolution Architecture

| Coordinate Group | Core S4 / Result Classes | Supported Resolutions & Upstream Inputs | Built-in Context Verifiers & Statistical Controls |
| :--- | :--- | :--- | :--- |
| **Intervals** (`range`) | `csAnno`, `csAnnoList`, `peakOverlapResult` | Bulk ChIP/ATAC/CUT&Tag, DMRs (`readDMR`: DSS, methylKit, dmrseq), scATAC (`readFragments`, `fragmentsToGroups`, `peaksToGroups`), Spatial chromatin/multi-omics (`readSpotPositions`, `annotateGroups`) | `annoSource()`, `annoChecks()` (genome-build out-of-bounds & dropped-contig checks), `seqAssayQC()`, 50-stratum width-stratified CMH `enrichPeakOverlap(method = "fisher")` |
| **Single Bases** (`point`) | `bmData` | Bulk WGBS/oxBS (`makeBmDataFromData`), PacBio Fiber-seq (`ft extract`) & ONT/PacBio `modkit` (`readModCalls`, `readBedMethyl`, `summarizeModCalls`) | `modCooccurrence(adjust = "read")`, distance- & exclusion-matched empirical null `modControlPairs()` + `modCooccurrenceTable()` |
| **3D Chromatin Pairs** (`pair`) | `loopAnno` (`GInteractions`) | Hi-C, ChIA-PET, HiChIP, Micro-C (`readLoops`, `annotateLoops`, `linkPeaksToGenes(count_bystanders = TRUE)`) | Chromosome-, degree-, and span-matched active-anchor rewiring control `rewireLoops()` + `plotLoopRegion()` locus browser |

## Traceable & Offline-Auditable AI Interpretation (`clusterProfiler` Ecosystem)

`epiSeeker` implements S4 methods on the shared `clusterProfiler::interpret()` generic across `csAnno`, `GRanges`, `csAnnoList`, `bmData`, and `loopAnno`:

- **Data Governance by Design**: Only compact S4 statistical digests (`1 R call = 1 structured API request per S4 digest`) are serialized; raw `BED`/`BAM`/`CRAM` coordinates never leave local R memory, and local OpenAI-compatible endpoints are supported via `OPENAI_BASE_URL`.
- **Zero-API Offline Deterministic Audit (`seq_evidence_status()`)**: Every cited gene/entity and narrative statement can be audited offline (`OPENAI_API_KEY = ""`) into `directly_grounded`, `candidate_link_only` (guarding against causal over-interpretation of 3D loop partners), `check_contradicted`, or `hypothesis_or_unlinked`:

```r
library(epiSeeker)
rec <- readRDS(system.file("extdata", "cached_interpret_record.rds", package = "epiSeeker"))
prov <- clusterProfiler::provenance(rec)
audit <- seq_evidence_status(rec)
head(audit)
attr(audit, "statement_audit")[, c("tier", "overclaim_warning", "statement")]
```

## Authors

Guangchuang Yu and contributors  
School of Basic Medical Sciences, Southern Medical University  
<https://yulab-smu.top>

## Installation

Install the released version from Bioconductor:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("epiSeeker")
```

Or install the development version from GitHub:

```r
remotes::install_github("YuLab-SMU/epiSeeker")
```

## Contributing

We welcome contributions! By participating in this project you agree to abide by the terms outlined in the [Contributor Code of Conduct](CONDUCT.md).
