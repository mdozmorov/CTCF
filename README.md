
<!-- README.md is generated from README.Rmd. Please edit that file -->

# CTCF

[![Lifecycle:
stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![R-CMD-check-bioc](https://github.com/mdozmorov/CTCF/actions/workflows/check-bioc.yml/badge.svg)](https://github.com/mdozmorov/CTCF/actions/workflows/check-bioc.yml)
[![DOI](https://img.shields.io/badge/DOI-10.1093%2Fbioadv%2Fvbac097-blue.svg)](https://doi.org/10.1093/bioadv/vbac097)

[CTCF](https://bioconductor.org/packages/CTCF) is a Bioconductor data
package with genomic coordinates of CTCF binding sites in human (hg18,
hg19, hg38, [T2T](https://github.com/marbl/CHM13)) and mouse (mm8, mm9,
mm10,
[mm39](https://genomeref.blogspot.com/2020/07/grcm39-new-mouse-reference-genome.html))
genome assemblies. The 51 GRanges objects are available via
AnnotationHub and [Zenodo](https://doi.org/10.5281/zenodo.25668647), and
include:

- **Predicted CTCF sites with strand orientation**, detected by
  [FIMO](https://meme-suite.org/meme/doc/fimo.html) using position
  weight matrices (PWMs) from six databases. Include motif name, score,
  p-value, q-value, and the motif sequence.
- **CTCF-bound cis-regulatory elements** from [ENCODE
  SCREEN](https://screen.encodeproject.org/), experimentally defined,
  without orientation.
- **Predicted CTCF sites from
  [CTCFBSDB](https://insulatordb.uthsc.edu/)**, without orientation.

See the [package website](https://dozmorovlab.github.io/CTCF/) for
documentation and [Caveats](#caveats) for known issues.

<div class="pkgdown-hide">

## Table of contents

- [Quick start](#quick-start)
- [Download from Zenodo](#download-from-zenodo)
- [Installation instructions](#installation-instructions)
- [Example](#example)
- [liftOver of CTCF coordinates](#liftover-of-ctcf-coordinates)
- [CTCF Position Weight Matrices](#ctcf-position-weight-matrices)
- [CTCF predicted and experimental
  data](#ctcf-predicted-and-experimental-data)
- [All GRanges objects included in the
  package](#all-granges-objects-included-in-the-package)
- [CTCF resources](#ctcf-resources)
- [Citation](#citation)
- [Code of Conduct](#code-of-conduct)
- [Caveats](#caveats)

</div>

## Quick start

``` r
library(AnnotationHub)
library(GenomicRanges)
ah <- AnnotationHub()
# CTCF sites in hg38 detected using the JASPAR MA0139.1 matrix
CTCF_hg38 <- ah[["AH104729"]]
# Keep high-confidence sites
CTCF_hg38 <- CTCF_hg38[CTCF_hg38$pvalue < 1e-6]
```

Recommended objects, named as `<assembly>.<Database>`:

| Genome | CTCF sites, JASPAR MA0139.1  | ENCODE SCREEN                          |
|:-------|:-----------------------------|:---------------------------------------|
| hg38   | `hg38.MA0139.1` (“AH104729”) | `hg38.SCREEN.GRCh38_CTCF` (“AH104730”) |
| T2T    | `T2T.MA0139.1` (“AH104721”)  |                                        |
| mm10   | `mm10.MA0139.1` (“AH104755”) | `mm10.SCREEN.mm10_CTCF` (“AH104756”)   |
| mm39   | `mm39.MA0139.1` (“AH104747”) |                                        |

## Download from Zenodo

All objects can also be downloaded from Zenodo,
[doi:10.5281/zenodo.25668647](https://doi.org/10.5281/zenodo.25668647),
without AnnotationHub. Direct links are in the [table of all
objects](#all-granges-objects-included-in-the-package) and in the
`Zenodo_URL` column of
[metadata.csv](https://github.com/mdozmorov/CTCF/blob/master/inst/extdata/metadata.csv).

``` r
library(GenomicRanges)
options(timeout = 3600) # Large files may take longer than the default 60 seconds
url <- "https://zenodo.org/records/25668647/files/hg38.MA0139.1.RData"
rdata_file <- file.path(tempdir(), basename(url))
download.file(url, rdata_file, mode = "wb")
CTCF_hg38 <- get(load(rdata_file))
```

For the T2T and SCREEN data, download the corrected objects,
`*.corrected.RData`, see [Caveats](#caveats).

## Installation instructions

[Install](https://bioconductor.org/install/) the latest release of R and
Bioconductor, then install the required packages:

``` r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("AnnotationHub", "GenomicRanges", "GenomeInfoDb", "rtracklayer"))
# Optional, documentation of the CTCF objects
BiocManager::install("CTCF")
```

## Example

``` r
suppressMessages(library(AnnotationHub))
ah <- AnnotationHub()
query_data <- subset(ah, preparerclass == "CTCF")
# Explore the AnnotationHub object
query_data
#> AnnotationHub with 51 records
#> # snapshotDate(): 2026-04-23
#> # $dataprovider: JASPAR 2022, CTCFBSDB 2.0, SwissRegulon, Jolma 2013, HOCOMO...
#> # $species: Homo sapiens, Mus musculus
#> # $rdataclass: GRanges
#> # additional mcols(): taxonomyid, genome, description,
#> #   coordinate_1_based, maintainer, rdatadateadded, preparerclass, tags,
#> #   rdatapath, sourceurl, sourcetype 
#> # retrieve records with, e.g., 'object[["AH104716"]]' 
#> 
#>              title                                                 
#>   AH104716 | T2T.CIS_BP_2.00_Homo_sapiens.RData                    
#>   AH104717 | T2T.CTCFBSDB_PWM.RData                                
#>   AH104718 | T2T.HOCOMOCOv11_core_HUMAN_mono_meme_format.RData     
#>   AH104719 | T2T.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData
#>   AH104720 | T2T.Jolma2013.RData                                   
#>   ...        ...                                                   
#>   AH104762 | mm9.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData
#>   AH104763 | mm9.Jolma2013.RData                                   
#>   AH104764 | mm9.MA0139.1.RData                                    
#>   AH104765 | mm9.SwissRegulon_human_and_mouse.RData                
#>   AH104766 | mm8.CTCFBSDB.CTCF_predicted_mouse.RData
# Get the list of data providers
table(query_data$dataprovider)
#> 
#>           CIS-BP     CTCFBSDB 2.0 ENCODE SCREEN v3     HOCOMOCO v11 
#>                6               12                2                6 
#>      JASPAR 2022       Jolma 2013     SwissRegulon 
#>               13                6                6
```

We can find CTCF sites identified using JASPAR 2022 database in hg38
human genome

``` r
subset(query_data, species == "Homo sapiens" & 
                   genome == "hg38" & 
                   dataprovider == "JASPAR 2022")
#> AnnotationHub with 2 records
#> # snapshotDate(): 2026-04-23
#> # $dataprovider: JASPAR 2022
#> # $species: Homo sapiens
#> # $rdataclass: GRanges
#> # additional mcols(): taxonomyid, genome, description,
#> #   coordinate_1_based, maintainer, rdatadateadded, preparerclass, tags,
#> #   rdatapath, sourceurl, sourcetype 
#> # retrieve records with, e.g., 'object[["AH104727"]]' 
#> 
#>              title                                                  
#>   AH104727 | hg38.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData
#>   AH104729 | hg38.MA0139.1.RData
# Same for mm10 mouse genome
# subset(query_data, species == "Mus musculus" & genome == "mm10" & dataprovider == "JASPAR 2022")
```

The `hg38.JASPAR2022_CORE_vertebrates_non_redundant_v2` object contains
CTCF sites detected using [all three CTCF
PWMs](https://jaspar.elixir.no/search?q=CTCF&collection=all&tax_group=all&tax_id=9606&type=all&class=all&family=all&version=all).
To retrieve, we’ll use:

``` r
# hg38.JASPAR2022_CORE_vertebrates_non_redundant_v2
CTCF_hg38_all <- query_data[["AH104727"]]
#> loading from cache
#> require("GenomicRanges")
#> Warning: package 'S4Vectors' was built under R version 4.6.1
CTCF_hg38_all
#> GRanges object with 3093041 ranges and 5 metadata columns:
#>             seqnames            ranges strand |                   name
#>                <Rle>         <IRanges>  <Rle> |            <character>
#>         [1]     chr1       11212-11246      + | JASPAR2022_CORE_vert..
#>         [2]     chr1       11399-11432      + | JASPAR2022_CORE_vert..
#>         [3]     chr1       11414-11432      + | JASPAR2022_CORE_vert..
#>         [4]     chr1       12373-12406      + | JASPAR2022_CORE_vert..
#>         [5]     chr1       13507-13541      + | JASPAR2022_CORE_vert..
#>         ...      ...               ...    ... .                    ...
#>   [3093037]     chrY 57215115-57215148      - | JASPAR2022_CORE_vert..
#>   [3093038]     chrY 57215146-57215164      - | JASPAR2022_CORE_vert..
#>   [3093039]     chrY 57215146-57215179      - | JASPAR2022_CORE_vert..
#>   [3093040]     chrY 57215332-57215366      - | JASPAR2022_CORE_vert..
#>   [3093041]     chrY 57216319-57216352      - | JASPAR2022_CORE_vert..
#>                 score    pvalue    qvalue               sequence
#>             <numeric> <numeric> <numeric>            <character>
#>         [1]   7.77064  5.25e-05     0.459 gtgctgtgccagggcgcccc..
#>         [2]  18.48780  2.54e-07     0.118 cagcacgcccacctgctggc..
#>         [3]   9.11475  5.65e-05     0.555    ctggcagctggggacactg
#>         [4]   9.21951  5.25e-05     0.421 CAGCAGGTCTGGCTTTGGCC..
#>         [5]   9.71560  2.24e-05     0.397 GTGCCCTTCCTTTGCTCTGC..
#>         ...       ...       ...       ...                    ...
#>   [3093037]   8.06504  9.11e-05     0.614 CTGCTGGGCCCTCTTGCTCC..
#>   [3093038]   9.11475  5.65e-05     0.726    CTGGCAGCTGGGGACACTG
#>   [3093039]  17.91870  3.72e-07     0.246 CAGCACGCCCGCCTGCTGGC..
#>   [3093040]   7.77064  5.25e-05     0.584 GTGCTGTGCCAGGGCGCCCC..
#>   [3093041]   8.63415  6.96e-05     0.595 CTGCATTTGCGTTCCGACGC..
#>   -------
#>   seqinfo: 24 sequences from hg38 genome
```

The `hg38.MA0139.1` object contains CTCF sites detected using the most
popular [MA0139.1](https://jaspar.elixir.no/matrix/MA0139.1/) CTCF PWM.
To retrieve:

``` r
# hg38.MA0139.1
CTCF_hg38 <- query_data[["AH104729"]]
#> loading from cache
CTCF_hg38
#> GRanges object with 887980 ranges and 5 metadata columns:
#>            seqnames            ranges strand |        name     score    pvalue
#>               <Rle>         <IRanges>  <Rle> | <character> <numeric> <numeric>
#>        [1]     chr1       11414-11432      + |    MA0139.1   9.11475  5.65e-05
#>        [2]     chr1       14316-14334      + |    MA0139.1   7.83607  9.71e-05
#>        [3]     chr1       15439-15457      + |    MA0139.1   8.00000  9.08e-05
#>        [4]     chr1       16603-16621      + |    MA0139.1   8.04918  8.89e-05
#>        [5]     chr1       16651-16669      + |    MA0139.1  11.42620  1.97e-05
#>        ...      ...               ...    ... .         ...       ...       ...
#>   [887976]     chrY 57209918-57209936      - |    MA0139.1  11.42620  1.97e-05
#>   [887977]     chrY 57209966-57209984      - |    MA0139.1   8.04918  8.89e-05
#>   [887978]     chrY 57211133-57211151      - |    MA0139.1   8.00000  9.08e-05
#>   [887979]     chrY 57212256-57212274      - |    MA0139.1   7.83607  9.71e-05
#>   [887980]     chrY 57215146-57215164      - |    MA0139.1   9.11475  5.65e-05
#>               qvalue            sequence
#>            <numeric>         <character>
#>        [1]     0.555 ctggcagctggggacactg
#>        [2]     0.601 GGACCAACAGGGGCAGGAG
#>        [3]     0.599 TAGCCTCCAGAGGCCTCAG
#>        [4]     0.597 CCACCTGAAGGAGACGCGC
#>        [5]     0.504 TGGCCTACAGGGGCCGCGG
#>        ...       ...                 ...
#>   [887976]     0.648 TGGCCTACAGGGGCCGCGG
#>   [887977]     0.770 CCACCTGAAGGAGACGCGC
#>   [887978]     0.770 TAGCCTCCAGAGGCCTCAG
#>   [887979]     0.770 GGACCAACAGGGGCAGGAG
#>   [887980]     0.726 CTGGCAGCTGGGGACACTG
#>   -------
#>   seqinfo: 24 sequences from hg38 genome
```

It is always advisable to sort GRanges objects and keep standard
chromosomes:

``` r
suppressMessages(library(GenomeInfoDb)) # for keepStandardChromosomes()
CTCF_hg38_all <- sort(keepStandardChromosomes(CTCF_hg38_all))
CTCF_hg38 <- sort(keepStandardChromosomes(CTCF_hg38))
```

Save the data in a BED file, if needed. `rtracklayer::export()` converts
1-based GRanges coordinates to the 0-based starts required by the BED
format.

``` r
rtracklayer::export(CTCF_hg38_all, "CTCF_hg38_all.bed")
rtracklayer::export(CTCF_hg38, "CTCF_hg38.bed")
```

Create an [IGV](https://igv.org/doc/desktop/) XML session file out of
the saved BED files using the
*[tracktables](https://bioconductor.org/packages/3.23/tracktables)*
package. See `vignette("tracktables", package = "tracktables")` for more
details.

``` r
library(tracktables) # BiocManager::install("tracktables")
# Sample sheet metadata
SampleSheet <- data.frame(SampleName = c("CTCF all", "CTCF MA0139.1"),
                          Description = c("All CTCF matrices from JASPAR2022",
                                          "MA0139.1 CTCF matrix from JASPAR2022"))
# File sheet linking files with sample names
FileSheet <- data.frame(SampleName = c("CTCF all", "CTCF MA0139.1"),
                        bigwig = c(NA, NA),
                        interval = c("CTCF_hg38_all.bed", "CTCF_hg38.bed"),
                        bam = c(NA, NA))
# Creating an IGV session XML file
MakeIGVSession(SampleSheet, FileSheet, 
               igvdirectory = getwd(), "CTCF_from_JASPAR2022", "hg38")
```

Note that the [FIMO](https://meme-suite.org/meme/doc/fimo.html) tool
detects CTCF binding sites using the 1e-4 p-value threshold by default
(the more significant p-value corresponds to the more confidently
detected CTCF motif). We found that this threshold may be too
permissive. Using the [ENCODE SCREEN](https://screen.encodeproject.org/)
database as ground truth, we found 1e-6 as the optimal threshold
providing approximately 80% true positive rate. However, less
significant CTCF motifs may be cell type-specific or have weaker CTCF
binding and therefore be missed by conventional peak callers. If cell
type-specific CTCF binding is of interest, we recommend exploring less
significant CTCF sites.

<img src="man/figures/Figure_human_pvalues_threshold.png" alt="" width="100%" />

To filter the GRanges object and keep high-confidence CTCF sites, use:

``` r
# Check length before filtering
print(paste("Number of CTCF motifs at the default 1e-4 threshold:", length(CTCF_hg38)))
#> [1] "Number of CTCF motifs at the default 1e-4 threshold: 887980"
# Filter and check length after filtering
CTCF_hg38_filtered <- CTCF_hg38[CTCF_hg38$pvalue < 1e-6]
print(paste("Number of CTCF motifs at the 1e-6 threshold:", length(CTCF_hg38_filtered)))
#> [1] "Number of CTCF motifs at the 1e-6 threshold: 21671"
# Similarly, filter
CTCF_hg38_all_filtered <- CTCF_hg38_all[CTCF_hg38_all$pvalue < 1e-6]
```

Given some databases provide multiple CTCF PWMs, one CTCF site may be
detected multiple times resulting in overlapping CTCF sites. For
example, about 27% of CTCF sites in the `CTCF_hg38_all_filtered` object,
detected by three matrices, overlap another site:

``` r
# Proportion of overlapping entries
mean(countOverlaps(CTCF_hg38_all_filtered, CTCF_hg38_all_filtered) > 1)
#> [1] 0.265171
```

The proportion of overlapping CTCF sites in the `CTCF_hg38_filtered`
object containing CTCF sites detected by the
[MA0139.1](https://jaspar.elixir.no/matrix/MA0139.1/) matrix is less
than 0.1%:

``` r
mean(countOverlaps(CTCF_hg38_filtered, CTCF_hg38_filtered) > 1)
#> [1] 0.0004614462
```

Reducing them (merging overlapping CTCF sites), combined with 1E-6
cutoff filtering, yields the number of CTCF sites comparable to
previously reported.

``` r
print(paste("Number of CTCF_hg38 motifs at the 1e-6 threshold AND reduced:", length(reduce(CTCF_hg38_filtered))))
#> [1] "Number of CTCF_hg38 motifs at the 1e-6 threshold AND reduced: 21652"
print(paste("Number of CTCF_hg38_all motifs at the 1e-6 threshold AND reduced:", length(reduce(CTCF_hg38_all_filtered))))
#> [1] "Number of CTCF_hg38_all motifs at the 1e-6 threshold AND reduced: 63572"
```

However, regulatory elements with CTCF proteins co-occupying
adjacent/overlapping CTCF binding motifs were shown to be functionally
and structurally different from those with single CTCF motifs. We
provide non-reduced CTCF data and advise considering overlap of CTCF
sites depending on the study’s goal.

## liftOver of CTCF coordinates

As genome assemblies for model organisms continue to improve, CTCF sites
for previous genome assemblies become obsolete. Typically, the actual
genome sequence changes little, leading to changes in genomic
coordinates. The [liftOver](https://genome.ucsc.edu/cgi-bin/hgLiftOver)
method allows for conversion of genomic coordinates between genome
assemblies.

Some carefully curated CTCF sites are available only for older genome
assemblies. Examples include the data from
[CTCFBSDB](https://insulatordb.uthsc.edu/), available for hg18 and mm8
genome assemblies.

To investigate whether liftOver of CTCF sites from older genome
assemblies is a viable option, we tested for overlap between CTCF sites
directly detected in specific genome assemblies with those lifted over.
We detected CTCF sites using the
[MA0139.1](https://jaspar.elixir.no/matrix/MA0139.1/) PWM from JASPAR
2022 database in hg18, hg19, hg38, and T2T genome assemblies and
converted their genomic coordinates using the corresponding liftOver
chains
([download_liftOver.sh](https://github.com/dozmorovlab/CTCF.dev/blob/main/scripts/download_liftOver.sh)
and
[convert_liftOver.sh](https://github.com/dozmorovlab/CTCF.dev/blob/main/scripts/convert_liftOver.sh)
scripts). We observed high Jaccard overlap among CTCF sites detected in
the original genome assemblies or lifted over.

**Jaccard overlaps among CTCF binding sites detected in the original and
liftOver human genome assemblies.** CTCF sites were detected using
JASPAR 2022 MA0139.1 PWM. The correlogram was clustered using Euclidean
distance and Ward.D clustering. White-red gradient indicates low-to-high
Jaccard overlaps. Jaccard values are shown in the corresponding cells.

<img src="man/figures/Figure_liftOverJaccard.png" alt="" width="100%" />

Our results suggest that liftOver is a viable alternative to obtain CTCF
genomic annotations for different genome assemblies. We provide
[CTCFBSDB](https://insulatordb.uthsc.edu/) data converted to hg19 and
hg38 (human), mm9 and mm10 (mouse) genome assemblies.

## CTCF Position Weight Matrices

**CTCF PWM information.** “Motif” - individual motif IDs or the total
number of motifs per database; “Length” - motif length or the range of
lengths; “URL” - direct links to motif pages. Jaspar, Hocomoco, Jolma
2013 PWMs were downloaded from the [MEME
database](https://meme-suite.org/meme/doc/download.html).

| Motif | Length (bp) | URL |
|:---|:---|:---|
| Jaspar2022 |  |  |
| MA0139.1 | 19 | <https://jaspar2022.genereg.net/matrix/MA0139.1> |
| MA1929.1 | 34 | <https://jaspar2022.genereg.net/matrix/MA1929.1> |
| MA1930.1 | 35 | <https://jaspar2022.genereg.net/matrix/MA1930.1> |
| HOCOMOCO v11 |  |  |
| CTCF_HUMAN.H11MO.0.A | 19 | <https://hocomoco14.autosome.org/downloads_v11> |
| CTCF_MOUSE.H11MO.0.A | 20 | <https://hocomoco14.autosome.org/downloads_v11> |
| SwissRegulon |  |  |
| CTCF.p2 | 20 | <https://swissregulon.unibas.ch/wm/?wm=CTCF.p2&org=hg18> |
| Jolma 2013 |  |  |
| CTCF_full | 17 | <https://footprintdb.eead.csic.es/index.php?db=HumanTF:1.0&motif=CTCF_full> |
| CTCFBSDB |  |  |
| EMBL_M1, EMBL_M2, MIT_LM2, MIT_LM7, MIT_LM23, REN_20 | 9-20 | <https://insulatordb.uthsc.edu/download/CTCFBSDB_PWM.mat> |
| CIS-BP |  |  |
| 83 CTCF (Homo sapiens) C2H2 ZF | 11-21 | <https://cisbp.ccbr.utoronto.ca/> |
| 2 Ctcf (Mus musculus) C2H2 ZF | 15, 20 | <https://cisbp.ccbr.utoronto.ca/> |

**CTCF motif logos.** PWMs from (A) MEME, (B) CTCFBSDB, (C) CIS-BP
human, and (D) CIS-BP mouse databases. Clustering and alignment of
motifs was performed using the
*[motifStack](https://bioconductor.org/packages/3.23/motifStack)* R
package.

<img src="man/figures/Supplementary_Figure_1.png" alt="" width="100%" />

See
[inst/scripts/make-data.R](https://github.com/mdozmorov/CTCF/blob/master/inst/scripts/make-data.R)
how the CTCF GRanges objects were created.

## CTCF predicted and experimental data

**Predefined CTCF binding data.** “Database” - source of data;
“Number” - number of binding sites; “Assembly” - genome assembly;
“URL” - direct link to data download.

| Database | Number | Assembly | URL |
|:---|---:|:---|:---|
| CTCFBSDB 2.0 | NA |  |  |
| Predicted human CTCF binding sites | 13401 | hg18 | <https://insulatordb.uthsc.edu/download/allcomp.txt.gz> |
| Predicted mouse CTCF binding sites | 5504 | mm8 | <https://insulatordb.uthsc.edu/download/allcomp.txt.gz> |
| SCREEN ENCODE | NA |  |  |
| Human CTCF-bound cCREs | 450641 | hg38 | <https://downloads.wenglab.org/cCREs/GRCh38-CTCF.bed> |
| Mouse CTCF-bound cCREs | 82777 | mm10 | <https://downloads.wenglab.org/cCREs/mm10-CTCF.bed> |

## All GRanges objects included in the package

**Summary of CTCF binding data provided in the package.** CTCF sites for
each genome assembly and PWM combination were detected using FIMO.
“ID” - object names formatted as `<assembly>.<database name>`, linked to
the original objects on Zenodo; “AnnotationHub ID” - ID to retrieve the
object; “Genome” - genome assembly, T2T - telomere to telomere
(GCA_009914755.4) genome assembly; “All (p-value threshold Xe-Y)” - the
total number of CTCF binding sites in the corresponding BED file at the
Xe-Y threshold; “Non-overlapping (p-value threshold Xe-Y)” - number of
non-overlapping CTCF binding sites (overlapping regions are merged) at
the Xe-Y threshold.

| AnnotationHub ID | ID | Description | Genome | Species | Taxonomy | Data provider | All (p-value threshold 1e-4) | Non-overlapping (p-value threshold 1e-4) | All (p-value threshold 1e-6) | Non-overlapping (p-value threshold 1e-6) |
|:---|:---|:---|:---|:---|---:|:---|:---|:---|:---|:---|
| AH104716 | [T2T.CIS_BP_2.00_Homo_sapiens.RData](https://zenodo.org/records/25668647/files/T2T.CIS_BP_2.00_Homo_sapiens.RData) | T2T CTCF motifs detected using human PWM matrices from <https://cisbp.ccbr.utoronto.ca/>, by FIMO | T2T | Homo sapiens | 9606 | CIS-BP | 85,004,288 | 11,610,275 | 1,642,859 | 308,511 |
| AH104717 | [T2T.CTCFBSDB_PWM.RData](https://zenodo.org/records/25668647/files/T2T.CTCFBSDB_PWM.RData) | T2T CTCF motifs detected using PWM matrices from <https://insulatordb.uthsc.edu/>, by FIMO | T2T | Homo sapiens | 9606 | CTCFBSDB 2.0 | 5,385,530 | 3,452,150 | 98,088 | 61,030 |
| AH104718 | [T2T.HOCOMOCOv11_core_HUMAN_mono_meme_format.RData](https://zenodo.org/records/25668647/files/T2T.HOCOMOCOv11_core_HUMAN_mono_meme_format.RData) | T2T CTCF motifs detected using human PWM matrices from <https://hocomoco11.autosome.org/>, by FIMO | T2T | Homo sapiens | 9606 | HOCOMOCO v11 | 927,477 | 909,247 | 21,491 | 21,450 |
| AH104719 | [T2T.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData](https://zenodo.org/records/25668647/files/T2T.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData) | T2T CTCF motifs detected using human PWM matrices from <https://jaspar.elixir.no/>, by FIMO | T2T | Homo sapiens | 9606 | JASPAR 2022 | 3,196,774 | 2,538,458 | 75,126 | 64,767 |
| AH104720 | [T2T.Jolma2013.RData](https://zenodo.org/records/25668647/files/T2T.Jolma2013.RData) | T2T CTCF motifs detected using PWM matrices from <https://doi.org/10.1016/j.cell.2012.12.009>, by FIMO | T2T | Homo sapiens | 9606 | Jolma 2013 | 342,765 | 341,669 | 6,857 | 6,857 |
| AH104721 | [T2T.MA0139.1.RData](https://zenodo.org/records/25668647/files/T2T.MA0139.1.RData) | T2T CTCF motifs detected using MA0139.1 PWM matrix from <https://jaspar.elixir.no/>, by FIMO | T2T | Homo sapiens | 9606 | JASPAR 2022 | 916,829 | 905,231 | 22,149 | 22,131 |
| AH104722 | [T2T.SwissRegulon_human_and_mouse.RData](https://zenodo.org/records/25668647/files/T2T.SwissRegulon_human_and_mouse.RData) | T2T CTCF motifs detected using PWM matrices from <https://swissregulon.unibas.ch/sr/>, by FIMO | T2T | Homo sapiens | 9606 | SwissRegulon | 1,106,234 | 1,094,142 | 23,050 | 23,006 |
| AH104723 | [hg38.CIS_BP_2.00_Homo_sapiens.RData](https://zenodo.org/records/25668647/files/hg38.CIS_BP_2.00_Homo_sapiens.RData) | hg38 CTCF motifs detected using human PWM matrices from <https://cisbp.ccbr.utoronto.ca/>, by FIMO | hg38 | Homo sapiens | 9606 | CIS-BP | 82,804,664 | 11,502,445 | 1,612,042 | 303,446 |
| AH104724 | [hg38.CTCFBSDB.CTCF_predicted_human.RData](https://zenodo.org/records/25668647/files/hg38.CTCFBSDB.CTCF_predicted_human.RData) | hg38 CTCF predicted motifs from <https://insulatordb.uthsc.edu/> | hg38 | Homo sapiens | 9606 | CTCFBSDB 2.0 | 13,357 | 13,278 | \- | \- |
| AH104725 | [hg38.CTCFBSDB_PWM.RData](https://zenodo.org/records/25668647/files/hg38.CTCFBSDB_PWM.RData) | hg38 CTCF motifs detected using PWM matrices from <https://insulatordb.uthsc.edu/>, by FIMO | hg38 | Homo sapiens | 9606 | CTCFBSDB 2.0 | 5,212,674 | 3,343,301 | 97,491 | 60,648 |
| AH104726 | [hg38.HOCOMOCOv11_core_HUMAN_mono_meme_format.RData](https://zenodo.org/records/25668647/files/hg38.HOCOMOCOv11_core_HUMAN_mono_meme_format.RData) | hg38 CTCF motifs detected using human PWM matrices from <https://hocomoco11.autosome.org/>, by FIMO | hg38 | Homo sapiens | 9606 | HOCOMOCO v11 | 891,816 | 875,038 | 21,020 | 20,975 |
| AH104727 | [hg38.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData](https://zenodo.org/records/25668647/files/hg38.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData) | hg38 CTCF motifs detected using human PWM matrices from <https://jaspar.elixir.no/>, by FIMO | hg38 | Homo sapiens | 9606 | JASPAR 2022 | 3,093,041 | 2,456,234 | 73,545 | 63,572 |
| AH104728 | [hg38.Jolma2013.RData](https://zenodo.org/records/25668647/files/hg38.Jolma2013.RData) | hg38 CTCF motifs detected using PWM matrices from <https://doi.org/10.1016/j.cell.2012.12.009>, by FIMO | hg38 | Homo sapiens | 9606 | Jolma 2013 | 330,892 | 329,834 | 6,823 | 6,823 |
| AH104729 | [hg38.MA0139.1.RData](https://zenodo.org/records/25668647/files/hg38.MA0139.1.RData) | hg38 CTCF motifs detected using MA0139.1 PWM matrix from <https://jaspar.elixir.no/>, by FIMO | hg38 | Homo sapiens | 9606 | JASPAR 2022 | 887,980 | 876,938 | 21,671 | 21,652 |
| AH104730 | [hg38.SCREEN.GRCh38_CTCF.RData](https://zenodo.org/records/25668647/files/hg38.SCREEN.GRCh38_CTCF.RData) | hg38 CTCF-bound human cis-regulatory elements from <https://screen.encodeproject.org/> | hg38 | Homo sapiens | 9606 | ENCODE SCREEN v3 | 450,641 | 444,379 | \- | \- |
| AH104731 | [hg38.SwissRegulon_human_and_mouse.RData](https://zenodo.org/records/25668647/files/hg38.SwissRegulon_human_and_mouse.RData) | hg38 CTCF motifs detected using PWM matrices from <https://swissregulon.unibas.ch/sr/>, by FIMO | hg38 | Homo sapiens | 9606 | SwissRegulon | 1,079,055 | 1,067,050 | 22,569 | 22,521 |
| AH104732 | [hg19.CIS_BP_2.00_Homo_sapiens.RData](https://zenodo.org/records/25668647/files/hg19.CIS_BP_2.00_Homo_sapiens.RData) | hg19 CTCF motifs detected using human PWM matrices from <https://cisbp.ccbr.utoronto.ca/>, by FIMO | hg19 | Homo sapiens | 9606 | CIS-BP | 81,569,702 | 11,355,221 | 1,595,787 | 298,489 |
| AH104733 | [hg19.CTCFBSDB.CTCF_predicted_human.RData](https://zenodo.org/records/25668647/files/hg19.CTCFBSDB.CTCF_predicted_human.RData) | hg19 CTCF predicted motifs from <https://insulatordb.uthsc.edu/> | hg19 | Homo sapiens | 9606 | CTCFBSDB 2.0 | 13,355 | 13,294 | \- | \- |
| AH104734 | [hg19.CTCFBSDB_PWM.RData](https://zenodo.org/records/25668647/files/hg19.CTCFBSDB_PWM.RData) | hg19 CTCF motifs detected using PWM matrices from <https://insulatordb.uthsc.edu/>, by FIMO | hg19 | Homo sapiens | 9606 | CTCFBSDB 2.0 | 5,118,501 | 3,294,516 | 93,692 | 57,137 |
| AH104735 | [hg19.HOCOMOCOv11_core_HUMAN_mono_meme_format.RData](https://zenodo.org/records/25668647/files/hg19.HOCOMOCOv11_core_HUMAN_mono_meme_format.RData) | hg19 CTCF motifs detected using human PWM matrices from <https://hocomoco11.autosome.org/>, by FIMO | hg19 | Homo sapiens | 9606 | HOCOMOCO v11 | 876,822 | 860,212 | 20,853 | 20,811 |
| AH104736 | [hg19.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData](https://zenodo.org/records/25668647/files/hg19.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData) | hg19 CTCF motifs detected using human PWM matrices from <https://jaspar.elixir.no/>, by FIMO | hg19 | Homo sapiens | 9606 | JASPAR 2022 | 3,035,951 | 2,414,604 | 71,825 | 61,940 |
| AH104737 | [hg19.Jolma2013.RData](https://zenodo.org/records/25668647/files/hg19.Jolma2013.RData) | hg19 CTCF motifs detected using PWM matrices from <https://doi.org/10.1016/j.cell.2012.12.009>, by FIMO | hg19 | Homo sapiens | 9606 | Jolma 2013 | 315,914 | 314,858 | 6,734 | 6,734 |
| AH104738 | [hg19.MA0139.1.RData](https://zenodo.org/records/25668647/files/hg19.MA0139.1.RData) | hg19 CTCF motifs detected using MA0139.1 PWM matrix from <https://jaspar.elixir.no/>, by FIMO | hg19 | Homo sapiens | 9606 | JASPAR 2022 | 871,136 | 860,252 | 21,511 | 21,491 |
| AH104739 | [hg19.SwissRegulon_human_and_mouse.RData](https://zenodo.org/records/25668647/files/hg19.SwissRegulon_human_and_mouse.RData) | hg19 CTCF motifs detected using PWM matrices from <https://swissregulon.unibas.ch/sr/>, by FIMO | hg19 | Homo sapiens | 9606 | SwissRegulon | 1,061,972 | 1,050,085 | 22,325 | 22,282 |
| AH104740 | [hg18.CTCFBSDB.CTCF_predicted_human.RData](https://zenodo.org/records/25668647/files/hg18.CTCFBSDB.CTCF_predicted_human.RData) | hg18 CTCF predicted motifs from <https://insulatordb.uthsc.edu/> | hg18 | Homo sapiens | 9606 | CTCFBSDB 2.0 | 13,401 | 13,343 | \- | \- |
| AH104741 | [hg18.MA0139.1.RData](https://zenodo.org/records/25668647/files/hg18.MA0139.1.RData) | hg18 CTCF motifs detected using MA0139.1 PWM matrix from <https://jaspar.elixir.no/>, by FIMO | hg18 | Homo sapiens | 9606 | JASPAR 2022 | 869,463 | 858,603 | 21,436 | 21,416 |
| AH104742 | [mm39.CIS_BP_2.00_Mus_musculus.RData](https://zenodo.org/records/25668647/files/mm39.CIS_BP_2.00_Mus_musculus.RData) | mm39 CTCF motifs detected using mouse PWM matrices from <https://cisbp.ccbr.utoronto.ca/>, by FIMO | mm39 | Mus musculus | 10090 | CIS-BP | 1,811,582 | 1,308,209 | 101,066 | 80,637 |
| AH104743 | [mm39.CTCFBSDB_PWM.RData](https://zenodo.org/records/25668647/files/mm39.CTCFBSDB_PWM.RData) | mm39 CTCF motifs detected using PWM matrices from <https://insulatordb.uthsc.edu/>, by FIMO | mm39 | Mus musculus | 10090 | CTCFBSDB 2.0 | 5,476,211 | 3,237,788 | 164,967 | 104,883 |
| AH104744 | [mm39.HOCOMOCOv11_core_MOUSE_mono_meme_format.RData](https://zenodo.org/records/25668647/files/mm39.HOCOMOCOv11_core_MOUSE_mono_meme_format.RData) | mm39 CTCF motifs detected using mouse PWM matrices from <https://hocomoco11.autosome.org/>, by FIMO | mm39 | Mus musculus | 10090 | HOCOMOCO v11 | 740,710 | 726,641 | 27,620 | 27,582 |
| AH104745 | [mm39.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData](https://zenodo.org/records/25668647/files/mm39.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData) | mm39 CTCF motifs detected using mouse PWM matrices from <https://jaspar.elixir.no/>, by FIMO | mm39 | Mus musculus | 10090 | JASPAR 2022 | 2,940,147 | 2,280,509 | 109,427 | 90,585 |
| AH104746 | [mm39.Jolma2013.RData](https://zenodo.org/records/25668647/files/mm39.Jolma2013.RData) | mm39 CTCF motifs detected using PWM matrices from <https://doi.org/10.1016/j.cell.2012.12.009>, by FIMO | mm39 | Mus musculus | 10090 | Jolma 2013 | 423,521 | 422,552 | 12,800 | 12,797 |
| AH104747 | [mm39.MA0139.1.RData](https://zenodo.org/records/25668647/files/mm39.MA0139.1.RData) | mm39 CTCF motifs detected using MA0139.1 PWM matrix from <https://jaspar.elixir.no/>, by FIMO | mm39 | Mus musculus | 10090 | JASPAR 2022 | 962,332 | 949,270 | 32,210 | 32,199 |
| AH104748 | [mm39.SwissRegulon_human_and_mouse.RData](https://zenodo.org/records/25668647/files/mm39.SwissRegulon_human_and_mouse.RData) | mm39 CTCF motifs detected using PWM matrices from <https://swissregulon.unibas.ch/sr/>, by FIMO | mm39 | Mus musculus | 10090 | SwissRegulon | 1,094,643 | 1,080,229 | 40,549 | 40,523 |
| AH104749 | [mm10.CIS_BP_2.00_Mus_musculus.RData](https://zenodo.org/records/25668647/files/mm10.CIS_BP_2.00_Mus_musculus.RData) | mm10 CTCF motifs detected using mouse PWM matrices from <https://cisbp.ccbr.utoronto.ca/>, by FIMO | mm10 | Mus musculus | 10090 | CIS-BP | 1,810,213 | 1,307,193 | 101,011 | 80,592 |
| AH104750 | [mm10.CTCFBSDB.CTCF_predicted_mouse.RData](https://zenodo.org/records/25668647/files/mm10.CTCFBSDB.CTCF_predicted_mouse.RData) | mm10 CTCF predicted motifs from <https://insulatordb.uthsc.edu/> | mm10 | Mus musculus | 10090 | CTCFBSDB 2.0 | 5,502 | 5,491 | \- | \- |
| AH104751 | [mm10.CTCFBSDB_PWM.RData](https://zenodo.org/records/25668647/files/mm10.CTCFBSDB_PWM.RData) | mm10 CTCF motifs detected using PWM matrices from <https://insulatordb.uthsc.edu/>, by FIMO | mm10 | Mus musculus | 10090 | CTCFBSDB 2.0 | 5,472,184 | 3,235,312 | 164,855 | 104,827 |
| AH104752 | [mm10.HOCOMOCOv11_core_MOUSE_mono_meme_format.RData](https://zenodo.org/records/25668647/files/mm10.HOCOMOCOv11_core_MOUSE_mono_meme_format.RData) | mm10 CTCF motifs detected using mouse PWM matrices from <https://hocomoco11.autosome.org/>, by FIMO | mm10 | Mus musculus | 10090 | HOCOMOCO v11 | 740,100 | 726,052 | 27,604 | 27,566 |
| AH104753 | [mm10.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData](https://zenodo.org/records/25668647/files/mm10.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData) | mm10 CTCF motifs detected using mouse PWM matrices from <https://jaspar.elixir.no/>, by FIMO | mm10 | Mus musculus | 10090 | JASPAR 2022 | 2,938,085 | 2,278,849 | 109,363 | 90,532 |
| AH104754 | [mm10.Jolma2013.RData](https://zenodo.org/records/25668647/files/mm10.Jolma2013.RData) | mm10 CTCF motifs detected using PWM matrices from <https://doi.org/10.1016/j.cell.2012.12.009>, by FIMO | mm10 | Mus musculus | 10090 | Jolma 2013 | 423,194 | 422,225 | 12,789 | 12,786 |
| AH104755 | [mm10.MA0139.1.RData](https://zenodo.org/records/25668647/files/mm10.MA0139.1.RData) | mm10 CTCF motifs detected using MA0139.1 PWM matrix from <https://jaspar.elixir.no/>, by FIMO | mm10 | Mus musculus | 10090 | JASPAR 2022 | 961,635 | 948,581 | 32,188 | 32,177 |
| AH104756 | [mm10.SCREEN.mm10_CTCF.RData](https://zenodo.org/records/25668647/files/mm10.SCREEN.mm10_CTCF.RData) | mm10 CTCF-bound mouse cis-regulatory elements from <https://screen.encodeproject.org/> | mm10 | Mus musculus | 10090 | ENCODE SCREEN v3 | 82,777 | 82,100 | \- | \- |
| AH104757 | [mm10.SwissRegulon_human_and_mouse.RData](https://zenodo.org/records/25668647/files/mm10.SwissRegulon_human_and_mouse.RData) | mm10 CTCF motifs detected using PWM matrices from <https://swissregulon.unibas.ch/sr/>, by FIMO | mm10 | Mus musculus | 10090 | SwissRegulon | 1,093,870 | 1,079,467 | 40,525 | 40,499 |
| AH104758 | [mm9.CIS_BP_2.00_Mus_musculus.RData](https://zenodo.org/records/25668647/files/mm9.CIS_BP_2.00_Mus_musculus.RData) | mm9 CTCF motifs detected using mouse PWM matrices from <https://cisbp.ccbr.utoronto.ca/>, by FIMO | mm9 | Mus musculus | 10090 | CIS-BP | 1,770,520 | 1,278,081 | 99,197 | 79,218 |
| AH104759 | [mm9.CTCFBSDB.CTCF_predicted_mouse.RData](https://zenodo.org/records/25668647/files/mm9.CTCFBSDB.CTCF_predicted_mouse.RData) | mm9 CTCF predicted motifs from <https://insulatordb.uthsc.edu/> | mm9 | Mus musculus | 10090 | CTCFBSDB 2.0 | 5,502 | 5,491 | \- | \- |
| AH104760 | [mm9.CTCFBSDB_PWM.RData](https://zenodo.org/records/25668647/files/mm9.CTCFBSDB_PWM.RData) | mm9 CTCF motifs detected using PWM matrices from <https://insulatordb.uthsc.edu/>, by FIMO | mm9 | Mus musculus | 10090 | CTCFBSDB 2.0 | 5,335,475 | 3,150,407 | 161,014 | 102,880 |
| AH104761 | [mm9.HOCOMOCOv11_core_MOUSE_mono_meme_format.RData](https://zenodo.org/records/25668647/files/mm9.HOCOMOCOv11_core_MOUSE_mono_meme_format.RData) | mm9 CTCF motifs detected using mouse PWM matrices from <https://hocomoco11.autosome.org/>, by FIMO | mm9 | Mus musculus | 10090 | HOCOMOCO v11 | 725,199 | 711,236 | 27,103 | 27,065 |
| AH104762 | [mm9.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData](https://zenodo.org/records/25668647/files/mm9.JASPAR2022_CORE_vertebrates_non_redundant_v2.RData) | mm9 CTCF motifs detected using mouse PWM matrices from <https://jaspar.elixir.no/>, by FIMO | mm9 | Mus musculus | 10090 | JASPAR 2022 | 2,879,784 | 2,230,170 | 107,506 | 89,172 |
| AH104763 | [mm9.Jolma2013.RData](https://zenodo.org/records/25668647/files/mm9.Jolma2013.RData) | mm9 CTCF motifs detected using PWM matrices from <https://doi.org/10.1016/j.cell.2012.12.009>, by FIMO | mm9 | Mus musculus | 10090 | Jolma 2013 | 411,345 | 410,398 | 12,309 | 12,306 |
| AH104764 | [mm9.MA0139.1.RData](https://zenodo.org/records/25668647/files/mm9.MA0139.1.RData) | mm9 CTCF motifs detected using MA0139.1 PWM matrix from <https://jaspar.elixir.no/>, by FIMO | mm9 | Mus musculus | 10090 | JASPAR 2022 | 938,919 | 925,939 | 31,446 | 31,435 |
| AH104765 | [mm9.SwissRegulon_human_and_mouse.RData](https://zenodo.org/records/25668647/files/mm9.SwissRegulon_human_and_mouse.RData) | mm9 CTCF motifs detected using PWM matrices from <https://swissregulon.unibas.ch/sr/>, by FIMO | mm9 | Mus musculus | 10090 | SwissRegulon | 1,066,676 | 1,052,374 | 39,510 | 39,484 |
| AH104766 | [mm8.CTCFBSDB.CTCF_predicted_mouse.RData](https://zenodo.org/records/25668647/files/mm8.CTCFBSDB.CTCF_predicted_mouse.RData) | mm8 CTCF predicted motifs from <https://insulatordb.uthsc.edu/> | mm8 | Mus musculus | 10090 | CTCFBSDB 2.0 | 5,504 | 5,493 | \- | \- |

## CTCF resources

See [CTCF
notes](https://github.com/mdozmorov/HiC_data/blob/master/CTCF/README.md)
for a collection of resources on finding genomic coordinates and
orientation of CTCF binding, including motif scanning and prediction
tools, ChIP-seq data, and references.

## Citation

If you use CTCF, please cite:

> Dozmorov MG, Mu W, Davis ES, Lee S, Triche TJ, Phanstiel DH, Love MI.
> “CTCF: an R/Bioconductor data package of human and mouse CTCF binding
> sites.” *Bioinformatics Advances* 2, no. 1 (2022): vbac097.
> <https://doi.org/10.1093/bioadv/vbac097>

BibTeX entry:

``` bibtex
@article{dozmorov2022ctcf,
  title   = {{CTCF}: an {R/Bioconductor} data package of human and mouse {CTCF} binding sites},
  author  = {Dozmorov, Mikhail G. and Mu, Wancen and Davis, Eric S. and Lee, Stuart and Triche, Timothy J. and Phanstiel, Douglas H. and Love, Michael I.},
  journal = {Bioinformatics Advances},
  year    = {2022},
  volume  = {2},
  number  = {1},
  pages   = {vbac097},
  doi     = {10.1093/bioadv/vbac097}
}
```

This package was developed using
*[biocthis](https://bioconductor.org/packages/3.23/biocthis)*.

## Code of Conduct

Please note that the CTCF project is released with a [Contributor Code
of Conduct](https://bioconductor.org/about/code-of-conduct/). By
contributing to this project, you agree to abide by its terms.

## Caveats

The following issues affect the original objects, “AH104716” to
“AH104766”. Genomic coordinates, strands, and scores of FIMO-predicted
CTCF sites, including the recommended `hg38.MA0139.1` and
`mm10.MA0139.1` objects, are not affected.

Corrected versions of the seven T2T and two SCREEN objects are available
on Zenodo,
[doi:10.5281/zenodo.25668647](https://doi.org/10.5281/zenodo.25668647).
They are not in AnnotationHub yet, see [Download from
Zenodo](#download-from-zenodo) how to use them.

| Corrected object | Replaces | Size |
|----|----|---:|
| [T2T.CIS_BP_2.00_Homo_sapiens](https://zenodo.org/records/25668647/files/T2T.CIS_BP_2.00_Homo_sapiens.corrected.RData) | AH104716 | 835 MB |
| [T2T.CTCFBSDB_PWM](https://zenodo.org/records/25668647/files/T2T.CTCFBSDB_PWM.corrected.RData) | AH104717 | 79 MB |
| [T2T.HOCOMOCOv11_core_HUMAN_mono_meme_format](https://zenodo.org/records/25668647/files/T2T.HOCOMOCOv11_core_HUMAN_mono_meme_format.corrected.RData) | AH104718 | 13 MB |
| [T2T.JASPAR2022_CORE_vertebrates_non_redundant_v2](https://zenodo.org/records/25668647/files/T2T.JASPAR2022_CORE_vertebrates_non_redundant_v2.corrected.RData) | AH104719 | 61 MB |
| [T2T.Jolma2013](https://zenodo.org/records/25668647/files/T2T.Jolma2013.corrected.RData) | AH104720 | 4 MB |
| [T2T.MA0139.1](https://zenodo.org/records/25668647/files/T2T.MA0139.1.corrected.RData) | AH104721 | 13 MB |
| [T2T.SwissRegulon_human_and_mouse](https://zenodo.org/records/25668647/files/T2T.SwissRegulon_human_and_mouse.corrected.RData) | AH104722 | 16 MB |
| [hg38.SCREEN.GRCh38_CTCF](https://zenodo.org/records/25668647/files/hg38.SCREEN.GRCh38_CTCF.corrected.RData) | AH104730 | 5 MB |
| [mm10.SCREEN.mm10_CTCF](https://zenodo.org/records/25668647/files/mm10.SCREEN.mm10_CTCF.corrected.RData) | AH104756 | 1 MB |

Alternatively, fix the AnnotationHub objects as shown below.

- **T2T: all chromosomes are flagged as circular.** Affects all seven
  T2T objects (“AH104716” to “AH104722”). Overlapping or combining them
  with other T2T GRanges fails with the “incompatible circularity flags”
  error. Coordinates are correct. *Solution:* use the corrected objects
  from Zenodo, or reset the flags.

  ``` r
  CTCF_T2T <- ah[["AH104721"]] # T2T.MA0139.1
  isCircular(CTCF_T2T) <- rep(FALSE, length(seqlevels(CTCF_T2T)))
  ```

- **SCREEN: start coordinates are 1 bp too low.** Affects
  `hg38.SCREEN.GRCh38_CTCF` (“AH104730”) and `mm10.SCREEN.mm10_CTCF`
  (“AH104756”). The 0-based starts of the original BED files were not
  converted to 1-based GRanges starts. End coordinates are correct.
  *Solution:* use the corrected objects from Zenodo, or shift the
  starts. Corrected widths range from 150 to 350 bp.

  ``` r
  SCREEN_hg38 <- ah[["AH104730"]]
  # Shift only if not corrected yet
  if (min(width(SCREEN_hg38)) == 151) start(SCREEN_hg38) <- start(SCREEN_hg38) + 1
  ```

- **SCREEN: no orientation.** CTCF-bound cis-regulatory elements are
  150-350 bp regions without strand. *Solution:* overlap them with
  FIMO-predicted sites, e.g., `hg38.MA0139.1`, and use the strand of the
  motifs. One element may contain several motifs in different
  orientations, or none.

- **CTCFBSDB: swapped descriptions.** AnnotationHub descriptions of the
  `CTCFBSDB_PWM` (sites detected by FIMO) and `CTCFBSDB.CTCF_predicted`
  (sites predicted by the database) objects are swapped for hg19
  (“AH104733”, “AH104734”), mm10 (“AH104750”, “AH104751”), and mm9
  (“AH104759”, “AH104760”). The mm39 `CTCFBSDB_PWM` object (“AH104743”)
  is described as predicted but was detected by FIMO. The data are
  correct. *Solution:* select objects by title, not by description.

- **CTCFBSDB: predicted sites have no strand, score, or p-value.**
  Affects all `CTCFBSDB.CTCF_predicted` objects. *Solution:* use
  FIMO-predicted sites, or assign strand from the most significant
  overlapping motif. In hg38, this orients 13,187 out of 13,349 sites.

  ``` r
  CTCF_hg38 <- ah[["AH104729"]] # hg38.MA0139.1, oriented
  CTCFBSDB_hg38 <- ah[["AH104724"]] # hg38.CTCFBSDB.CTCF_predicted_human
  # Remove sites fragmented by liftOver, see below
  CTCFBSDB_hg38 <- CTCFBSDB_hg38[width(CTCFBSDB_hg38) >= 18]
  hits <- findOverlaps(CTCFBSDB_hg38, CTCF_hg38, minoverlap = 10)
  q <- queryHits(hits)
  s <- subjectHits(hits)
  best <- order(CTCF_hg38$pvalue[s])
  best <- best[!duplicated(q[best])]
  strand(CTCFBSDB_hg38)[q[best]] <- strand(CTCF_hg38)[s[best]]
  ```

- **CTCFBSDB: sites fragmented by liftOver.** Eight out of 13,357 ranges
  in `hg38.CTCFBSDB.CTCF_predicted_human` (“AH104724”) are shorter than
  18 bp because liftOver from hg18 split them. *Solution:* filter by
  width, as shown above.
