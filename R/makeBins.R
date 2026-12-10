#' create a parquet file with a custom binning scheme
#'
#' @param genome      character (default is hg38); see Details for more 
#' @param assayType   "coCUTnTag" or "ATAC" for default binSize settings 
#' @param binSize     integer to override assay-specific defaults if desired
#' @param excludeChrs chromosomes to explicitly exclude; see Details 
#' @param standardChr whether to limit bins to standard chroms; see Details
#' @param binFile     optional name of the parquet file to store the bins 
#'
#' @return            the filename of the generated parquet file (or binFile)
#' 
#' @details 'genome' can be pretty much anything that is known to 
#'          Seqinfo::registered_UCSC_genomes$genome or 
#'          Seqinfo::registered_NCBI_assemblies$assembly, as that is where the 
#'          chromosome names and lengths will be obtained for binning. Try 
#'          tileGenome(Seqinfo(genome="apiMel1"), tilewidth=500, cut.last=TRUE)
#'          or tileGenome(Seqinfo(genome="hg19"), tilewidth=5e4, cut.last=TRUE)
#'          to see examples of unrestricted binning schemes of certain types. 
#'
#' @import Rduckhts
#' @import nanoparquet 
#' @import GenomicRanges
#' @import GenomeInfoDb
#' @import Seqinfo
#'
#' @export
#'
makeBins <- function(genome="hg38", assayType=c("coCUTnTag", "ATAC"), binSize=NULL, excludeChrs=c("chrX", "chrY", "chrM"), standardChr=TRUE, binFile=NULL) { 

  availableGenomes <- c(registered_UCSC_genomes()$genome,
                        registered_NCBI_assemblies()$assembly)
  if (!genome %in% availableGenomes) {
    stop("Unrecognized genome. See Seqinfo::registered_UCSC_genomes().")
  }

  assayType <- match.arg(assayType)
  if (assayType == 'coCUTnTag') { 
    if (is.null(binSize)) binSize <- 50000
  } else if (assayType == 'ATAC') { 
    if (is.null(binSize)) binSize <- 500 
  }

  message("Tiling ", genome, " with ", binSize, "bp bins...")
  bins <- tileGenome(Seqinfo(genome=genome), tilewidth=binSize, cut.last=TRUE)
  names(bins) <- as.character(bins)
  
  if (standardChr) {
    message("Pruning to standard chromosomes...")
    bins <- keepStandardChromosomes(bins, pruning.mode="coarse") 
  }
  if (length(excludeChrs) > 0) {
    message("Dropping excluded chromosomes...") 
    bins <- dropSeqlevels(bins, excludeChrs, pruning.mode="coarse")
  }

  if (is.null(binFile)) { 
    binFile <- file.path(tempdir(), 
                         paste0("bins.", binSize, "bp.", genome, ".parquet"))
  }
  
  message("Writing bins to ", binFile, "...") 
  pq_scm <- parquet_schema(chrom="STRING",
                           chromStart="INT64",
                           chromEnd="INT64",
                           name="STRING")
  write_parquet(BED4(bins), 
                file=binFile, 
                schema=pq_scm)
  stopifnot(file.exists(binFile))
  message("Done.")

  return(binFile)

}


# helper fn
BED4 <- function(gr) { 
  df <- as.data.frame(gr)[, 1:3]
  names(df) <- c("chrom", "chromStart", "chromEnd")
  if ("name" %in% names(mcols(gr))) {
    df$name <- gr$name
  } else { 
    df$name <- as.character(gr) 
  }
  return(df)
}
