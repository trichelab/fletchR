#' create a parquet file with a blacklist of named regions to exclude
#'
#' @param gr          a GRanges of regions to exclude (maybe with names) 
#' @param genome      optional genome (default is to extract from gr) 
#' @param blFile      parquet file containing the blacklist scheme
#'
#' @return            the filename of the generated parquet file 
#'
#' @details           Usually you'll import a blacklist with rtracklayer, 
#'                    or perhaps some other package (e.g. for encodeV2). 
#'                    Either way, it needs to be a GRanges to work. 
#'
#' @import Rduckhts
#' @import nanoparquet 
#' @import GenomicRanges
#'
#' @export
#'
makeBlacklist <- function(gr, genome=NULL, blFile=NULL) { 

  if (!is(gr, "GRanges")) {
    stop("gr is not a GRanges object.  Perhaps use rtracklayer::import()?")
  }

  if (is.null(genome)) {
    genome <- unique(genome(gr))
    if (is.na(genome)) {
      stop("Cannot determine genome assembly from your gr. Please specify.") 
    } 
  }

  if (is.null(blFile)) {
    blFile <- file.path(tempdir(), 
                        paste0("blacklist.", genome, ".parquet"))
  }

  message("Writing blacklisted regions to ", blFile, "...") 
  pq_scm <- parquet_schema(chrom="STRING",
                           chromStart="INT64",
                           chromEnd="INT64",
                           name="STRING")
  write_parquet(BED4(bl), 
                file=blFile, 
                schema=pq_scm)
  stopifnot(file.exists(blFile))
  message("Done.")

  return(blFile)

}
