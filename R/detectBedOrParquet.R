#' detect whether a file is a BED/TSV fragment file or a parquet file 
#' 
#' @param filename    parquet or bed filename 
#' @param verbose     return messages? (FALSE)
#'
#' @return            "parquet" or "bed" 
#'
#' @import nanoparquet
#' @import Rsamtools
#'
#' @export
#'
detectBedOrParquet <- function(filename, verbose=FALSE) { 

  if (!file.exists(filename)) stop(filename, " does not exist") 

  if (grepl("parquet$", filename)) {
    filetype <- "parquet"
    if (!is.null(read_parquet_info(filename)) & verbose) {
      message("parquet file is valid") 
    }
  }
  if (grepl("(bed|tsv)(\\.(b)?gz)?$", filename)) {
    filetype <- "bed"
    if (!is.null(scanTabix(filename)) & verbose) {
      message("BED file is tabixed")
    }
  }
  return(filetype) 

}
