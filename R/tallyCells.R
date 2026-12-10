#' tally cells from a parquet table of fragments 
#' 
#' refactored per https://github.com/RGenomicsETL/duckhts/issues/357 
#'
#' @param parquet     parquet file
#' @param con         optional connection; will create a new one if needed
#' @param ...         optional arguments to rduckhts::connect()
#'
#' @return            sorted DataFrame of barcodes and fragments per barcode
#'
#' @details           the filename will be scanned and chrom/start/end detected
#'                    automatically unless user explicitly specifies filetype
#'
#' @importFrom methods coerce
#' @importFrom S4Vectors DataFrame
#' @import Rduckhts
#' @import DBI 
#'
#' @export
#'
tallyCells <- function(parquet, con=NULL, ...) {

  filetype <- detectBedOrParquet(parquet) 
  if (filetype == "bed") stop("Run fragmentsToParquet(", parquet, ") first.") 
  # or we could just process the fragment file directly as a TSV file...

  newcon <- is.null(con)
  if (newcon) con <- rduckhts_connect(...)
  cols <- detectChromStartEnd(parquet)
  sql <- with(cols, 
              paste0("SELECT ", name, " AS barcode, ",
                             "COUNT(chrom) AS fragments ",    
                    " FROM read_parquet('", parquet, "') ",
                    " GROUP BY barcode ", 
                    " ORDER BY fragments DESC"))
  res <- dbGetQuery(con, sql)
  if (newcon) DBI::dbDisconnect(con, shutdown = TRUE)
  return(as(res, "DataFrame"))

}
