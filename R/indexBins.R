#' index bins or regions for tallying fragments within each bin or region
#'
#' @param binFile     parquet file containing the bin scheme
#' @param binTable    name of the table for bins ("bins_tbl") 
#' @param binIndex    name of the index for bins ("bins_idx") 
#' @param con         optional connection; will create a new one if needed
#' @param ...         additional arguments to rduckhts_connect()
#'
#' @return            the name of the bins index, if the creation succeeded 
#'
#' @import Rduckhts
#' @import DBI 
#'
#' @export
#'
indexBins <- function(binFile, binTable="bins_tbl", binIndex="bins_idx", con=NULL, ...) { 

  newcon <- is.null(con)
  if (newcon) con <- rduckhts_connect(...)
  
  cols <- detectChromStartEnd(binFile)
  
  tmpsql <- 
    with(cols, 
         paste0("CREATE OR REPLACE TEMP TABLE ", binTable, " AS ",
                "SELECT ", chrom, " AS chrom, ",
                           chromStart, " AS chromStart, ",
                           chromEnd, " AS chromEnd, ",
                           name, " AS name ", 
                "FROM read_parquet('", binFile, "')"))

  tmpres <- dbExecute(con, tmpsql)
  # check this 

  idxsql <- 
    with(cols, 
         paste0("SELECT * FROM ",
                "duckhts_cgranges_from_table_labelled(",
                "  '", binIndex, "', ", # name
                "  '", binTable, "', ", # table name
                "  'chrom', ",          # chrom_col
                "  'chromStart', ",     # start_col
                "  'chromEnd', ",       # end_col
                "  'name'",             # label_col
                ")"))

  idxres <- dbGetQuery(con, idxsql)

  if (newcon) DBI::dbDisconnect(con, shutdown = TRUE)
  if (idxres[1, ]) return(binIndex)
  else return(idxres[1, ])

}
