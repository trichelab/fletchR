#' blacklist regions to exclude when tallying fragments (or otherwise) 
#'
#' @param blFile      parquet file containing the blacklist scheme
#' @param blTable     name of the table for blacklisted regions ("bl_tbl") 
#' @param blIndex     name of the index for blacklisted regions ("bl_idx") 
#' @param con         optional connection; will create a new one if needed
#' @param ...         additional arguments to rduckhts_connect()
#'
#' @return            the name of the blacklist index, if creation succeeded 
#'
#' @import Rduckhts
#' @import DBI 
#'
#' @export
#'
indexBlacklist <- function(blFile, blTable="bl_tbl", blIndex="bl_idx", con=NULL, ...) { 

  newcon <- is.null(con)
  if (newcon) con <- rduckhts_connect(...)
  
  cols <- detectChromStartEnd(blFile)
  
  tmpsql <- 
    with(cols, 
         paste0("CREATE OR REPLACE TEMP TABLE ", blTable, " AS ",
                "SELECT ", chrom, " AS chrom, ",
                           chromStart, " AS chromStart, ",
                           chromEnd, " AS chromEnd, ",
                           name, " AS name ", 
                "FROM read_parquet('", blFile, "')"))

  tmpres <- dbExecute(con, tmpsql)
  # check this 

  idxsql <- 
    with(cols, 
         paste0("SELECT * FROM ",
                "duckhts_cgranges_from_table_labelled(",
                "  '", blIndex, "', ", # name
                "  '", blTable, "', ", # table name
                "  'chrom', ",          # chrom_col
                "  'chromStart', ",     # start_col
                "  'chromEnd', ",       # end_col
                "  'name'",             # label_col
                ")"))

  idxres <- dbGetQuery(con, idxsql)

  if (newcon) DBI::dbDisconnect(con, shutdown = TRUE)
  if (idxres[1, ]) return(blIndex)
  else return(idxres[1, ])

}
