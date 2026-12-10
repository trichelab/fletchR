#' tally fragments from a parquet table over bins into a sparse matrix
#' 
#' refactored per https://github.com/RGenomicsETL/duckhts/issues/357 
#'
#' @param parquet   parquet filename holding fragments, or result of a chain
#' @param bins      "50000.hg38", "5000.hg38", "500.hg38", "REMO.hg38" or "file"
#' @param binFile   if "file" is selected for bins, this must be a parquet file 
#' @param blacklist "encodeV2.hg38" or "file" (for now) 
#' @param blFile    if "file" is selected for blacklist, this is a parquet file 
#' @param cells     optional vector of cell barcodes to whitelist (see Details)
#' @param con       optional connection; will create a new one if needed
#' @param ...       optional arguments to rduckhts::connect()
#'
#' @return        a sparse dgCMatrix (or, eventually, a DuckDBArray)
#'
#' @details duckhts supports cgranges indices directly in the database.
#'          a single SQL query can tabulate fragments per barcode over bins
#'          (not necessarily evenly sized bins) or features (e.g. REMO, ibid).
#'          This function takes a parquet file produced by fragmentsToParquet
#'          and either a built-in bin scheme (above) or a user provided parquet
#'          file (usually the output of makeBins()), along with a blacklist
#'          provided as the 'exclude' argument, then tallies fragments per 
#'          barcode per bin after masking off excluded regions, and returns 
#'          a sparse matrix (or perhaps delayed DuckDBArray) of counts for 
#'          feature selection, embedding, gene score prediction, and so forth.
#'          If restricting to specific cell barcodes (as for downsampling), 
#'          the vector of barcodes will be turned into a data.frame and 
#'          duckdb_register() will make it available for duckdb to query. 
#'          The bins and blacklist arguments may eventually do this too. 
#'
#' @import GenomicRanges
#' @import DuckDBArray
#' @import nanoparquet 
#' @import Rduckhts
#' @import Seqinfo
#' @import Matrix
#' @import DBI 
#'
#' @export
#'
tallyFrags <- function(parquet, bins=c("50000.hg38", "5000.hg38", "500.hg38", "REMO.hg38", "file"), binFile=NULL, blacklist=c("encodeV2.hg38", "file"), blFile=NULL, cells=NULL, con=NULL, ...) {

  stopifnot(file.exists(parquet))

  # bins (or regions) to tally
  bins <- match.arg(tolower(bins))
  if (bins != "file") {
    # path to the requested bin scheme 
    binFile <- 
      system.file("extdata", 
                  paste0("bins.", bins, ".parquet"), 
                  package = "fletchR", 
                  mustWork = TRUE)
  }
  stopifnot(file.exists(binFile)) # will read in to make the cgranges index 
  # can switch this to use read_bed() or similar if it makes more sense 

  # blacklist to exclude from tallying 
  blacklist <- match.arg(tolower(blacklist))
  if (blacklist != "file") {
    # path to the requested blacklist
    blFile <- 
      system.file("extdata", 
                  paste0(sub(".hg38", "blacklist.hg38", blacklist), ".parquet"),
                  package = "fletchR",
                  mustWork = TRUE)
  }
  stopifnot(file.exists(blFile)) # will read in to make the cgranges index 
  # can switch this to use read_bed() or similar if it makes more sense 

  # don't connect until checks are done
  newcon <- is.null(con)
  if (newcon) con <- rduckhts_connect(...)

  # if whitelisting cell barcodes, register the table here 
  whitelist <- ""
  wrap <- function(x) paste0("'", x, "'") 
  if (!is.null(cells)) { 
    whitelist <- paste("WHERE name IN (", 
                       paste(sapply(cells, wrap), collapse=", "),
                       ")")
  }

  # tweak; this could be problematic
  bin_idx <- indexBins(binFile, con=con)
  bl_idx <- indexBlacklist(blFile, con=con)
  # all of these use chrom, chromStart, chromEnd, name to avoid collisions

  # AHA!!! 
  cols <- detectChromStartEnd(parquet)
  sql <- with(cols,
              paste0("WITH hits AS ( ",
                     " SELECT ", chrom, "AS chrom, ", 
                     " unnest(range(start // 50000, (\"end\"-1) // 50000+1)) ",
                     " AS bin, ",
                     name, " AS barcode ",
                     " FROM read_parquet('", parquet, "') ",
                     " WHERE NOT duckhts_cgranges_has_overlap('", bl_idx, "', ",
                                               "chrom, start, \"end\")) ",
                     "SELECT chrom, bin, barcode, count(*) AS n ",
                     "FROM hits ",
                     "GROUP BY ALL"))


  res <- dbGetQuery(con, sql)
 
  stop("Still not QUITE done...!") 

  # need to scope the matrix in terms of columns (cells) and rows (regions)
  # this should probably be farmed out to a separate table for handling 
  #
  # It may be a better idea to just use DuckDBArray for this step
  # but most likely we will need to populate the sparse array first, 
  # THEN save to a parquet file for DuckDBArray to handle. 
  #
  res <- dbGetQuery(con, 
                    "SELECT row_idx, col_idx, value FROM matrix_table")

  # Construct the sparse matrix
  sparse_mat <- sparseMatrix(
    i = res$row_idx,
    j = res$col_idx,
    x = res$value
  )

  if (newcon) DBI::dbDisconnect(con, shutdown = TRUE)

}

