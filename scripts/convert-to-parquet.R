# Convert one data release file (.qs2 or .rds data frame, or .tsv.gz) to parquet, and
# verify that the parquet file holds exactly the same data
#
# Used to create the v3 data release from v2 (splicing-neoepitopes/v14). No
# analysis module needs qs2 from v3 on, so it is not in the Dockerfile; run this
# script in a splicing-neoepitopes image that was built before v3.
#
# Usage: Rscript --vanilla convert-to-parquet.R <input.qs2|input.rds|input.tsv.gz> <output.parquet>
#
# - all rows, columns, column types, and the row order are kept
# - row names of gene expression matrices are saved as a first `gene_symbol`
#   column, as in the depmap-chla parquet matrices
# - the output is written to a temporary name and only renamed once it is
#   verified, so an existing output file is always complete

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: convert-to-parquet.R <input> <output.parquet>")
in_file <- args[[1]]
out_file <- args[[2]]
part_file <- paste0(out_file, ".part")

rows_per_group <- 1e6

df <- if (grepl("\\.qs2$", in_file)) {
  qs2::qs_read(in_file)
} else if (grepl("\\.rds$", in_file)) {
  readRDS(in_file)
} else if (grepl("\\.tsv\\.gz$", in_file)) {
  fread(cmd = paste("zcat", shQuote(in_file)), sep = "\t")
} else {
  stop("Input must be a .qs2, .rds, or .tsv.gz file: ", in_file)
}

if (!is.data.frame(df)) stop("Input is not a data frame: ", in_file)

# keep character row names (gene symbols), which parquet does not store
row_ids <- if (is.character(attr(df, "row.names"))) rownames(df) else NULL
setDT(df)
if (!is.null(row_ids)) {
  if ("gene_symbol" %in% names(df)) stop("Input already has a gene_symbol column.")
  df[, gene_symbol := row_ids]
  setcolorder(df, "gene_symbol")
}

# Write in row chunks, so the whole table is never copied in memory
out_schema <- arrow_table(df[seq_len(min(nrow(df), 1000))])$schema
out_schema$metadata <- NULL
sink <- FileOutputStream$create(part_file)
writer <- ParquetFileWriter$create(
  out_schema, sink,
  properties = ParquetWriterProperties$create(names(df), compression = "zstd")
)
for (start in seq(1, nrow(df), by = rows_per_group)) {
  end <- min(start + rows_per_group - 1, nrow(df))
  writer$WriteTable(arrow_table(df[start:end], schema = out_schema),
                    chunk_size = rows_per_group)
}
writer$Close()
sink$close()

# Verify one column at a time
written_names <- names(open_dataset(part_file)$schema)
if (!identical(written_names, names(df))) stop("Column names differ: ", out_file)
for (col in names(df)) {
  written <- read_parquet(part_file, col_select = all_of(col))[[1]]
  if (!identical(written, df[[col]])) {
    stop("Column ", col, " differs between ", in_file, " and ", part_file)
  }
}

if (!file.rename(part_file, out_file)) stop("Could not rename ", part_file)
cat(sprintf("OK %s rows=%d cols=%d MB_in=%.0f MB_out=%.0f\n", basename(out_file),
            nrow(df), ncol(df), file.size(in_file) / 1e6, file.size(out_file) / 1e6))
