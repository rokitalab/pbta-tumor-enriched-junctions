# Reduce a merged rMATS parquet file to the columns that the analysis modules
# read, and verify that these columns hold exactly the same data
#
# Used to create the v3 data release. The files with all columns are in v2.
#
# Usage: Rscript --vanilla select-rmats-columns.R <input.parquet> <output.parquet>
#
# Works on one row group at a time, so it needs little memory. The rows and
# their order are kept. The output only gets its final name once it is verified.

suppressPackageStartupMessages(library(arrow))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: select-rmats-columns.R <input> <output>")
in_file <- args[[1]]
out_file <- args[[2]]
part_file <- paste0(out_file, ".part")

event <- sub("^.*_([^_]+)\\.parquet$", "\\1", basename(in_file))
event_cols <- list(
  "SE" = c("exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
           "downstreamES", "downstreamEE", "upstream_to_target_count",
           "target_to_downstream_count", "upstream_to_downstream_count"),
  "RI" = c("riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE",
           "downstreamES", "downstreamEE", "upstream_to_intron_count",
           "intron_to_downstream_count", "upstream_to_downstream_count"),
  "A3SS" = c("longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE", "long_to_flanking_count",
             "short_to_flanking_count")
)
event_cols[["A5SS"]] <- event_cols[["A3SS"]]
if (!event %in% names(event_cols)) stop("Unknown splicing case: ", event)

keep_cols <- c("sample_id", "geneSymbol", "chr", "strand", "IncLevel1",
               event_cols[[event]])
# 01-ctrl-rmats-processing/util/star-psi-source-test.R also reads these columns
# for two of the control cohorts
if (grepl("^(evodevo|normal_ped_brain)-", basename(in_file)) && event != "RI") {
  keep_cols <- c(keep_cols, "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IncFormLen",
                 "SkipFormLen")
}

reader <- ParquetFileReader$create(in_file)
in_schema <- reader$GetSchema()
missing_cols <- setdiff(keep_cols, names(in_schema))
if (length(missing_cols) > 0) {
  stop("Columns not in ", in_file, ": ", paste(missing_cols, collapse = ", "))
}
# in the order of the input file; column indices are 0-based
col_idx <- which(names(in_schema) %in% keep_cols) - 1L
col_names <- names(in_schema)[col_idx + 1L]
read_group <- function(i) reader$ReadRowGroup(i, col_idx)

sink <- FileOutputStream$create(part_file)
writer <- ParquetFileWriter$create(
  schema(in_schema$fields[col_idx + 1L]), sink,
  properties = ParquetWriterProperties$create(col_names, compression = "zstd")
)
groups <- seq_len(reader$num_row_groups) - 1L
for (i in groups) {
  tab <- read_group(i)
  tab$metadata <- NULL
  writer$WriteTable(tab, chunk_size = max(nrow(tab), 1L))
}
writer$Close()
sink$close()

written <- ParquetFileReader$create(part_file)
stopifnot(written$num_row_groups == length(groups),
          written$num_rows == reader$num_rows,
          identical(names(written$GetSchema()), col_names))
for (i in groups) {
  if (!written$ReadRowGroup(i)$Equals(read_group(i))) {
    stop("Row group ", i, " differs between ", in_file, " and ", part_file)
  }
}

if (!file.rename(part_file, out_file)) stop("Could not rename ", part_file)
cat(sprintf("OK %s rows=%.0f cols=%d MB_in=%.0f MB_out=%.0f\n",
            basename(out_file), reader$num_rows, length(col_names),
            file.size(in_file) / 1e6, file.size(out_file) / 1e6))
