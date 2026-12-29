## Function for reading the merged control STAR junction file

# Read rows of the control STAR junction parquet file for the requested
# samples. Arrow applies the filters while reading, on multiple threads, so
# other rows never reach R. Rows keep the order of the file.
#
# introns: optional data frame with columns chr, intron_start and intron_end;
#   only rows of these introns are returned
# min_unique_reads: only return rows with at least this many unique reads
read_star_junctions <- function(sj_file, sample_ids, columns, introns = NULL,
                                min_unique_reads = 0L){

  if (!file.exists(sj_file)) {
    stop("STAR junction file does not exist: ", sj_file)
  }
  dataset <- arrow::open_dataset(sj_file)

  intron_cols <- c("chr", "intron_start", "intron_end")
  missing_cols <- setdiff(c("sample_id", "unique_reads", columns,
                            if (!is.null(introns)) intron_cols),
                          names(dataset))
  if (length(missing_cols) > 0) {
    stop("STAR junction file must contain columns: ",
         paste(missing_cols, collapse = ", "))
  }

  field <- arrow::Expression$field_ref
  is_in <- function(col, values) {
    arrow::Expression$create(
      "is_in", field(col),
      options = list(value_set = arrow::Array$create(unique(values)),
                     skip_nulls = TRUE)
    )
  }
  row_filter <- is_in("sample_id", as.character(sample_ids))
  if (min_unique_reads > 0L) {
    row_filter <- row_filter & (field("unique_reads") >= min_unique_reads)
  }
  if (!is.null(introns)) {
    # exact introns are matched below
    row_filter <- row_filter &
      is_in("intron_start", as.integer(introns$intron_start))
  }

  # a Scanner keeps the row order; dplyr::collect() on a dataset does not
  star_df <- as.data.frame(
    arrow::Scanner$create(dataset, projection = columns,
                          filter = row_filter)$ToTable()
  )
  data.table::setDT(star_df)

  if (!is.null(introns)) {
    wanted <- unique(data.table::as.data.table(introns)[, intron_cols, with = FALSE])
    in_wanted <- wanted[star_df, on = intron_cols, which = TRUE, mult = "first"]
    star_df <- star_df[!is.na(in_wanted)]
  }

  star_df[]

}
