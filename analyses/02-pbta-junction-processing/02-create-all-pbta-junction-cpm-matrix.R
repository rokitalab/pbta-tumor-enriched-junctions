## Create all PBTA rMATS junction CPM matrix
##
## Ryan Corbett
##
## Sep 2026

# This script uses the junction identities in pbta-merged-norm-junction-cts.parquet
# to select junctions from the unfiltered PBTA cohort junction counts written by
# 01-get-junction-counts.R (so the raw rMATS files are read only once) and
# calculate per-sample CPMs. Unlike 03-create-recurrent-tej-cpm-matrix.R, it
# does not restrict junctions to TEJs or apply a junction read-count cutoff.

library(tidyverse)
library(stringr)
library(data.table)

### Set directory paths
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
analysis_dir <- file.path(root_dir, "analyses", "02-pbta-junction-processing")
results_dir <- file.path(analysis_dir, "results")

source(file.path(
  analysis_dir,
  "util",
  "junction-cpm-matrix.functions.R"
))

# Set file paths
unfiltered_junction_dir <- file.path(results_dir, "pbta-unfiltered-junction-cts")
read_file <- file.path(data_dir, "pbta_input_read_counts.tsv")
pbta_junction_file <- file.path(
  results_dir,
  "pbta-merged-norm-junction-cts.parquet"
)
output_file <- file.path(
  results_dir,
  "all-pbta-splice-junction-cpm.parquet"
)
control_junction_files <- list(
  "GTEx" = file.path(
    root_dir,
    "analyses",
    "01-ctrl-rmats-processing",
    "results",
    "gtex-brain-merged-norm-junction-ct-mat.parquet"
  ),
  "normal pediatric brain" = file.path(
    root_dir,
    "analyses",
    "01-ctrl-rmats-processing",
    "results",
    "normal-pedbrain-merged-norm-junction-ct-mat.parquet"
  )
)
control_cpm_cutoff <- 10

# Load normalization read counts and the complete set of junction identities
# retained in the normalized PBTA junction table.
read_cts <- read_tsv(read_file, show_col_types = FALSE) %>%
  dplyr::mutate(sample_id = str_remove(sample_id, "_[^_]+$"))

print("Loading PBTA normalized junction counts...")
pbta_junctions <- arrow::read_parquet(pbta_junction_file, col_select = "junction") %>%
  dplyr::distinct(junction) %>%
  dplyr::pull(junction)

# Exclude junctions expressed above the CPM cutoff in any GTEx sample or
# normal pediatric brain group before loading junction counts. Scan columns one
# at a time so this filter does not create a second full dense copy of either
# control CPM matrix.
control_junctions_above_cutoff <- unlist(lapply(
  names(control_junction_files),
  function(cohort) {
    print(glue::glue("Loading {cohort} control junction CPM matrix..."))
    control_mat <- as.data.table(arrow::read_parquet(control_junction_files[[cohort]]))
    control_sample_cols <- setdiff(names(control_mat), "junction")
    control_above_cutoff <- rep(FALSE, nrow(control_mat))

    for (sample_col in control_sample_cols) {
      control_cpm <- control_mat[[sample_col]]
      control_above_cutoff <- control_above_cutoff |
        (!is.na(control_cpm) & control_cpm > control_cpm_cutoff)
    }

    control_mat[control_above_cutoff, junction]
  }
)) %>%
  unique()
gc()

print(glue::glue(
  "Removing {length(control_junctions_above_cutoff)} junctions with CPM > ",
  "{control_cpm_cutoff} in at least one control sample/group..."
))
pbta_junctions <- setdiff(pbta_junctions, control_junctions_above_cutoff)
rm(control_junctions_above_cutoff)
gc()

print(glue::glue(
  "Retaining {length(pbta_junctions)} PBTA junction identities for extraction."
))

# Load the unfiltered cohort junction counts (all event types) written by
# 01-get-junction-counts.R, retaining only the junctions selected above. DuckDB
# looks up the junctions and collapses duplicate junction/sample records (more
# than one rMATS event can report a junction) to the maximum count, so R only
# receives one row of integers per junction and sample.
unfiltered_junction_files <- list.files(unfiltered_junction_dir,
                                        pattern = "\\.parquet$",
                                        full.names = TRUE)
if (length(unfiltered_junction_files) == 0) {
  stop("No unfiltered junction files found in ", unfiltered_junction_dir,
       ". Run 01-get-junction-counts.R first.")
}

print("Loading unfiltered PBTA cohort junction counts...")
# levels are sorted, so rows and columns of the matrix are in ID order
junction_levels <- sort(pbta_junctions, method = "radix")
sample_levels <- sort(unique(read_cts$sample_id), method = "radix")

con <- DBI::dbConnect(duckdb::duckdb())
DBI::dbExecute(con, "SET preserve_insertion_order = false")
DBI::dbExecute(con, "SET memory_limit = '60GB'")
DBI::dbExecute(con, sprintf("SET temp_directory = '%s'", tempfile("duckdb-")))
DBI::dbWriteTable(con, "junctions",
                  data.frame(junction = junction_levels,
                             junction_code = seq_along(junction_levels)))
DBI::dbWriteTable(con, "samples",
                  data.frame(sample_id = sample_levels,
                             sample_code = seq_along(sample_levels)))
file_list <- paste0("'", unfiltered_junction_files, "'", collapse = ", ")
junction_dt <- as.data.table(DBI::dbGetQuery(con, glue::glue("
  SELECT s.sample_code, j.junction_code, max(c.junction_ct) AS junction_count
  FROM read_parquet([{file_list}]) c
  JOIN junctions j ON c.junction = j.junction
  LEFT JOIN samples s ON c.sample_id = s.sample_id
  WHERE c.junction_ct IS NOT NULL
  GROUP BY s.sample_code, j.junction_code
")))
DBI::dbDisconnect(con, shutdown = TRUE)
gc()

if (anyNA(junction_dt$sample_code)) {
  stop("Some junction records have no matching used_read_count.")
}

# Remove junctions with non-missing counts in fewer than two samples.
n_samples <- tabulate(junction_dt$junction_code, length(junction_levels))
kept_junctions <- which(n_samples >= 2L)
print(glue::glue(
  "Removing {sum(n_samples == 1L)} junctions with non-NA counts ",
  "in fewer than two PBTA samples..."
))
matrix_row <- match(seq_along(junction_levels), kept_junctions)

# Fill the junction-by-sample CPM matrix one sample column at a time. Junctions
# that rMATS did not report for a sample are NA.
print(glue::glue("Calculating CPMs of {length(kept_junctions)} junctions..."))
setkey(junction_dt, sample_code)
used_reads <- read_cts$used_read_count[match(sample_levels, read_cts$sample_id)]
sample_rows <- junction_dt[, .(start = .I[1L], n = .N), by = sample_code]
cpm_columns <- lapply(seq_len(nrow(sample_rows)), function(i) {
  rows <- seq.int(sample_rows$start[i], length.out = sample_rows$n[i])
  matrix_rows <- matrix_row[junction_dt$junction_code[rows]]
  in_matrix <- !is.na(matrix_rows)
  cpm <- rep(NA_real_, length(kept_junctions))
  cpm[matrix_rows[in_matrix]] <- junction_dt$junction_count[rows[in_matrix]] /
    used_reads[sample_rows$sample_code[i]] * 1e6
  cpm
})
all_junction_cpm_mat <- setDT(c(
  list(junction = junction_levels[kept_junctions]),
  setNames(cpm_columns, sample_levels[sample_rows$sample_code])
))
rm(junction_dt, cpm_columns)
gc()

print("Saving all-junction CPM matrix...")
arrow::write_parquet(all_junction_cpm_mat, output_file, compression = "zstd")

sessionInfo()
