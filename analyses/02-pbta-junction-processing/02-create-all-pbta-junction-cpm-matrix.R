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
# 01-get-junction-counts.R, retaining only the junctions selected above. Arrow
# applies the junction filter while reading, so excluded junctions are never
# materialized in R.
unfiltered_junction_files <- list.files(unfiltered_junction_dir,
                                        pattern = "\\.parquet$",
                                        full.names = TRUE)
if (length(unfiltered_junction_files) == 0) {
  stop("No unfiltered junction files found in ", unfiltered_junction_dir,
       ". Run 01-get-junction-counts.R first.")
}

print("Loading unfiltered PBTA cohort junction counts...")
merged_junction_dt <- arrow::open_dataset(unfiltered_junction_files) %>%
  dplyr::filter(junction %in% pbta_junctions) %>%
  dplyr::collect() %>%
  as.data.table()
gc()

# At this point all event types have been combined, so junction support can be
# counted across the complete PBTA data set without first creating a dense CPM
# matrix. Remove junctions with non-missing counts in fewer than two samples.

# Recode junction strings as integers for all grouping, sorting and joining
# below. Radix-sorting and grouping tens of millions of integers is far cheaper
# than doing the same on character vectors. Levels are sorted lexicographically
# so the integer order matches the string order, preserving output row order.
junction_levels <- sort(unique(merged_junction_dt$junction), method = "radix")
merged_junction_dt[, junction := chmatch(junction, junction_levels)]
gc()

junction_sample_counts <- merged_junction_dt[
  , .(n_non_na_samples = uniqueN(sample_id[!is.na(junction_ct)])),
  by = junction
]
low_support_junctions <- junction_sample_counts[
  n_non_na_samples < 2L,
  junction
]

print(glue::glue(
  "Removing {length(low_support_junctions)} junctions with non-NA counts ",
  "in fewer than two PBTA samples..."
))
merged_junction_dt <- merged_junction_dt[
  !junction %in% low_support_junctions
]
rm(junction_sample_counts, low_support_junctions)
gc()

# Generate the CPM matrix in junction chunks.  A full junction-by-sample cast
# would require materializing all >3M junctions at once; keeping each junction
# in exactly one chunk also ensures duplicate junction/sample records are
# collapsed correctly by generate_norm_junction_mat().
junction_chunk_size <- 100000L
setkey(merged_junction_dt, junction)

junction_ids <- unique(merged_junction_dt$junction)
chunk_starts <- seq.int(1L, length(junction_ids), by = junction_chunk_size)
all_junction_cpm_chunks <- vector("list", length(chunk_starts))

print(glue::glue(
  "Calculating all-junction CPMs in {length(chunk_starts)} chunks of up to ",
  "{junction_chunk_size} junctions..."
))
for (i in seq_along(chunk_starts)) {
  start <- chunk_starts[[i]]
  end <- min(start + junction_chunk_size - 1L, length(junction_ids))
  junction_chunk_ids <- junction_ids[start:end]
  
  print(glue::glue(
    "Normalizing junction chunk {i}/{length(chunk_starts)} ",
    "({length(junction_chunk_ids)} junctions)..."
  ))
  
  # A keyed data.table subset avoids repeatedly scanning all junction records.
  junction_chunk_df <- merged_junction_dt[
    .(junction_chunk_ids),
    on = .(junction),
    nomatch = 0L
  ]
  
  all_junction_cpm_chunks[[i]] <- generate_norm_junction_mat(
    junction_chunk_df,
    read_cts,
    group_col = "sample_id"
  )
}

all_junction_cpm_mat <- rbindlist(all_junction_cpm_chunks, use.names = TRUE)

# map integer junction codes back to their original strings
all_junction_cpm_mat[, junction := junction_levels[junction]]
rm(merged_junction_dt, all_junction_cpm_chunks)
gc()

print("Saving all-junction CPM matrix...")
arrow::write_parquet(all_junction_cpm_mat, output_file, compression = "zstd")

sessionInfo()
