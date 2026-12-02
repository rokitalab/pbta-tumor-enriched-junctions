## Extract PBTA normalized junction counts
##
## Ryan Corbett
##
## Jan 2026

# This script performs the following:
# - loads PBTA rMATS files (once per event type) for cohort samples
# - saves cohort-filtered rMATS tables (suffix-free sample IDs, 0-based start
#   coordinates) as parquet files for downstream modules (04, 05), which then
#   do not need to read the full qs2 files
# - pulls splice event junction coordinates and counts
# - saves the unfiltered cohort junction counts by event type, which
#   02-create-all-pbta-junction-cpm-matrix.R uses instead of re-reading the
#   rMATS files
# - normalizes junctions with >= 3 reads against rMATS input reads
# - saves merged, normalized junction expression file and junction annotation

# Load libraries
library(tidyverse)
library(qs2)
library(stringr)
library(data.table)

### Set directory paths
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
analysis_dir <- file.path(root_dir, "analyses", "02-pbta-junction-processing")
results_dir <- file.path(analysis_dir, "results")

if (!dir.exists(results_dir)){

  dir.create(results_dir)

}

source(file.path(analysis_dir, "util", "rmats-processing-functions.R"))

# Threads used to decompress the qs2 rMATS files (multithreading requires qs2 built with TBB)
qs_nthreads <- if (qs2:::check_TBB()) 8L else 1L

# Set file paths
rmats_files <- list(
  "SE" = file.path(data_dir, "pbta-rmats_merged_raw_SE.qs2"),
  "RI" = file.path(data_dir, "pbta-rmats_merged_raw_RI.qs2"),
  "A3SS" = file.path(data_dir, "pbta-rmats_merged_raw_A3SS.qs2"),
  "A5SS" = file.path(data_dir, "pbta-rmats_merged_raw_A5SS.qs2")
)
read_file <- file.path(data_dir,
                       "pbta_input_read_counts.tsv")

samples_to_rm_file <- file.path(root_dir, "analyses",
                                "00-create-cohort-histologies",
                                "input",
                                "pbta-rna-high-intron-samples.tsv")
hist_file <- file.path(root_dir, "analyses",
                       "00-create-cohort-histologies",
                       "results",
                       "cohort-histologies.tsv")

# Output files
norm_junction_file <- file.path(results_dir,
                                "pbta-merged-norm-junction-cts.parquet")
unfiltered_junction_dir <- file.path(results_dir,
                                     "pbta-unfiltered-junction-cts")
cohort_rmats_dir <- file.path(results_dir,
                              "pbta-cohort-rmats")

# Remove previous outputs so a failed run never leaves a stale normalized
# table next to an incomplete unfiltered junction directory (run_module.sh
# skips this script when both exist).
unlink(norm_junction_file)
unlink(unfiltered_junction_dir, recursive = TRUE)
unlink(cohort_rmats_dir, recursive = TRUE)
dir.create(unfiltered_junction_dir)
dir.create(cohort_rmats_dir)

# Load samples to remove (high intronic read count) and the PBTA cohort
samples_to_rm <- read_tsv(samples_to_rm_file) %>%
  pull(Kids_First_Biospecimen_ID)

cohort_sample_ids <- read_tsv(hist_file, show_col_types = FALSE) %>%
  dplyr::pull(Kids_First_Biospecimen_ID) %>%
  setdiff(samples_to_rm)

print(glue::glue("Retaining {length(cohort_sample_ids)} cohort samples."))

# rMATS columns used by create_junction_df(), and start coordinate columns
# converted from 0- to 1-based, by event type
rmats_keep_cols <- list(
  "SE" = c("sample_id", "geneSymbol", "strand", "chr",
           "upstreamES", "upstreamEE", "exonStart_0base", "exonEnd",
           "downstreamES", "downstreamEE",
           "upstream_to_target_count", "target_to_downstream_count",
           "upstream_to_downstream_count"),
  "RI" = c("sample_id", "geneSymbol", "strand", "chr",
           "upstreamES", "upstreamEE", "downstreamES", "downstreamEE",
           "upstream_to_intron_count", "intron_to_downstream_count",
           "upstream_to_downstream_count"),
  "A3SS" = c("sample_id", "geneSymbol", "strand", "chr",
             "shortES", "shortEE", "longExonStart_0base", "longExonEnd",
             "flankingES", "flankingEE",
             "long_to_flanking_count", "short_to_flanking_count"),
  "A5SS" = c("sample_id", "geneSymbol", "strand", "chr",
             "shortES", "shortEE", "longExonStart_0base", "longExonEnd",
             "flankingES", "flankingEE",
             "long_to_flanking_count", "short_to_flanking_count")
)
# Additional rMATS columns retained in the cohort-filtered parquet files for
# downstream splice-event analyses (04-tej-differential-splicing,
# 05-summarize-TEJs/06-generate-tej-psi-matrix.Rmd)
rmats_cache_extra_cols <- list(
  "SE" = c("IncLevel1"),
  "RI" = c("riExonStart_0base", "riExonEnd", "IncLevel1"),
  "A3SS" = c("IncLevel1"),
  "A5SS" = c("IncLevel1")
)
rmats_start_cols <- list(
  "SE" = c("exonStart_0base", "upstreamES", "downstreamES"),
  "RI" = c("upstreamES", "downstreamES"),
  "A3SS" = c("flankingES", "longExonStart_0base", "shortES"),
  "A5SS" = c("flankingES", "longExonStart_0base", "shortES")
)

### Load rMATS files and prepare junction dfs

# For each event type, build the long-form junction table (one row per
# inclusion/skipping junction per event and sample) in row chunks. Every chunk
# is written unfiltered to the event's parquet files for the all-junction CPM
# matrix, and junctions with >= 3 reads are retained for normalization here.
# (Filtering junctions to >= 3 reads also removes every event without any
# junction count >= 3, so no separate event-level filter is needed.)
extraction_chunk_size <- 1e7
jc_list <- list()

for (event in names(rmats_files)) {

  print(glue::glue("Loading {event} rMATS..."))
  rmats <- qs2::qs_read(rmats_files[[event]], nthreads = qs_nthreads)
  setDT(rmats)

  # drop unused columns by reference before any copying
  cache_cols <- c(rmats_keep_cols[[event]], rmats_cache_extra_cols[[event]])
  drop_cols <- setdiff(names(rmats), cache_cols)
  if (length(drop_cols) > 0) rmats[, (drop_cols) := NULL]

  # remove suffix from sample ID and retain cohort samples
  rmats[, sample_id := strip_sample_suffix(sample_id)]
  rmats <- rmats[sample_id %chin% cohort_sample_ids]

  # save cohort-filtered rMATS table (0-based starts, as in the qs2 files)
  print(glue::glue("Saving cohort-filtered {event} rMATS parquet..."))
  arrow::write_parquet(
    rmats,
    file.path(cohort_rmats_dir,
              glue::glue("pbta-cohort-filtered-rmats_{event}.parquet")),
    compression = "zstd"
  )

  # drop columns only needed downstream, and convert start coordinates to
  # one-based
  rmats[, (rmats_cache_extra_cols[[event]]) := NULL]
  start_cols <- rmats_start_cols[[event]]
  rmats[, (start_cols) := lapply(.SD, function(x) x + 1), .SDcols = start_cols]

  starts <- seq(1, nrow(rmats), by = extraction_chunk_size)
  filtered_chunk_list <- list()

  print(glue::glue("Creating {event} junction df in {length(starts)} chunk(s)..."))
  for (i in seq_along(starts)) {
    idx <- starts[[i]]:min(starts[[i]] + extraction_chunk_size - 1, nrow(rmats))
    chunk_junctions <- create_junction_df(rmats[idx], event_type = event)

    # unfiltered junction counts for 02-create-all-pbta-junction-cpm-matrix.R
    arrow::write_parquet(
      chunk_junctions[, .(sample_id, junction, junction_ct)],
      file.path(unfiltered_junction_dir,
                sprintf("%s-%04d.parquet", event, i)),
      compression = "zstd"
    )

    # filter out low junction counts
    filtered_chunk_list[[i]] <- chunk_junctions[junction_ct >= 3]
    rm(chunk_junctions)
  }

  jc_list[[event]] <- rbindlist(filtered_chunk_list)
  rm(rmats, filtered_chunk_list)
  gc()
}

### Normalize junction counts

# merge junction dfs across event types
merged_junction_df <- rbindlist(jc_list)
setorder(merged_junction_df, sample_id, junction)

# Load rMATS input read counts to normalize junction counts
read_cts <- read_tsv(read_file) %>%
  dplyr::mutate(sample_id = str_remove(sample_id, "_[^_]+$"))

# operate on merged junction df in ~10M-row chunks. Chunks are split only
# between samples, so all rows for a sample-junction pair are collapsed
# together in `generate_norm_junction_mat` (the df is sorted by sample_id).
chunk_size = 1e7

sample_runs <- rle(merged_junction_df$sample_id)
sample_chunk_id <- (cumsum(sample_runs$lengths) - sample_runs$lengths) %/% chunk_size + 1
chunk_idx <- split(seq_len(nrow(merged_junction_df)),
                   rep(sample_chunk_id, sample_runs$lengths))
rm(sample_runs, sample_chunk_id)

# create empty list to store junction cpms by chunk
norm_jc_chunk_list <- list()

# loop through chunks
print("Normalizing junction counts...")
system.time({
  for (i in seq_along(chunk_idx)) {

    print(glue::glue("processing chunk {i}..."))

    jc_chunk <- merged_junction_df[chunk_idx[[i]],]

    # run `generate_norm_junction_mat` to obtain desired normalized mean cpm matrix
    norm_jc_chunk_list[[i]] <- generate_norm_junction_mat(jc_chunk,
                                                          read_cts,
                                                          group_col = "sample_id")

  }
})

# merge df list
merged_norm_junction_df <- bind_rows(norm_jc_chunk_list)
rm(merged_junction_df, norm_jc_chunk_list, chunk_idx)
gc()

# create junction annotation df

print("creating junction annotation df...")
system.time({
  junction_annot_df <- rbindlist(lapply(
    jc_list,
    function(jc_df) unique(jc_df[, .(junction, geneSymbol, strand)])
  )) %>%
    unique()

  # separate coordinates into individual columns, splitting each junction once
  junction_annot_df[, c("chr", "up_jc_start", "up_jc_end",
                        "down_jc_start", "down_jc_end") :=
                      tstrsplit(junction, ":|-|_", keep = 1:5)]
})

# save junction annotation
write_tsv(junction_annot_df,
          file.path(results_dir,
                    "junction-annot.tsv.gz"))

# Save merged junction output last; run_module.sh treats its presence as a
# completed run of this script.
arrow::write_parquet(merged_norm_junction_df,
                     norm_junction_file,
                     compression = "zstd")

# print session info
sessionInfo()
