## Extract PBTA normalized junction counts
##
## Ryan Corbett
##
## Jan 2026

# This script performs the following:
# - loads PBTA rMATS files (once per event type) for cohort samples
# - saves cohort-filtered rMATS tables (suffix-free sample IDs, 0-based start
#   coordinates) as parquet files for downstream modules (04, 05), which then
#   do not need to read the full rMATS files
# - pulls splice event junction coordinates and counts
# - saves the unfiltered cohort junction counts by event type, which
#   02-create-all-pbta-junction-cpm-matrix.R uses instead of re-reading the
#   rMATS files
# - normalizes junctions with >= 3 reads against rMATS input reads
# - saves merged, normalized junction expression file and junction annotation

# Load libraries
library(tidyverse)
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

# Set file paths
rmats_files <- list(
  "SE" = file.path(data_dir, "pbta-rmats_merged_raw_SE.parquet"),
  "RI" = file.path(data_dir, "pbta-rmats_merged_raw_RI.parquet"),
  "A3SS" = file.path(data_dir, "pbta-rmats_merged_raw_A3SS.parquet"),
  "A5SS" = file.path(data_dir, "pbta-rmats_merged_raw_A5SS.parquet")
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
#
# Junction IDs are built once per unique event. Sample rows carry integer codes
# for junctions and samples, which are much faster to sort and group than
# strings. Chunk files are written in parallel; set JUNCTION_WORKERS to change
# the number of processes.
extraction_chunk_size <- 1e7
n_workers <- as.integer(Sys.getenv("JUNCTION_WORKERS", unset = "6"))
sample_levels <- sort(unique(cohort_sample_ids), method = "radix")
jc_list <- list()
annot_list <- list()
level_list <- list()

for (event in names(rmats_files)) {

  print(glue::glue("Loading {event} rMATS..."))
  # read used columns only, in the file's column order
  cache_cols <- c(rmats_keep_cols[[event]], rmats_cache_extra_cols[[event]])
  read_cols <- intersect(names(arrow::open_dataset(rmats_files[[event]])$schema),
                         cache_cols)
  rmats <- arrow::read_parquet(rmats_files[[event]],
                               col_select = all_of(read_cols))
  setDT(rmats)

  # remove suffix from sample ID and retain cohort samples
  rmats[, sample_id := strip_sample_suffix(sample_id)]
  rmats <- rmats[sample_id %chin% cohort_sample_ids]

  # save cohort-filtered rMATS table (0-based starts, as in the full rMATS
  # files) in a background process
  print(glue::glue("Saving cohort-filtered {event} rMATS parquet..."))
  cache_job <- parallel::mcparallel({
    arrow::write_parquet(
      rmats,
      file.path(cohort_rmats_dir,
                glue::glue("pbta-cohort-filtered-rmats_{event}.parquet")),
      compression = "zstd"
    )
    TRUE
  })

  # drop columns only needed downstream, and convert start coordinates to
  # one-based
  rmats[, (rmats_cache_extra_cols[[event]]) := NULL]
  start_cols <- rmats_start_cols[[event]]
  rmats[, (start_cols) := lapply(.SD, function(x) as.integer(x) + 1L), .SDcols = start_cols]

  # integer index of each row's splice event, and the junctions of each event
  count_cols <- grep("_count$", rmats_keep_cols[[event]], value = TRUE)
  event_cols <- setdiff(rmats_keep_cols[[event]],
                        c("sample_id", "geneSymbol", count_cols))
  event_idx <- frankv(rmats, cols = event_cols, ties.method = "dense")
  first_row <- which(!duplicated(event_idx))
  # one block of rows per junction type, in the order of count_cols
  event_junctions <- create_junction_df(rmats[first_row], event_type = event)$junction
  junction_levels <- unique(event_junctions)
  jc_codes <- lapply(seq_along(count_cols), function(k) {
    codes <- integer(length(first_row))
    block <- (k - 1L) * length(first_row) + seq_along(first_row)
    codes[event_idx[first_row]] <- chmatch(event_junctions[block], junction_levels)
    codes
  })

  starts <- seq(1, nrow(rmats), by = extraction_chunk_size)
  chunk_rows <- function(i) {
    starts[[i]]:min(starts[[i]] + extraction_chunk_size - 1, nrow(rmats))
  }

  print(glue::glue("Creating {event} junction df in {length(starts)} chunk(s)..."))

  # unfiltered junction counts for 02-create-all-pbta-junction-cpm-matrix.R
  written <- parallel::mclapply(seq_along(starts), function(i) {
    idx <- chunk_rows(i)
    arrow::write_parquet(
      rbindlist(lapply(seq_along(count_cols), function(k) {
        data.table(sample_id = rmats$sample_id[idx],
                   junction = junction_levels[jc_codes[[k]][event_idx[idx]]],
                   junction_ct = rmats[[count_cols[[k]]]][idx])
      })),
      file.path(unfiltered_junction_dir,
                sprintf("%s-%04d.parquet", event, i)),
      compression = "zstd"
    )
    TRUE
  }, mc.cores = n_workers, mc.preschedule = FALSE)
  # a killed process returns NULL and a failed one an error
  if (!all(vapply(written, isTRUE, logical(1)))) {
    stop("Could not write all ", event, " junction files (out of memory? try a ",
         "lower JUNCTION_WORKERS).")
  }

  # filter out low junction counts
  sample_codes <- chmatch(rmats$sample_id, sample_levels)
  jc_df <- rbindlist(lapply(seq_along(starts), function(i) {
    idx <- chunk_rows(i)
    rbindlist(lapply(seq_along(count_cols), function(k) {
      ct <- rmats[[count_cols[[k]]]][idx]
      keep <- which(ct >= 3)
      rows <- idx[keep]
      data.table(sample_id = sample_codes[rows],
                 junction = jc_codes[[k]][event_idx[rows]],
                 junction_ct = ct[keep],
                 geneSymbol = rmats$geneSymbol[rows],
                 strand = rmats$strand[rows])
    }))
  }))

  # gene and strand are only used in the junction annotation
  annot_list[[event]] <- unique(jc_df[, .(junction, geneSymbol, strand)])
  annot_list[[event]][, junction := junction_levels[junction]]
  jc_df[, c("geneSymbol", "strand") := NULL]
  jc_list[[event]] <- jc_df
  level_list[[event]] <- junction_levels

  if (!isTRUE(parallel::mccollect(cache_job)[[1]])) {
    stop("Could not save the cohort-filtered ", event, " rMATS table.")
  }
  rm(rmats, jc_df, jc_codes, event_idx, sample_codes, event_junctions)
  gc()
}

### Normalize junction counts

# merge junction dfs across event types. Junction codes are positions in the
# sorted junction IDs, so sorting by code gives the order of the IDs
all_junction_levels <- sort(unique(unlist(level_list, use.names = FALSE)),
                            method = "radix")
for (event in names(jc_list)) {
  codes <- chmatch(level_list[[event]], all_junction_levels)
  jc_list[[event]][, junction := codes[junction]]
}
merged_junction_df <- rbindlist(jc_list)
rm(jc_list, level_list)
gc()

# Load rMATS input read counts to normalize junction counts
read_cts <- read_tsv(read_file) %>%
  dplyr::mutate(sample_id = str_remove(sample_id, "_[^_]+$"))
stopifnot(!anyDuplicated(read_cts$sample_id))
used_reads <- read_cts$used_read_count[match(sample_levels, read_cts$sample_id)]

print("Normalizing junction counts...")
# A junction can be reported by more than one rMATS event, including events
# annotated to different genes (e.g. a readthrough and its parent gene).
# Keep one row per sample and junction using the max junction count. Gene
# annotations are retained separately in junction-annot.tsv.gz.
merged_norm_junction_df <- merged_junction_df[
  , .(junction_count = max(junction_ct)),
  keyby = .(sample_id, junction)
]
rm(merged_junction_df)
gc()

merged_norm_junction_df[, junction_cpm :=
                          junction_count / used_reads[sample_id] * 1000000]
merged_norm_junction_df <- merged_norm_junction_df[
  , .(junction = all_junction_levels[junction],
      sample_id = sample_levels[sample_id],
      junction_count, junction_cpm)
]
# rows are in sample and junction order; keep sample_id as the table's key
setkey(merged_norm_junction_df, sample_id)
gc()

# create junction annotation df
print("creating junction annotation df...")
junction_annot_df <- unique(rbindlist(annot_list))

# separate coordinates into individual columns, splitting each junction once
junction_annot_df[, c("chr", "up_jc_start", "up_jc_end",
                      "down_jc_start", "down_jc_end") :=
                    tstrsplit(junction, ":|-|_", keep = 1:5)]

# save junction annotation in a background process
annot_job <- parallel::mcparallel({
  write_tsv(junction_annot_df,
            file.path(results_dir,
                      "junction-annot.tsv.gz"))
  TRUE
})

# Save merged junction output under a temporary name and rename it last;
# run_module.sh treats its presence as a completed run of this script.
partial_file <- paste0(norm_junction_file, ".partial")
arrow::write_parquet(merged_norm_junction_df,
                     partial_file,
                     compression = "zstd")
if (!isTRUE(parallel::mccollect(annot_job)[[1]])) {
  stop("Could not save the junction annotation.")
}
invisible(file.rename(partial_file, norm_junction_file))

# print session info
sessionInfo()
