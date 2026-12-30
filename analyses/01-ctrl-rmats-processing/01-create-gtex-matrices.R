## GTEx splice event junction & target count matrix generation
##
## Ryan Corbett
##
## Jan 2026

# This script performs the following:
# - saves cohort-filtered rMATS tables (suffix-free sample IDs, 0-based starts)
#   as parquet in results/ctrl-cohort-filtered-rmats/ for 05-summarize-TEJs
# - loads GTEx rMATS files and filters for GTEx samples in the control cohort histologies
#   and GTEx non-brain sample metadata (participants <40 years old, excluding samples removed in v10):
#     - brain samples (control-cohort-histologies.tsv), summarized by brain region (`gtex_subgroup`)
#     - non-brain samples (gtex-non-brain-sample-metadata.tsv), summarized by tissue (`gtex_group`),
#       with "Cells" split into its subgroups (`gtex_subgroup`: cultured fibroblasts,
#       EBV-transformed lymphocytes)
# - calculates separate brain and non-brain mean PSI matrices
# - pulls splice event junction coordinates (in row chunks) and normalizes against rMATS input reads
# - merges junctions across SE/RI/A3SS/A5SS, keeping the maximum count per sample
#   when a junction is reported by more than one splice event (matches PBTA processing)
# - fills brain sample junction values that rMATS did not report from STAR
#   junction counts (normalized against the same rMATS input reads and scaled
#   per sample to the rMATS scale; 0 when STAR has no reads), so every brain
#   sample contributes to every junction's mean and SD. Non-brain samples are not in the control STAR file and keep
#   rMATS-only values. Writes STAR fill diagnostics to results/star-fill-diagnostics/
# - calculates separate brain and non-brain mean and SD junction CPM matrices
# - output files are prefixed "gtex-brain-" or "gtex-nonbrain-"
# - fills (unless CTRL_PSI_STAR_FILL=FALSE) SE/A3SS/A5SS brain sample PSIs with
#   no rMATS PSI with STAR junction-count PSIs (>= CTRL_PSI_STAR_MIN_READS
#   STAR reads, default 8) before summarizing; writes STAR PSI fill
#   diagnostics to results/star-psi-fill-diagnostics/

library(tidyverse)
library(stringr)
library(data.table)

# use 75% of the cores for data.table operations (default is 50%). Its sorts slow
# down several-fold when they have to share cores, so leave some for the
# background cache file writes and the module's other scripts
setDTthreads(percent = 75)

### Set directory paths
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
analysis_dir <- file.path(root_dir, "analyses", "01-ctrl-rmats-processing")
input_dir <- file.path(analysis_dir, "input")
# CTRL_RESULTS_DIR redirects outputs (e.g. for a test run)
results_dir <- Sys.getenv("CTRL_RESULTS_DIR", unset = file.path(analysis_dir, "results"))
star_diag_dir <- file.path(results_dir, "star-fill-diagnostics")

# cohort-filtered rMATS tables (parquet) for downstream modules
ctrl_rmats_dir <- file.path(results_dir, "ctrl-cohort-filtered-rmats")
dir.create(ctrl_rmats_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(analysis_dir, "util", "rmats-processing-functions.R"))
source(file.path(analysis_dir, "util", "star-junction-functions.R"))

# STAR PSI fill (on unless CTRL_PSI_STAR_FILL=FALSE; see psi_star_fill_settings())
psi_star_fill <- psi_star_fill_settings(results_dir)

# Number of rMATS rows processed at a time during junction extraction, and
# number of junctions summarized at a time when building CPM matrices
rmats_chunk_size <- 1e7
junction_chunk_size <- 1e5

# Set file paths
gtex_rmats_files <- list(
  "SE" = file.path(data_dir, "gtex-rmats_merged_raw_SE.parquet"),
  "RI" = file.path(data_dir, "gtex-rmats_merged_raw_RI.parquet"),
  "A3SS" = file.path(data_dir, "gtex-rmats_merged_raw_A3SS.parquet"),
  "A5SS" = file.path(data_dir, "gtex-rmats_merged_raw_A5SS.parquet")
)
gtex_read_file <- file.path(data_dir,
                            "gtex_input_read_counts.tsv")

# STAR junction counts for control cohort samples
control_sj_file <- file.path(data_dir,
                             "SJ.merged.control-cohort.parquet")

# GTEx metadata
hist_file <- file.path(data_dir,
                       "histologies.tsv")

# Control cohort histologies; defines the samples included in each control cohort
ctrl_hist_file <- file.path(root_dir, "analyses",
                            "00-create-cohort-histologies",
                            "results",
                            "control-cohort-histologies.tsv")

# GTEx non-brain sample metadata; defines the non-brain samples to include
gtex_nonbrain_meta_file <- file.path(root_dir, "analyses",
                                     "00-create-cohort-histologies",
                                     "results",
                                     "gtex-non-brain-sample-metadata.tsv")

# Load control cohort histologies and get GTEx brain sample IDs
gtex_brain_ids <- read_tsv(ctrl_hist_file) %>%
  dplyr::filter(cohort == "GTEx") %>%
  pull(sample_id)

# Load GTEx non-brain sample metadata and get sample IDs
gtex_nonbrain_ids <- read_tsv(gtex_nonbrain_meta_file) %>%
  pull(sample_id)

# Load OPC hist and get grouping columns for GTEx control samples
gtex_hist <- read_tsv(hist_file) %>%
  dplyr::filter(Kids_First_Biospecimen_ID %in% c(gtex_brain_ids, gtex_nonbrain_ids))

# brain samples are summarized by brain region
gtex_brain_under40_hist <- gtex_hist %>%
  dplyr::filter(Kids_First_Biospecimen_ID %in% gtex_brain_ids) %>%
  dplyr::select(Kids_First_Biospecimen_ID, gtex_subgroup)

# non-brain samples are summarized by tissue group; "Cells" is split into its
# subgroups (cultured fibroblasts, EBV-transformed lymphocytes)
gtex_nonbrain_under40_hist <- gtex_hist %>%
  dplyr::filter(Kids_First_Biospecimen_ID %in% gtex_nonbrain_ids) %>%
  dplyr::mutate(nonbrain_group = if_else(gtex_group == "Cells",
                                         gtex_subgroup, gtex_group)) %>%
  dplyr::select(Kids_First_Biospecimen_ID, nonbrain_group)

# Sample sets for PSI and junction matrices: histology, grouping column, and output file prefix
sample_sets <- list(
  "brain" = list(hist = as.data.table(gtex_brain_under40_hist),
                 group_col = "gtex_subgroup",
                 prefix = "gtex-brain",
                 star_fill = cpm_star_fill_on()),
  "nonbrain" = list(hist = as.data.table(gtex_nonbrain_under40_hist),
                    group_col = "nonbrain_group",
                    prefix = "gtex-nonbrain",
                    star_fill = FALSE)
)

all_gtex_ids <- c(gtex_brain_ids, gtex_nonbrain_ids)

# Load STAR junction counts for brain samples (used to fill missing rMATS
# junction values, and brain PSIs when the STAR PSI fill is on)
print("Loading STAR junction counts for GTEx brain samples...")
star_df <- load_star_junctions(control_sj_file, sample_ids = gtex_brain_ids)

# create empty lists to store PSI matrices (by sample set), STAR PSI fill
# diagnostics and per-sample junction tables (by event)
psi_list <- lapply(sample_sets, function(x) list())
psi_fill_diag <- list()
junction_list <- list()

for (event in names(gtex_rmats_files)) {

  print(glue::glue("Loading {event} rMATS..."))

  # Load rMATS results, update sample ID, filter for brain and non-brain
  # control samples, and convert start coordinates to one-based
  rmats_df <- load_rmats(gtex_rmats_files[[event]],
                         event_type = event,
                         sample_ids = all_gtex_ids,
                         cache_file = file.path(ctrl_rmats_dir,
                                                glue::glue("gtex-cohort-filtered-rmats_{event}.parquet")),
                         cache_in_background = TRUE)
  # A3SS/A5SS PSI = long / (long + short) (see apply_psi_definition())
  rmats_df <- apply_psi_definition(rmats_df, event)

  # order rows by splice event once; used for PSIs and junctions
  event_idx <- rmats_event_index(rmats_df, event)

  # Build long-form PSI table once, then create average psi matrices
  # (splice event ids x groups) for each sample set
  psi_df <- create_psi_df(rmats_df, event_type = event, event_idx = event_idx)

  # optionally fill brain sample PSIs without an rMATS PSI from STAR; the
  # appended rows are brain samples only, so non-brain summaries are unchanged
  psi_fill <- add_star_psi_fill(psi_df, rmats_df, event, sample_ids = gtex_brain_ids,
                                star_df = star_df, settings = psi_star_fill,
                                event_idx = event_idx)
  psi_fill_diag[[event]] <- psi_fill$diag

  for (set in names(sample_sets)) {
    psi_list[[set]][[event]] <- summarize_psi(if (isTRUE(sample_sets[[set]]$star_fill)) psi_fill$psi_df else psi_df,
                                              hist = sample_sets[[set]]$hist,
                                              id_col = "Kids_First_Biospecimen_ID",
                                              group_col = sample_sets[[set]]$group_col) %>%
      dplyr::mutate(splicing_case = event)
  }

  rm(psi_df, psi_fill)

  # Define junction IDs and build the long-form junction table (one row per
  # sample x junction), processing the rMATS rows in chunks
  event_junction_df <- extract_junctions_in_chunks(rmats_df,
                                                   event_type = event,
                                                   chunk_size = rmats_chunk_size,
                                                   event_idx = event_idx)

  rm(rmats_df, event_idx)
  gc()

  # keep one junction table for all samples; sample sets are separated when
  # summarizing, so per-sample CPM is calculated once for all samples
  junction_list[[event]] <- event_junction_df
  rm(event_junction_df)
  wait_for_cache_files()
  gc()

}

# Load rMATS input read counts
gtex_read_cts <- read_tsv(gtex_read_file) %>%
  dplyr::mutate(sample_id = sub("_.*", "", sample_id))

# Merge junctions across event types. Junctions reported by more than one
# splice event are collapsed to the maximum count per sample
merged_junction_df <- rbindlist(junction_list, use.names = TRUE)
rm(junction_list)
gc()

# Calculate per-sample CPM once (in junction chunks) and generate mean and SD
# junction CPM matrices separately for each sample set
print("Generating brain and non-brain mean and SD junction CPM matrices...")
junction_mats <- summarize_junction_sets_in_chunks(merged_junction_df,
                                                   read_cts = gtex_read_cts,
                                                   sample_sets = sample_sets,
                                                   id_col = "Kids_First_Biospecimen_ID",
                                                   junction_chunk_size = junction_chunk_size,
                                                   star_df = star_df)
rm(merged_junction_df, star_df)
gc()

for (set in names(sample_sets)) {

  arrow::write_parquet(junction_mats[[set]]$ct,
                       file.path(results_dir,
                                 glue::glue("{sample_sets[[set]]$prefix}-merged-norm-junction-ct-mat.parquet")),
                       compression = "zstd")

  arrow::write_parquet(junction_mats[[set]]$sd,
                       file.path(results_dir,
                                 glue::glue("{sample_sets[[set]]$prefix}-merged-norm-junction-sd-mat.parquet")),
                       compression = "zstd")

  if (!is.null(junction_mats[[set]]$diag)) {
    write_star_fill_diagnostics(junction_mats[[set]]$diag,
                                prefix = sample_sets[[set]]$prefix,
                                out_dir = star_diag_dir)
  }

}

rm(junction_mats)
gc()

# Save STAR PSI fill diagnostics (brain samples)
if (psi_star_fill$on) {
  write_star_psi_fill_diagnostics(compact(psi_fill_diag),
                                  prefix = "gtex-brain",
                                  out_dir = psi_star_fill$diag_dir)
}

# Merge and save PSI matrices for each sample set
for (set in names(sample_sets)) {

  merged_psi_mat <- rbindlist(psi_list[[set]], use.names = TRUE, fill = TRUE) %>%
    dplyr::select(splice_id, splicing_case, everything())

  arrow::write_parquet(merged_psi_mat,
                       file.path(results_dir,
                                 glue::glue("{sample_sets[[set]]$prefix}-merged-psi-mat.parquet")),
                       compression = "zstd")

}

# Print session info
sessionInfo()
