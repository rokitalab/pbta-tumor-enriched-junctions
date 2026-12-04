## Pediatric brain splice event junction & target count matrix generation 
##
## Ryan Corbett
##
## Jan 2026

# This script performs the following:
# - saves cohort-filtered rMATS tables (suffix-free sample IDs, 0-based starts)
#   as parquet in results/ctrl-cohort-filtered-rmats/ for 05-summarize-TEJs
# - loads pediatric brain rMATS files and filters for pediatric brain samples in the control cohort histologies
#   (excluding tumor-infiltrated samples)
# - pulls splice event junction and target coordinates and normalizes against rMATS input reads
# - merges junctions across SE/RI/A3SS/A5SS, keeping the maximum count per sample
#   when a junction is reported by more than one splice event (matches PBTA processing)
# - calculates mean and SD junction normalized counts per brain region

library(tidyverse)
library(qs2)
library(stringr)
library(data.table)

### Set directory paths
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
analysis_dir <- file.path(root_dir, "analyses", "01-ctrl-rmats-processing")
input_dir <- file.path(analysis_dir, "input")
results_dir <- file.path(analysis_dir, "results")

# cohort-filtered rMATS tables (parquet) for downstream modules
ctrl_rmats_dir <- file.path(results_dir, "ctrl-cohort-filtered-rmats")
dir.create(ctrl_rmats_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(analysis_dir, "util", "rmats-processing-functions.R"))

# Set file paths
rmats_files <- list(
  "SE" = file.path(data_dir, "normal_ped_brain-rmats_merged_raw_SE.qs2"),
  "RI" = file.path(data_dir, "normal_ped_brain-rmats_merged_raw_RI.qs2"),
  "A3SS" = file.path(data_dir, "normal_ped_brain-rmats_merged_raw_A3SS.qs2"),
  "A5SS" = file.path(data_dir, "normal_ped_brain-rmats_merged_raw_A5SS.qs2")
)
read_file <- file.path(data_dir,
                       "normal_ped_brain_input_read_counts.tsv")

hist_file <- file.path(data_dir,
                       "ped-normal-brain-histologies.tsv")

# Control cohort histologies; defines the samples included in each control cohort
ctrl_hist_file <- file.path(root_dir, "analyses",
                            "00-create-cohort-histologies",
                            "results",
                            "control-cohort-histologies.tsv")

# Load control cohort histologies and get Pediatric brain sample IDs
pedbrain_ids <- read_tsv(ctrl_hist_file) %>%
  dplyr::filter(cohort == "Pediatric brain") %>%
  pull(sample_id)

# Load hist and filter for control samples
hist <- read_tsv(hist_file) %>%
  dplyr::filter(sample_id %in% pedbrain_ids) %>%
  # only need sample ID, primary_site columns
  dplyr::select(sample_id, primary_site)

# create empty lists to store PSI matrices and per-sample junction tables
psi_list <- list()
junction_list <- list()

for (event in names(rmats_files)) {
  
  print(glue::glue("Loading {event} rMATS..."))
  
  # Load rMATS results, update sample ID, filter for control samples, and
  # convert start coordinates to one-based
  rmats_df <- load_rmats(rmats_files[[event]],
                         event_type = event,
                         sample_ids = hist$sample_id,
                         cache_file = file.path(ctrl_rmats_dir,
                                                glue::glue("normal_ped_brain-cohort-filtered-rmats_{event}.parquet")))
  
  # create average psi matrix (splice event ids x subgroups)
  psi_list[[event]] <- summarize_psi(create_psi_df(rmats_df, event_type = event),
                                     hist = hist,
                                     id_col = "sample_id",
                                     group_col = "primary_site") %>%
    dplyr::mutate(splicing_case = event)
  
  # Define junction IDs and build the long-form junction table (one row per
  # sample x junction)
  junction_list[[event]] <- create_junction_df(define_junctions_targets(rmats_df,
                                                                        event_type = event),
                                               event_type = event)
  
  rm(rmats_df)
  gc()
  
}

# Merge junctions across event types. Junctions reported by more than one
# splice event are collapsed to the maximum count per sample
merged_junction_df <- rbindlist(junction_list, use.names = TRUE)
rm(junction_list)

read_cts <- read_tsv(read_file) %>%
  dplyr::mutate(sample_id = sub("_.*", "", sample_id))

# generate mean junction CPM and CPM SD matrices
junction_mats <- generate_junction_mats(merged_junction_df,
                                        read_cts,
                                        hist,
                                        group_col = "primary_site",
                                        id_col = "sample_id")

# Save merged junction output
arrow::write_parquet(junction_mats$ct,
             file.path(results_dir,
                       "normal-pedbrain-merged-norm-junction-ct-mat.parquet"),
             compression = "zstd")

arrow::write_parquet(junction_mats$sd,
             file.path(results_dir,
                       "normal-pedbrain-merged-norm-junction-sd-mat.parquet"),
             compression = "zstd")

# Merge PSI matrices 
merged_psi_mat <- bind_rows(psi_list) %>%
  dplyr::select(splice_id, splicing_case, everything())

arrow::write_parquet(merged_psi_mat,
             file.path(results_dir,
                       "normal-pedbrain-merged-psi-mat.parquet"),
             compression = "zstd")

# print session info
sessionInfo()
