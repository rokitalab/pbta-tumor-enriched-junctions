## Evo-Devo splice event junction & target count matrix generation 
##
## Ryan Corbett
##
## Jan 2026

# This script performs the following:
# - saves cohort-filtered rMATS tables (suffix-free sample IDs, 0-based starts)
#   as parquet in results/ctrl-cohort-filtered-rmats/ for 05-summarize-TEJs
# - loads Evo-Devo rMATS files and filters for Evo-devo samples in the control cohort histologies
#   (forebrain/hindbrain, excluding middle adult and elderly life stages)
# - pulls splice event junction and target coordinates and normalizes against rMATS input reads
# - merges junctions across SE/RI/A3SS/A5SS, keeping the maximum count per sample
#   when a junction is reported by more than one splice event (matches PBTA processing)
# - calculates mean and SD matrices across postnatal samples within brain regions
#   and separately by brain region and postnatal stage
# - calculates prenatal brain matrices grouped by region and developmental stage:
#   4-5 PCW early embryonic, 6-7 PCW late embryonic, 8-12 PCW early fetal,
#   13-16 PCW early mid-fetal, and 17-19 PCW late mid-fetal
# - fills sample junction values that rMATS did not report from STAR junction
#   counts (normalized against the same rMATS input reads and scaled
#   per sample to the rMATS scale; 0 when STAR has no
#   reads), so every sample contributes to every junction's summary. Writes
#   STAR fill diagnostics to results/star-fill-diagnostics/
# - fills (unless CTRL_PSI_STAR_FILL=FALSE) SE/A3SS/A5SS sample PSIs with
#   no rMATS PSI with STAR junction-count PSIs (>= CTRL_PSI_STAR_MIN_READS
#   STAR reads, default 8) before summarizing; writes STAR PSI fill
#   diagnostics to results/star-psi-fill-diagnostics/

library(tidyverse)
library(stringr)
library(data.table)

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

# Set file paths
rmats_files <- list(
  "SE" = file.path(data_dir, "evodevo-rmats_merged_raw_SE.parquet"),
  "RI" = file.path(data_dir, "evodevo-rmats_merged_raw_RI.parquet"),
  "A3SS" = file.path(data_dir, "evodevo-rmats_merged_raw_A3SS.parquet"),
  "A5SS" = file.path(data_dir, "evodevo-rmats_merged_raw_A5SS.parquet")
)
read_file <- file.path(data_dir,
                       "evodevo_input_read_counts.tsv")

# STAR junction counts for control cohort samples
control_sj_file <- file.path(data_dir,
                             "SJ.merged.control-cohort.parquet")

hist_file <- file.path(data_dir,
                       "evodevo-histologies.tsv")

# Control cohort histologies; defines the samples included in each control cohort
ctrl_hist_file <- file.path(root_dir, "analyses",
                            "00-create-cohort-histologies",
                            "results",
                            "control-cohort-histologies.tsv")

# Load control cohort histologies and get Evo-devo sample IDs
evodevo_ids <- read_tsv(ctrl_hist_file) %>%
  dplyr::filter(cohort == "Evo-devo") %>%
  pull(sample_id)

# Load evodevo hist, filter for control samples, and define sample groupings
evodevo_hist <- read_tsv(hist_file) %>%
  dplyr::filter(Kids_First_Biospecimen_ID %in% evodevo_ids) %>%
  # Extract gestational age only for prenatal samples and assign developmental-stage bins.
  dplyr::mutate(
    weeks_post_conception = case_when(
      grepl("Week Post Conception", pathology_free_text_diagnosis) ~
        readr::parse_number(pathology_free_text_diagnosis),
      TRUE ~ NA_real_
    ),
    prenatal_week_bin = case_when(
      dplyr::between(weeks_post_conception, 4, 5) ~ "4-5pcw_early_embryonic",
      dplyr::between(weeks_post_conception, 6, 7) ~ "6-7pcw_late_embryonic",
      dplyr::between(weeks_post_conception, 8, 12) ~ "8-12pcw_early_fetal",
      dplyr::between(weeks_post_conception, 13, 16) ~ "13-16pcw_early_midfetal",
      dplyr::between(weeks_post_conception, 17, 19) ~ "17-19pcw_late_midfetal",
      TRUE ~ NA_character_
    ),
    evodevo_prenatal_week_group = if_else(
      !is.na(prenatal_week_bin),
      str_c(primary_site, prenatal_week_bin, sep = "-"),
      NA_character_
    ),
    evodevo_postnatal_group = if_else(
      !grepl("Conception", pathology_free_text_diagnosis),
      primary_site,
      NA_character_
    ),
    evodevo_postnatal_stage_group = if_else(
      !grepl("Conception", pathology_free_text_diagnosis),
      str_c(primary_site, pathology_free_text_diagnosis, sep = "-"),
      NA_character_
    )
  ) %>%
  # Retain a derived metadata file without altering the source metadata.
  {readr::write_tsv(., file.path(results_dir,
                                 "evodevo-brain-prenatal-week-binned-metadata.tsv")); .} %>%
  # Retain the sample ID and the requested matrix groupings.
  dplyr::select(Kids_First_Biospecimen_ID, evodevo_postnatal_group,
                evodevo_postnatal_stage_group,
                evodevo_prenatal_week_group)

# Prenatal samples only; used for matrices grouped by brain region and developmental stage.
evodevo_prenatal_hist <- evodevo_hist %>%
  dplyr::filter(!is.na(evodevo_prenatal_week_group))
evodevo_postnatal_hist <- evodevo_hist %>%
  dplyr::filter(!is.na(evodevo_postnatal_group)) %>%
  dplyr::mutate(
    postnatal_region = sub("-.*", "", evodevo_postnatal_group)
  )

# Load STAR junction counts (used to fill missing rMATS junction values, and
# PSIs when the STAR PSI fill is on)
print("Loading STAR junction counts for Evo-devo samples...")
star_df <- load_star_junctions(control_sj_file,
                               sample_ids = evodevo_hist$Kids_First_Biospecimen_ID)

# create empty lists to store PSI matrices, STAR PSI fill diagnostics and
# per-sample junction tables
psi_fill_diag <- list()
postnatal_stage_psi_list <- list()
collapsed_postnatal_psi_list <- list()
prenatal_week_psi_list <- list()
junction_list <- list()

for (event in names(rmats_files)) {
  
  print(glue::glue("Loading {event} rMATS..."))
  
  # Load rMATS results, update sample ID, filter for evo-devo control samples,
  # and convert start coordinates to one-based
  rmats_df <- load_rmats(rmats_files[[event]],
                         event_type = event,
                         sample_ids = evodevo_hist$Kids_First_Biospecimen_ID,
                         cache_file = file.path(ctrl_rmats_dir,
                                                glue::glue("evodevo-cohort-filtered-rmats_{event}.parquet")))
  # A3SS/A5SS PSI = long / (long + short) (see apply_psi_definition())
  rmats_df <- apply_psi_definition(rmats_df, event)
  
  # Build long-form PSI table once, then summarize for each grouping
  psi_df <- create_psi_df(rmats_df, event_type = event)

  # optionally fill PSIs of samples without an rMATS PSI from STAR (all three groupings)
  psi_fill <- add_star_psi_fill(psi_df, rmats_df, event,
                                sample_ids = evodevo_hist$Kids_First_Biospecimen_ID,
                                star_df = star_df, settings = psi_star_fill)
  psi_fill_diag[[event]] <- psi_fill$diag
  psi_df <- psi_fill$psi_df
  rm(psi_fill)
  
  # mean PSI across postnatal samples within brain region AND developmental
  # stage, matching the "-stage-" junction CPM matrices below.
  # This groups on evodevo_postnatal_stage_group, not evodevo_postnatal_group:
  # the latter is primary_site alone (no stage), so grouping on it returns the
  # same Forebrain/Hindbrain matrix the collapsed grouping already produces.
  postnatal_stage_psi_list[[event]] <- summarize_psi(psi_df,
                                               hist = evodevo_postnatal_hist,
                                               id_col = "Kids_First_Biospecimen_ID",
                                               group_col = "evodevo_postnatal_stage_group") %>%
    dplyr::mutate(splicing_case = event)
  
  # mean PSI across all postnatal samples within each broad brain region
  # (a single Forebrain and Hindbrain value per event, rather than separate
  # values for each postnatal developmental stage)
  collapsed_postnatal_psi_list[[event]] <- summarize_psi(psi_df,
                                                         hist = evodevo_postnatal_hist,
                                                         id_col = "Kids_First_Biospecimen_ID",
                                                         group_col = "postnatal_region") %>%
    dplyr::mutate(splicing_case = event)
  
  # median PSI for prenatal samples by region and developmental stage
  prenatal_week_psi_list[[event]] <- summarize_psi(psi_df,
                                                   hist = evodevo_prenatal_hist,
                                                   id_col = "Kids_First_Biospecimen_ID",
                                                   group_col = "evodevo_prenatal_week_group",
                                                   summary_fun = "median") %>%
    dplyr::mutate(splicing_case = event)
  
  rm(psi_df)
  
  # Define junction IDs and build the long-form junction table (one row per
  # sample x junction)
  junction_list[[event]] <- create_junction_df(define_junctions_targets(rmats_df,
                                                                        event_type = event),
                                               event_type = event)
  
  rm(rmats_df)
  gc()
  
}

# Merge junctions across event types
merged_junction_df <- rbindlist(junction_list, use.names = TRUE)
rm(junction_list)

evodevo_read_cts <- read_tsv(read_file) %>%
  dplyr::mutate(sample_id = sub("_.*", "", sample_id))

# Junction CPM matrix groupings: grouping column, sample histology, summary
# function, and output file prefix
junction_groupings <- list(
  "postnatal" = list(group_col = "evodevo_postnatal_group",
                     hist = evodevo_postnatal_hist,
                     summary_fun = "mean", star_fill = cpm_star_fill_on(),
                     prefix = "evodevo-merged-postnatal"),
  "postnatal_stage" = list(group_col = "evodevo_postnatal_stage_group",
                           hist = evodevo_postnatal_hist,
                           summary_fun = "mean", star_fill = cpm_star_fill_on(),
                           prefix = "evodevo-merged-postnatal-stage"),
  "prenatal_week" = list(group_col = "evodevo_prenatal_week_group",
                         hist = evodevo_prenatal_hist,
                         summary_fun = "median", star_fill = cpm_star_fill_on(),
                         prefix = "evodevo-merged-prenatal-week-binned")
)

# Collapse junctions reported by more than one splice event to the maximum
# count per sample, calculate per-sample CPM once for all groupings, fill
# missing values from STAR, and summarize (in junction chunks)
print("Generating junction CPM matrices...")
junction_mats <- summarize_junction_sets_in_chunks(merged_junction_df,
                                                   read_cts = evodevo_read_cts,
                                                   sample_sets = junction_groupings,
                                                   id_col = "Kids_First_Biospecimen_ID",
                                                   star_df = star_df)
rm(merged_junction_df, star_df)
gc()

# Save mean (postnatal) or median (prenatal) junction CPM and CPM SD matrices
for (grouping in names(junction_groupings)) {

  prefix <- junction_groupings[[grouping]]$prefix

  arrow::write_parquet(junction_mats[[grouping]]$ct,
                       file.path(results_dir,
                                 glue::glue("{prefix}-norm-junction-ct-mat.parquet")),
                       compression = "zstd")

  arrow::write_parquet(junction_mats[[grouping]]$sd,
                       file.path(results_dir,
                                 glue::glue("{prefix}-norm-junction-sd-mat.parquet")),
                       compression = "zstd")

  write_star_fill_diagnostics(junction_mats[[grouping]]$diag,
                              prefix = prefix,
                              out_dir = star_diag_dir)

}

rm(junction_mats)
gc()

# Save STAR PSI fill diagnostics
if (psi_star_fill$on) {
  write_star_psi_fill_diagnostics(compact(psi_fill_diag),
                                  prefix = "evodevo",
                                  out_dir = psi_star_fill$diag_dir)
}

# Merge and save PSI matrices
# The three PSI matrices mirror the three junction CPM groupings above:
#   collapsed  <-> evodevo-merged-postnatal-norm-junction-*        (region)
#   stage      <-> evodevo-merged-postnatal-stage-norm-junction-*  (region-stage)
#   prenatal   <-> evodevo-merged-prenatal-week-binned-norm-junction-*
psi_outputs <- list(
  "evodevo-merged-postnatal-stage-psi-mat.parquet" = postnatal_stage_psi_list,
  "evodevo-merged-postnatal-collapsed-psi-mat.parquet" = collapsed_postnatal_psi_list,
  "evodevo-merged-prenatal-week-binned-psi-mat.parquet" = prenatal_week_psi_list
)

for (psi_file in names(psi_outputs)) {
  
  merged_psi_mat <- bind_rows(psi_outputs[[psi_file]]) %>%
    dplyr::select(splice_id, splicing_case, everything())
  
  arrow::write_parquet(merged_psi_mat,
                       file.path(results_dir, psi_file),
                       compression = "zstd")
  
}

# print session info
sessionInfo()
