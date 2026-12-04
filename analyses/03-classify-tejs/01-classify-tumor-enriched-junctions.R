## Identify tumor-enriched junctions in PBTA
##
## Ryan Corbett
##
## Jan 2025
## Revised Aug 2026

# This script loads PBTA splice junction counts and compares to normalized GTEx, Evo-devo and pediatric brain counts to identify tumor-enriched junctions

# Load libraries
library(tidyverse)

### Set directory paths
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
analysis_dir <- file.path(root_dir, "analyses", "03-classify-tejs")
results_dir <- file.path(analysis_dir, "results")

if (!dir.exists(results_dir)) {
    dir.create(results_dir)
}

source(file.path(analysis_dir, "util", "other-functions.R"))

## file paths

# PBTA
pbta_junction_file <- file.path(root_dir, "analyses",
                                "02-pbta-junction-processing",
                                "results",
                                "pbta-merged-norm-batch-corrected-junction-cts.parquet")

control_sj_file <- file.path(data_dir,
                             "SJ.merged.control-cohort.tsv.gz")

# GTEx
gtex_junction_mat_file <- file.path(root_dir, "analyses",
                                    "01-ctrl-rmats-processing",
                                    "results",
                                    "gtex-brain-merged-norm-junction-ct-mat.parquet")
gtex_junction_sd_file <- file.path(root_dir, "analyses",
                                   "01-ctrl-rmats-processing",
                                   "results",
                                   "gtex-brain-merged-norm-junction-sd-mat.parquet")

# Evo-devo postnatal brain (collapsed to forebrain and hindbrain reference groups)
evodevo_junction_mat_file <- file.path(root_dir, "analyses",
                                       "01-ctrl-rmats-processing",
                                       "results",
                                       "evodevo-merged-postnatal-norm-junction-ct-mat.parquet")
evodevo_junction_sd_file <- file.path(root_dir, "analyses",
                                      "01-ctrl-rmats-processing",
                                      "results",
                                      "evodevo-merged-postnatal-norm-junction-sd-mat.parquet")

# pediatric normal brain
pedbrain_junction_mat_file <- file.path(root_dir, "analyses",
                                        "01-ctrl-rmats-processing",
                                        "results",
                                        "normal-pedbrain-merged-norm-junction-ct-mat.parquet")
pedbrain_junction_sd_file <- file.path(root_dir, "analyses",
                                       "01-ctrl-rmats-processing",
                                       "results",
                                       "normal-pedbrain-merged-norm-junction-sd-mat.parquet")

## Wrangle data

print("Loading PBTA junctions...")
# junction and sample_id are loaded as factors so that all row-level lookups
# below operate on integer codes. Junction-level quantities are computed once
# per distinct junction (factor level) and mapped back to rows by code.
pbta_junction_df <- read_parquet_as_factors(pbta_junction_file,
                                            c("junction", "sample_id"))

jc_levels <- levels(pbta_junction_df$junction)
jc_code <- as.integer(pbta_junction_df$junction)
sample_code <- as.integer(pbta_junction_df$sample_id)
n_sample_levels <- nlevels(pbta_junction_df$sample_id)

# Define the novel-junction prevalence cutoff for the cohort currently being
# surveyed. A junction must occur in fewer than 25% of retained samples.
n_samples_surveyed <- sum(tabulate(sample_code, nbins = n_sample_levels) > 0)
novel_junction_sample_cutoff <- 0.25 * n_samples_surveyed

print(glue::glue("Loaded {n_samples_surveyed} PBTA samples and ",
                 "{nrow(pbta_junction_df)} PBTA junction rows."))

# Splice boundary (intron) for each distinct junction. Junctions sharing a
# boundary share an integer boundary code. The chromosome is part of the
# boundary: the same coordinate pair occurs on more than one chromosome (the
# X/Y pseudoautosomal regions share coordinates in GRCh38), and those are
# distinct boundaries that must not be matched to each other.
jc_boundary <- paste0(sub(":.*", "", jc_levels), ":",
                      sub(".*-(.*)-.*", "\\1", jc_levels))
jc_boundary_code <- match(jc_boundary, unique(jc_boundary))

# Load ctrl matrices

# GTEx mean cpms
print("Loading control matrices...")
gtex_junction_mat <- arrow::read_parquet(gtex_junction_mat_file) %>%
  # add "mean_" prefix to distinguish from cpm sd
  rename_with(
    ~ paste0("mean_cpm_", .x),
    -junction
  )

# GTEx sd cpms
gtex_sd_mat <- arrow::read_parquet(gtex_junction_sd_file) %>%
  # add "sd_ prefix
  rename_with(
    ~ paste0("sd_cpm_", .x),
    -junction
  )

# The Evo-Devo matrices are already collapsed across postnatal stages within
# each brain region, so load their Forebrain/Hindbrain summaries directly.
evodevo_junction_mat <- arrow::read_parquet(evodevo_junction_mat_file) %>%
  rename_with(~ paste0("mean_cpm_", .x), -junction)
evodevo_sd_mat <- arrow::read_parquet(evodevo_junction_sd_file) %>%
  rename_with(~ paste0("sd_cpm_", .x), -junction)

# Normal ped brain
pedbrain_junction_mat <- arrow::read_parquet(pedbrain_junction_mat_file) %>%
  rename_with(
    ~ paste0("mean_cpm_", .x),
    -junction
  )

pedbrain_sd_mat <- arrow::read_parquet(pedbrain_junction_sd_file) %>%
  rename_with(
    ~ paste0("sd_cpm_", .x),
    -junction
  )

# merge control mean cpm matrices
ctrl_junction_mat <- gtex_junction_mat %>%
  full_join(evodevo_junction_mat) %>%
  full_join(pedbrain_junction_mat)

# Filter out junctions with mean CPM >= 10 in any control group.
keep_cols <- !grepl("junction", colnames(ctrl_junction_mat))

ctrl_junction_mat <- ctrl_junction_mat[
  rowSums(
    as.data.frame(ctrl_junction_mat)[, keep_cols, drop = FALSE] >= 10,
    na.rm = TRUE
  ) == 0,
]

# merge control sd cpm matrices
ctrl_sd_mat <- gtex_sd_mat %>%
  full_join(evodevo_sd_mat) %>%
  full_join(pedbrain_sd_mat)

if (anyDuplicated(ctrl_junction_mat$junction) ||
    anyDuplicated(ctrl_sd_mat$junction)) {
  stop("Control mean/SD matrices must contain one row per junction.")
}

# Align control mean and SD values to the PBTA junction levels once, so each
# chunk can look them up by integer junction code instead of joining.
ctrl_mean_idx <- match(jc_levels, ctrl_junction_mat$junction)
ctrl_sd_idx <- match(jc_levels, ctrl_sd_mat$junction)

cpm_cols <- grep("^mean_cpm_", names(ctrl_junction_mat), value = TRUE)
sd_cols <- sub("^mean_cpm_", "sd_cpm_", cpm_cols)
if (!all(sd_cols %in% names(ctrl_sd_mat))) {
  stop("Every control mean CPM column must have a matching SD column.")
}

ctrl_mean_by_jc <- lapply(cpm_cols, function(col) ctrl_junction_mat[[col]][ctrl_mean_idx])
ctrl_sd_by_jc <- lapply(sd_cols, function(col) ctrl_sd_mat[[col]][ctrl_sd_idx])

# Maximum control mean CPM depends only on the junction.
max_ctrl_cpm_by_jc <- rep(-Inf, length(jc_levels))
for (j in seq_along(cpm_cols)) {
  max_ctrl_cpm_by_jc <- pmax(max_ctrl_cpm_by_jc, ctrl_mean_by_jc[[j]], na.rm = TRUE)
}

print("Filtering PBTA junctions...")
# PBTA rows whose junction passed the control mean CPM filter.
sub_rows <- which(!is.na(ctrl_mean_idx)[jc_code])

# Tumor-enriched calculations are run in ~10M-row chunks. Whole splice
# boundaries are assigned to chunks (round-robin by boundary code), so every
# row sharing a sample and boundary is evaluated in the same chunk and the
# non-specific boundary exclusion below is complete.
chunk_size <- 1e7
n_chunks <- max(1L, ceiling(length(sub_rows) / chunk_size))
jc_chunk_id <- jc_boundary_code %% n_chunks + 1L
row_chunk_idx <- split(sub_rows, jc_chunk_id[jc_code[sub_rows]])
rm(sub_rows)

# Integer key identifying a sample-boundary pair (exact in double precision).
n_boundaries <- max(jc_boundary_code)
sample_boundary_key <- function(rows, codes) {
  (sample_code[rows] - 1) * n_boundaries + jc_boundary_code[codes]
}

# create empty list to store chunk results
enr_jc_list <- list()

#loop through chunks to assess for junction enrichment
print("Classifying tumor-enriched junctions...")
for (i in seq_along(row_chunk_idx)) {

  print(glue::glue("Processing chunk {i}..."))

  rows <- row_chunk_idx[[i]]
  codes <- jc_code[rows]
  junction_cpm <- pbta_junction_df$junction_cpm[rows]

  # Calculate summary metrics without retaining a separate SNR column for
  # every control group.
  max_control_cpm <- max_ctrl_cpm_by_jc[codes]
  min_control_snr <- rep(Inf, length(rows))
  n_control_snr <- integer(length(rows))

  for (j in seq_along(cpm_cols)) {
    snr <- (junction_cpm - ctrl_mean_by_jc[[j]][codes]) / ctrl_sd_by_jc[[j]][codes]
    min_control_snr <- pmin(min_control_snr, snr, na.rm = TRUE)
    n_control_snr <- n_control_snr + !is.na(snr)
  }

  # Without any computable control SNR (e.g. every control group has a single
  # observed sample, so SD is NA), the SNR criterion cannot be evaluated.
  # Keep it missing rather than retaining the Inf initializer.
  min_control_snr[n_control_snr == 0] <- NA_real_

  # Minimum junction CPM fold-change across all control groups.
  min_cpm_fc <- junction_cpm / (max_control_cpm + 1e-5)

  # Junction enriched relative to all ref groups (FC & SNR > 5), ref groups do
  # not have mean cpm > 10. Rows with a missing criterion are non-specific.
  is_te <- (min_cpm_fc > 5 & min_control_snr > 5 & max_control_cpm < 10) %in% TRUE

  # Drop tumor-enriched rows whose sample-boundary pair is non-specific for
  # any junction sharing that boundary.
  te_keys <- sample_boundary_key(rows[is_te], codes[is_te])
  nonspecific_keys <- sample_boundary_key(rows[!is_te], codes[!is_te])
  nonspecific_keys <- nonspecific_keys[nonspecific_keys %in% te_keys]
  keep <- which(is_te)[!te_keys %in% nonspecific_keys]

  # Retain only tumor-specific boundaries and the columns used downstream.
  out_rows <- rows[keep]
  enr_jc_list[[i]] <- tibble(
    junction = as.character(pbta_junction_df$junction[out_rows]),
    sample_id = as.character(pbta_junction_df$sample_id[out_rows]),
    junction_count = pbta_junction_df$junction_count[out_rows],
    junction_cpm = junction_cpm[keep],
    boundary = jc_boundary[codes[keep]],
    junction_preference = "Tumor-enriched",
    min_cpm_fc_all = min_cpm_fc[keep],
    min_cpm_snr_all = min_control_snr[keep],
    max_mean_cpm_all = max_control_cpm[keep]
  )
}

rm(row_chunk_idx)

# merge into single df
merged_enr_jc_df <- bind_rows(enr_jc_list)

#### extraction of junctions not found in controls

# Boundaries of PBTA junctions present in the control matrices.
jc_in_ctrl <- jc_levels %in% ctrl_sd_mat$junction
ctrl_boundaries <- unique(jc_boundary[jc_in_ctrl])

# get junctions not in controls
# Exclude retained introns, represented as zero-length junctions whose two
# splice boundaries are identical (fields 3 and 4).
ts_candidate <- which(!jc_in_ctrl)
ts_fields <- stringr::str_split_fixed(jc_levels[ts_candidate], ":|-|_", 5)
ts_junctions <- tibble(
  junction = jc_levels[ts_candidate],
  chr = ts_fields[, 1],
  up_coord = ts_fields[, 3],
  down_coord = ts_fields[, 4],
  boundary = jc_boundary[ts_candidate]
) %>%
  dplyr::filter(up_coord != down_coord,
                !boundary %in% ctrl_boundaries)
rm(ts_fields)

# Remove junctions that were absent from the rMATS control matrices but are
# observed in the independent control STAR SJ data.  Save the matched pairs
# for auditability before excluding them from the tumor-specific set.
control_sj_matches <- find_control_sj_matches(ts_junctions$junction,
                                              control_sj_file)

print(glue::glue(
  "Removing {dplyr::n_distinct(control_sj_matches$junction)} tumor-specific ",
  "junction(s) observed in the control SJ file."
))
ts_junctions <- ts_junctions %>%
  dplyr::filter(!junction %in% control_sj_matches$junction)

# get ts junction counts: distinct samples per junction, computed in a single
# pass over integer junction-sample keys.
is_ts_jc <- jc_levels %in% ts_junctions$junction
ts_rows <- which(is_ts_jc[jc_code])
ts_pair_keys <- unique((jc_code[ts_rows] - 1) * n_sample_levels + (sample_code[ts_rows] - 1))
n_samples_by_jc <- tabulate(ts_pair_keys %/% n_sample_levels + 1,
                            nbins = length(jc_levels))
rm(ts_rows, ts_pair_keys)

# import exon features from the gtf
gtf <- rtracklayer::import(file.path(data_dir,
                                     "gencode.v39.primary_assembly.annotation.gtf.gz"),
                           feature.type = "exon", colnames = "type")

# define exon starts and ends
gtf_df <- as.data.frame(gtf)
starts <- unique(paste0(gtf_df$seqnames, ":", gtf_df$start))
ends <- unique(paste0(gtf_df$seqnames, ":", gtf_df$end))
rm(gtf, gtf_df)

# annotate junctions to exon boundaries and count samples
ts_junction_ct_df <- ts_junctions %>%
  dplyr::mutate(n_samples = n_samples_by_jc[match(junction, jc_levels)],
                up_bound = paste0(chr, ":", up_coord),
                down_bound = paste0(chr, ":", down_coord),
                # determine if junction bounds are annotated
                up_bound_annotated = if_else(up_bound %in% ends, "Yes", "No"),
                down_bound_annotated = if_else(down_bound %in% starts, "Yes", "No"))

# Filter novel splice-site junctions to those present in <25% of the
# currently surveyed cohort.
ts_junction_ct_df <- ts_junction_ct_df %>%
  dplyr::mutate(novel_ss_usage = case_when(
    (up_bound_annotated == "No" | down_bound_annotated == "No") & up_bound != down_bound ~ "Yes",
    up_bound_annotated == "No" & down_bound_annotated == "No" ~ "Yes",
    TRUE ~ "No"
  )) %>%
  dplyr::filter(n_samples < novel_junction_sample_cutoff,
                novel_ss_usage == "Yes")

# get all ts junctions meeting criteria above
final_ts_idx <- match(ts_junction_ct_df$junction, jc_levels)
jc_novel_ss_usage <- rep(NA_character_, length(jc_levels))
jc_novel_ss_usage[final_ts_idx] <- ts_junction_ct_df$novel_ss_usage
na_ctrl_rows <- which(!is.na(jc_novel_ss_usage)[jc_code])

tejs_na_ctrl <- tibble(
  junction = as.character(pbta_junction_df$junction[na_ctrl_rows]),
  sample_id = as.character(pbta_junction_df$sample_id[na_ctrl_rows]),
  junction_count = pbta_junction_df$junction_count[na_ctrl_rows],
  junction_cpm = pbta_junction_df$junction_cpm[na_ctrl_rows],
  novel_ss_usage = jc_novel_ss_usage[jc_code[na_ctrl_rows]],
  # Define the shared splice boundary here too, so it is retained after these
  # no-control junctions are appended to the control-compared calls.
  boundary = jc_boundary[jc_code[na_ctrl_rows]]
) %>%
  dplyr::mutate(criteria = case_when(
                  novel_ss_usage == "Yes" ~ "No ctrl expr, novel SS usage",
                  TRUE ~ "No ctrl expr"
                  ),
                junction_preference = "Tumor-enriched")

# append above junctions to merged enr jc df
merged_enr_jc_df <- merged_enr_jc_df %>%
  dplyr::mutate(criteria = "enriched expr vs. ctrls") %>%
  bind_rows(tejs_na_ctrl)

# Save the intermediate tumor-enriched calls for the next pipeline stage.
arrow::write_parquet(merged_enr_jc_df,
             file.path(results_dir, "tumor-enriched-junctions.parquet"),
             compression = "zstd")

# print session info
sessionInfo()
