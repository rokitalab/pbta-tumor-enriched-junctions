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

# Optional settings (defaults give the standard run):
# - TEJ_RESULTS_DIR: output directory
# - CTRL_RESULTS_DIR: directory of control junction CPM matrices
# - TEJ_SAMPLE_IDS: file of PBTA sample IDs (one per line) to classify.
# - STAR_ONLY_CTRL_DIR: directory of STAR-derived control CPM matrices for
#   junctions absent from the control rMATS matrices (same file names as
#   CTRL_RESULTS_DIR), written by 00-make-star-only-ctrl-matrices.R; default
#   <TEJ_RESULTS_DIR>/star-only-ctrl-matrices. Every tumor-specific candidate
#   is classified against these values (CPM 0 where the reference samples
#   have no STAR reads), and NA cells of junctions missing from only some
#   control matrices are filled from them. Set it to an empty string to run
#   without them (rMATS-only controls): candidates with unique reads in a
#   reference sample are then excluded and the rest are kept as
#   `No ctrl expr`.
results_dir <- Sys.getenv("TEJ_RESULTS_DIR",
                          unset = file.path(analysis_dir, "results"))
ctrl_results_dir <- Sys.getenv("CTRL_RESULTS_DIR",
                               unset = file.path(root_dir, "analyses",
                                                 "01-ctrl-rmats-processing",
                                                 "results"))
sample_ids_file <- Sys.getenv("TEJ_SAMPLE_IDS", unset = "")
star_only_ctrl_dir <- Sys.getenv("STAR_ONLY_CTRL_DIR",
                                 unset = file.path(results_dir,
                                                   "star-only-ctrl-matrices"))
if (nzchar(star_only_ctrl_dir) && !dir.exists(star_only_ctrl_dir)) {
  stop(glue::glue("{star_only_ctrl_dir} not found: run 00-make-star-only-ctrl-matrices.R ",
                  "first, or set STAR_ONLY_CTRL_DIR= (empty) to run without ",
                  "STAR-derived control CPMs."))
}

if (!dir.exists(results_dir)) {
    dir.create(results_dir, recursive = TRUE)
}
print(glue::glue("Control matrices: {ctrl_results_dir}"))
print(glue::glue("Results: {results_dir}"))

source(file.path(analysis_dir, "util", "other-functions.R"))
source(file.path(root_dir, "analyses", "01-ctrl-rmats-processing",
                 "util", "star-junction-functions.R"))

## file paths

# PBTA
pbta_junction_file <- file.path(root_dir, "analyses",
                                "02-pbta-junction-processing",
                                "results",
                                "pbta-merged-norm-batch-corrected-junction-cts.parquet")

control_sj_file <- file.path(data_dir,
                             "SJ.merged.control-cohort.parquet")

# control cohort samples; only the reference samples' STAR junctions are used
# to exclude tumor-specific junctions
control_hist_file <- file.path(root_dir, "analyses",
                               "00-create-cohort-histologies",
                               "results",
                               "control-cohort-histologies.tsv")

# GTEx
gtex_junction_mat_file <- file.path(ctrl_results_dir,
                                    "gtex-brain-merged-norm-junction-ct-mat.parquet")
gtex_junction_sd_file <- file.path(ctrl_results_dir,
                                   "gtex-brain-merged-norm-junction-sd-mat.parquet")

# Evo-devo postnatal brain (collapsed to forebrain and hindbrain reference groups)
evodevo_junction_mat_file <- file.path(ctrl_results_dir,
                                       "evodevo-merged-postnatal-norm-junction-ct-mat.parquet")
evodevo_junction_sd_file <- file.path(ctrl_results_dir,
                                      "evodevo-merged-postnatal-norm-junction-sd-mat.parquet")

# pediatric normal brain
pedbrain_junction_mat_file <- file.path(ctrl_results_dir,
                                        "normal-pedbrain-merged-norm-junction-ct-mat.parquet")
pedbrain_junction_sd_file <- file.path(ctrl_results_dir,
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

print(glue::glue("Loaded {n_sample_levels} PBTA samples and ",
                 "{nrow(pbta_junction_df)} PBTA junction rows."))

# Restrict to the requested samples, if any.
if (nzchar(sample_ids_file)) {
  keep_sample_ids <- unique(readLines(sample_ids_file))
  missing_ids <- setdiff(keep_sample_ids, levels(pbta_junction_df$sample_id))
  if (length(missing_ids) > 0) {
    warning(glue::glue("{length(missing_ids)} requested sample(s) have no PBTA ",
                       "junctions."), call. = FALSE)
  }
  pbta_junction_df <- droplevels(
    pbta_junction_df[pbta_junction_df$sample_id %in% keep_sample_ids, ]
  )
  jc_levels <- levels(pbta_junction_df$junction)
  jc_code <- as.integer(pbta_junction_df$junction)
  sample_code <- as.integer(pbta_junction_df$sample_id)
  n_sample_levels <- nlevels(pbta_junction_df$sample_id)
  print(glue::glue("Restricted to {n_sample_levels} samples and ",
                   "{nrow(pbta_junction_df)} PBTA junction rows."))
}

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

# merge control sd cpm matrices
ctrl_sd_mat <- gtex_sd_mat %>%
  full_join(evodevo_sd_mat) %>%
  full_join(pedbrain_sd_mat)

#### tumor-specific candidates: junctions not found in the control matrices

# Boundaries of PBTA junctions present in the control rMATS matrices.
jc_in_ctrl <- jc_levels %in% ctrl_sd_mat$junction
ctrl_boundaries <- unique(jc_boundary[jc_in_ctrl])

# get junctions not in controls
# Exclude retained introns, represented as zero-length junctions whose two
# splice boundaries are identical (fields 3 and 4). Candidates sharing a
# boundary with a control junction are kept when STAR-derived control CPMs
# are used, so they are compared and can make their boundary non-specific
# below; with rMATS-only controls they cannot be compared and are excluded.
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
                nzchar(star_only_ctrl_dir) | !boundary %in% ctrl_boundaries)
rm(ts_fields)

# Candidates absent from the control rMATS matrices but observed in the
# independent control STAR SJ data: supported by unique reads in at least one
# sample of the reference cohorts used here (GTEx brain, postnatal Evo-Devo
# and pediatric brain). Prenatal Evo-Devo and brain cell type samples are not
# references here, so their STAR junctions are ignored.
control_sample_ids <- readr::read_tsv(control_hist_file,
                                      col_types = readr::cols(.default = "c")) %>%
  dplyr::filter(cohort %in% c("GTEx", "Pediatric brain") |
                  (cohort == "Evo-devo" &
                     !grepl("Week Post Conception", subgroup))) %>%
  dplyr::pull(sample_id)

print(glue::glue("Checking {length(unique(control_sample_ids))} reference ",
                 "samples in the control SJ file..."))

control_sj_matches <- find_control_sj_matches(ts_junctions$junction,
                                              control_sj_file,
                                              sample_ids = control_sample_ids)

# Save the STAR-matched candidates for auditability.
readr::write_tsv(control_sj_matches,
                 file.path(results_dir, "control-sj-matched-junctions.tsv.gz"))

# Classify every tumor-specific candidate against STAR-derived control CPMs
# (unless STAR_ONLY_CTRL_DIR is empty): append their STAR-derived mean and SD
# rows to the control matrices, so they are evaluated like any other control
# junction below. Candidates without STAR reads in any reference sample have
# mean and SD 0, so their fold change uses the pseudocount and their SNR is
# Inf.
if (nzchar(star_only_ctrl_dir)) {
  read_star_only <- function(prefix, stat) {
    arrow::read_parquet(file.path(
      star_only_ctrl_dir,
      glue::glue("{prefix}-norm-junction-{stat}-mat.parquet")
    )) %>%
      rename_with(~ paste0(if (stat == "ct") "mean_cpm_" else "sd_cpm_", .x),
                  -junction)
  }
  prefixes <- c("gtex-brain-merged", "evodevo-merged-postnatal",
                "normal-pedbrain-merged")
  star_only_mean <- purrr::reduce(lapply(prefixes, read_star_only, stat = "ct"),
                                  full_join, by = "junction")
  star_only_sd <- purrr::reduce(lapply(prefixes, read_star_only, stat = "sd"),
                                full_join, by = "junction")

  # Junctions in some control matrices but absent from others have NA in the
  # absent cohorts' columns. When the STAR-derived matrices cover them
  # (00-make-star-only-ctrl-matrices.R with STAR_ONLY_SCOPE=per-matrix), fill
  # those NA cells with the STAR-derived values.
  fill_na_cells <- function(mat, star) {
    idx <- match(mat$junction, star$junction)
    n_filled <- 0L
    for (col in intersect(setdiff(names(mat), "junction"), names(star))) {
      fill <- is.na(mat[[col]]) & !is.na(idx)
      fill[fill] <- !is.na(star[[col]][idx[fill]])
      mat[[col]][fill] <- star[[col]][idx[fill]]
      n_filled <- n_filled + sum(fill)
    }
    print(glue::glue("Filled {n_filled} missing control matrix cells with STAR-derived values."))
    mat
  }
  ctrl_junction_mat <- fill_na_cells(ctrl_junction_mat, star_only_mean)
  ctrl_sd_mat <- fill_na_cells(ctrl_sd_mat, star_only_sd)

  star_only_mean <- star_only_mean %>%
    dplyr::filter(junction %in% ts_junctions$junction)
  star_only_sd <- star_only_sd %>%
    dplyr::filter(junction %in% ts_junctions$junction)

  if (!setequal(names(star_only_mean), names(ctrl_junction_mat)) ||
      !setequal(names(star_only_sd), names(ctrl_sd_mat))) {
    stop("STAR-derived control matrices must have the same groups as the control matrices.")
  }
  if (any(star_only_mean$junction %in% ctrl_sd_mat$junction)) {
    stop("STAR-derived control junctions must be absent from the control matrices.")
  }
  missing_star_only <- union(setdiff(ts_junctions$junction, star_only_mean$junction),
                             setdiff(ts_junctions$junction, star_only_sd$junction))
  if (length(missing_star_only) > 0) {
    stop(glue::glue("{length(missing_star_only)} tumor-specific candidate junction(s) ",
                    "have no STAR-derived control CPMs."))
  }

  print(glue::glue("Adding STAR-derived control CPMs for ",
                   "{nrow(star_only_mean)} tumor-specific candidate junction(s)."))
  ctrl_junction_mat <- bind_rows(ctrl_junction_mat, star_only_mean)
  ctrl_sd_mat <- bind_rows(ctrl_sd_mat, star_only_sd)
  rm(star_only_mean, star_only_sd)
}

# Junctions with mean CPM >= 10 in any control group are kept in the control
# matrix: they are evaluated below, fail the max control CPM criterion, and so
# make their sample-boundary pairs non-specific.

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
# PBTA rows whose junction has control values.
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
  # not have mean cpm >= 10. Rows failing or missing a criterion are
  # non-specific.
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

#### junctions not found in controls (rMATS-only controls)

# With STAR-derived control CPMs (the default), every tumor-specific candidate
# was compared against controls above, so none remain here. Without them
# (STAR_ONLY_CTRL_DIR empty), candidates observed in the control STAR SJ data
# (matched above) are removed, and the rest are kept without a control
# comparison as `No ctrl expr`. No prevalence or splice-site annotation
# requirement is applied.
if (nzchar(star_only_ctrl_dir)) {
  ts_junctions <- ts_junctions[0, ]
} else {
  print(glue::glue(
    "Removing {dplyr::n_distinct(control_sj_matches$junction)} tumor-specific ",
    "junction(s) with unique reads in a reference sample in the control ",
    "SJ file."
  ))
  ts_junctions <- ts_junctions %>%
    dplyr::filter(!junction %in% control_sj_matches$junction)
}

is_final_ts_jc <- jc_levels %in% ts_junctions$junction
na_ctrl_rows <- which(is_final_ts_jc[jc_code])

tejs_na_ctrl <- tibble(
  junction = as.character(pbta_junction_df$junction[na_ctrl_rows]),
  sample_id = as.character(pbta_junction_df$sample_id[na_ctrl_rows]),
  junction_count = pbta_junction_df$junction_count[na_ctrl_rows],
  junction_cpm = pbta_junction_df$junction_cpm[na_ctrl_rows],
  # Define the shared splice boundary here too, so it is retained after these
  # no-control junctions are appended to the control-compared calls.
  boundary = jc_boundary[jc_code[na_ctrl_rows]],
  criteria = "No ctrl expr",
  junction_preference = "Tumor-enriched"
)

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
