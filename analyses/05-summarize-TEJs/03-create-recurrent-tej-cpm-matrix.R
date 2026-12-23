## Create recurrent TEJ expression matrices (PBTA)
##
## Ryan Corbett
## Jan 2026
##
## This script subsets the all-PBTA junction CPM matrices to recurrent TEJs.
## The ComBat-corrected source matrix is stored as log2(CPM + 1), so it is
## converted back to CPM before saving.
##
## It also saves versions of both matrices with the DepMap and CHLA cell
## lines added as extra columns. The PBTA-only matrices are not changed.

suppressPackageStartupMessages({
  library(data.table)
  library(readr)
  library(rprojroot)
  library(dplyr)
})

## Set directory paths
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
analysis_dir <- file.path(root_dir, "analyses", "05-summarize-TEJs")
results_dir <- file.path(analysis_dir, "results")
pbta_results_dir <- file.path(
  root_dir,
  "analyses",
  "02-pbta-junction-processing",
  "results"
)

## Set file paths
recur_tej_file <- file.path(
  results_dir,
  "recurrent-primary-tumor-enriched-oncofetal-splice-junctions.tsv.gz"
)
all_cpm_file <- file.path(
  pbta_results_dir,
  "all-pbta-splice-junction-cpm.parquet"
)
all_combat_log2_cpm_file <- file.path(
  pbta_results_dir,
  "all-pbta-splice-junction-log2-cpm-combat-corrected.parquet"
)
recur_cpm_file <- file.path(
  results_dir,
  "tumor-enriched-oncofetal-splice-junction-cpm.parquet"
)
recur_combat_cpm_file <- file.path(
  results_dir,
  "tumor-enriched-oncofetal-splice-junction-cpm-combat-corrected.parquet"
)

## Load recurrent TEJ identities
recurrent_junctions <- readr::read_tsv(
  recur_tej_file,
  show_col_types = FALSE
)[["junction"]] |> unique()

if (!length(recurrent_junctions)) {
  stop("No recurrent TEJ junctions were found in: ", recur_tej_file)
}

# Define function to subset full junction mats for TEJs
subset_recurrent_junctions <- function(input_file, output_file,
                                       back_transform_log2 = FALSE) {
  message("Loading: ", input_file)
  ## Filter while reading, so only the recurrent-TEJ rows ever reach memory
  junction_mat <- arrow::open_dataset(input_file) %>%
    dplyr::filter(junction %in% recurrent_junctions) %>%
    dplyr::collect() %>%
    data.table::as.data.table()
  
  if (!"junction" %in% names(junction_mat)) {
    stop("The input matrix must contain a 'junction' column: ", input_file)
  }

  sample_ids <- setdiff(names(junction_mat), "junction")
  if (!length(sample_ids)) {
    stop("The input matrix contains no sample columns: ", input_file)
  }

  data.table::setkey(junction_mat, junction)
  recurrent_mat <- junction_mat[
    recurrent_junctions,
    on = .(junction),
    nomatch = 0L
  ]

  missing_junctions <- setdiff(recurrent_junctions, recurrent_mat$junction)
  if (length(missing_junctions)) {
    warning(
      length(missing_junctions),
      " recurrent TEJ(s) were absent from ",
      basename(input_file),
      "."
    )
  }

  if (back_transform_log2) {
    message("Converting ComBat-corrected log2(CPM + 1) values back to CPM...")
    recurrent_mat[, (sample_ids) := lapply(
      .SD,
      function(x) round(pmax(2^x - 1, 0), 5)
    ), .SDcols = sample_ids]
  }

  message("Saving: ", output_file)
  arrow::write_parquet(recurrent_mat, output_file, compression = "zstd")
  invisible(recurrent_mat)
}

## Subset uncorrected CPMs and ComBat-corrected CPMs.
recur_cpm <- subset_recurrent_junctions(all_cpm_file, recur_cpm_file)
recur_combat_cpm <- subset_recurrent_junctions(
  all_combat_log2_cpm_file,
  recur_combat_cpm_file,
  back_transform_log2 = TRUE
)

## Add DepMap and CHLA cell lines. Rows and PBTA columns match the PBTA-only
## matrices; a TEJ with no rMATS record in a cell line is NA.
add_depmap_chla <- function(pbta_mat, input_file, output_file,
                            back_transform_log2 = FALSE) {
  message("Loading: ", input_file)
  new_mat <- arrow::open_dataset(input_file) %>%
    dplyr::filter(junction %in% recurrent_junctions) %>%
    dplyr::collect() %>%
    data.table::as.data.table()
  new_ids <- setdiff(names(new_mat), "junction")

  if (back_transform_log2) {
    new_mat[, (new_ids) := lapply(
      .SD,
      function(x) round(pmax(2^x - 1, 0), 5)
    ), .SDcols = new_ids]
  }

  combined_mat <- cbind(
    pbta_mat,
    new_mat[match(pbta_mat$junction, junction), ..new_ids]
  )
  message("Saving: ", output_file)
  arrow::write_parquet(combined_mat, output_file, compression = "zstd")
}

add_depmap_chla(
  recur_cpm,
  file.path(pbta_results_dir, "depmap-chla-splice-junction-cpm.parquet"),
  file.path(results_dir,
            "tumor-enriched-oncofetal-splice-junction-cpm-with-depmap-chla.parquet")
)
add_depmap_chla(
  recur_combat_cpm,
  file.path(pbta_results_dir,
            "depmap-chla-splice-junction-log2-cpm-combat-corrected.parquet"),
  file.path(results_dir,
            "tumor-enriched-oncofetal-splice-junction-cpm-combat-corrected-with-depmap-chla.parquet"),
  back_transform_log2 = TRUE
)

## Save which TEJs were batch-corrected in each source
arrow::read_parquet(
  file.path(pbta_results_dir, "depmap-chla-combat-status.parquet")
) %>%
  dplyr::right_join(dplyr::select(recur_cpm, junction), by = "junction") %>%
  dplyr::mutate(dplyr::across(c(DepMap, CHLA),
                              ~ dplyr::coalesce(.x, "no_record"))) %>%
  dplyr::arrange(junction) %>%
  readr::write_tsv(file.path(results_dir,
                             "tej-depmap-chla-combat-status.tsv.gz"))

sessionInfo()
