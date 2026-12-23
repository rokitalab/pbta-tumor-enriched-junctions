## Process DepMap and CHLA cell line rMATS junction counts
##
## Ryan Corbett
##
## Dec 2026

# This script performs the following:
# - builds sample metadata for the DepMap and CHLA ATRT cell lines. The rMATS
#   and read count files also contain two solid tumors sequenced with the CHLA
#   lines; these have no metadata here and are excluded.
# - saves their rMATS tables with the columns and types of the PBTA
#   cohort-filtered rMATS parquet files, for 05-summarize-TEJs
# - calculates CPMs for junctions in the all-PBTA junction CPM matrix
#
# These samples are kept out of cohort-histologies.tsv and of scripts 01-03, so
# PBTA CPMs and TEJ calls do not depend on them.

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(arrow)
})

### Set directory paths
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
analysis_dir <- file.path(root_dir, "analyses", "02-pbta-junction-processing")
input_dir <- file.path(analysis_dir, "input")
results_dir <- file.path(analysis_dir, "results")
rmats_dir <- file.path(results_dir, "depmap-chla-rmats")
dir.create(rmats_dir, showWarnings = FALSE)

# Do not also source rmats-processing-functions.R: both files define
# create_junction_df(), and only the version here converts starts to 1-based.
source(file.path(analysis_dir, "util", "junction-cpm-matrix.functions.R"))

### Build sample metadata
read_cts <- read_tsv(file.path(data_dir,
                               "depmap-chla-atrt-cell-lines_input_read_counts.tsv"),
                     show_col_types = FALSE)

library_cols <- c("Bioassay_ID", "sample_type", "composition", "library_strand",
                  "RNA_library")

depmap_meta <- read_tsv(file.path(data_dir, "depmap-rna-metadata.tsv"),
                        show_col_types = FALSE) %>%
  dplyr::select(all_of(library_cols)) %>%
  dplyr::mutate(source = "DepMap")

chla_meta <- read_tsv(file.path(input_dir, "chla-rna-metadata.tsv"),
                      show_col_types = FALSE) %>%
  dplyr::select(all_of(library_cols)) %>%
  dplyr::mutate(source = "CHLA")

# broad_group uses the level names in cohort-histologies.tsv
annotation <- read_tsv(file.path(input_dir, "depmap-chla-sample-annotation.tsv"),
                       show_col_types = FALSE)

sample_meta <- bind_rows(depmap_meta, chla_meta) %>%
  distinct() %>%
  dplyr::filter(Bioassay_ID %in% read_cts$sample_id)

# the annotation file lists every cell line to include
if (!setequal(sample_meta$Bioassay_ID, annotation$Bioassay_ID)) {
  stop("The metadata and depmap-chla-sample-annotation.tsv list different samples.")
}
print(glue::glue("Excluding {length(setdiff(read_cts$sample_id, sample_meta$Bioassay_ID))} ",
                 "sample(s) that are not annotated cell lines."))

# keep cell lines only
sample_meta <- sample_meta %>%
  dplyr::filter(composition == "Derived Cell Line") %>%
  left_join(annotation, by = "Bioassay_ID") %>%
  dplyr::arrange(source, Bioassay_ID)

if (anyDuplicated(sample_meta$Bioassay_ID)) {
  stop("Each cell line needs exactly one metadata record.")
}
if (anyNA(sample_meta$broad_group)) {
  stop("broad_group is missing for at least one cell line.")
}

write_tsv(sample_meta, file.path(results_dir, "depmap-chla-sample-metadata.tsv"))

### Load rMATS files, and extract junctions in the all-PBTA CPM matrix
pbta_junctions <- arrow::read_parquet(
  file.path(results_dir, "all-pbta-splice-junction-cpm.parquet"),
  col_select = "junction"
)$junction

junction_list <- list()

for (event in c("SE", "RI", "A3SS", "A5SS")) {

  print(glue::glue("Processing {event} rMATS..."))

  # match the PBTA cohort-filtered file's columns and types, so both can be
  # opened as one dataset
  pbta_schema <- arrow::open_dataset(
    file.path(results_dir, "pbta-cohort-rmats",
              glue::glue("pbta-cohort-filtered-rmats_{event}.parquet"))
  )$schema

  # read_parquet() keeps the file's row order, so the output is reproducible; a
  # filtered open_dataset() read does not
  rmats <- arrow::read_parquet(
    file.path(data_dir,
              glue::glue("depmap-chla-atrt-cell-lines-rmats_merged_raw_{event}.parquet")),
    col_select = all_of(names(pbta_schema))
  ) %>%
    dplyr::select(all_of(names(pbta_schema))) %>%
    dplyr::filter(sample_id %in% sample_meta$Bioassay_ID) %>%
    dplyr::mutate(IncLevel1 = as.numeric(IncLevel1))

  if (!setequal(rmats$sample_id, sample_meta$Bioassay_ID)) {
    stop("The ", event, " rMATS file is missing at least one cell line.")
  }

  # 0-based starts, as in the PBTA files
  arrow::write_parquet(
    arrow::arrow_table(rmats)$cast(arrow::schema(pbta_schema$fields)),
    file.path(rmats_dir, glue::glue("depmap-chla-rmats_{event}.parquet")),
    compression = "zstd"
  )

  # create_junction_df() converts starts to 1-based
  setDT(rmats)
  junctions <- create_junction_df(rmats, event_type = event)

  # near-zero overlap means the coordinate conventions do not match
  overlap <- mean(unique(junctions$junction) %chin% pbta_junctions)
  print(glue::glue("{round(100 * overlap, 1)}% of {event} junctions are in the PBTA matrix."))
  if (overlap < 0.05) stop("Junction IDs do not match the PBTA matrix.")

  junction_list[[event]] <- junctions[junction %chin% pbta_junctions,
                                      .(sample_id, junction, junction_ct)]
  rm(rmats, junctions)
}

### Calculate CPMs
# NA: no rMATS record for the junction in that sample; 0: a record with no reads
cpm_mat <- generate_norm_junction_mat(rbindlist(junction_list), read_cts,
                                      group_col = "sample_id")
setcolorder(cpm_mat, c("junction", sample_meta$Bioassay_ID))

print(glue::glue("{nrow(cpm_mat)} of {length(pbta_junctions)} PBTA junctions ",
                 "have a record in at least one sample."))

arrow::write_parquet(cpm_mat,
                     file.path(results_dir, "depmap-chla-splice-junction-cpm.parquet"),
                     compression = "zstd")

sessionInfo()
