## Extract PBTA splice events associated with TESJs
##
## Ryan Corbett
##
## Feb 2026

# This script performs the following:
# - Loads cohort-filtered PBTA rMATS parquet files (written by
#   02-pbta-junction-processing/01-get-junction-counts.R) and generates splice
#   event IDs
# - Filter splice events for those utilizing any TESJ
# - Saves to output

library(tidyverse)
library(arrow)
library(stringr)
library(data.table)

### Set directory paths
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
analysis_dir <- file.path(root_dir, "analyses", "04-tej-differential-splicing")
results_dir <- file.path(analysis_dir, "results")

if (!dir.exists(results_dir)) {
  dir.create(results_dir)
}

source(file.path(analysis_dir, "util", "rmats-processing-functions.R"))

# Set file paths
cohort_rmats_dir <- file.path(root_dir, "analyses",
                              "02-pbta-junction-processing",
                              "results",
                              "pbta-cohort-rmats")
se_file <- file.path(cohort_rmats_dir,
                     "pbta-cohort-filtered-rmats_SE.parquet")
ri_file <- file.path(cohort_rmats_dir,
                     "pbta-cohort-filtered-rmats_RI.parquet")
a3ss_file <- file.path(cohort_rmats_dir,
                       "pbta-cohort-filtered-rmats_A3SS.parquet")
a5ss_file <- file.path(cohort_rmats_dir,
                       "pbta-cohort-filtered-rmats_A5SS.parquet")

enr_jc_file <- file.path(root_dir, "analyses",
                         "03-classify-tejs",
                         "results",
                         "tumor-enriched-oncofetal-splice-junctions-domain-expr-annotated.tsv.gz")

# Wrangle data; only sample, junction, and gene columns are needed
enr_jc_df <- fread(enr_jc_file,
                   select = c("sample_id", "junction", "gene_symbol"))

# define list of rmats file
file_list <- list("A3SS" = a3ss_file,
                  "A5SS" = a5ss_file,
                  "SE" = se_file,
                  "RI" = ri_file)

# create empty list to store splice events
event_list <- list()

# loop through rmats files
for (event in names(file_list)){

  print(glue::glue("loading {event} rmats..."))
  # read only needed columns and rows for TEJ genes with non-NA PSI
  tej_genes <- unique(enr_jc_df$gene_symbol)
  rmats <- open_dataset(file_list[[event]]) %>%
    dplyr::filter(geneSymbol %in% tej_genes, !is.na(IncLevel1)) %>%
    dplyr::select(all_of(c("sample_id", "geneSymbol",
                           event_coord_cols[[event]], "IncLevel1"))) %>%
    collect() %>%
    as.data.table()

  # Extract splice events using a TESJ in the same sample
  print(glue::glue("extracting {event} TESJ splice events..."))
  event_list[[event]] <- get_tej_splice_events(rmats,
                                               event_type = event,
                                               tej_df = enr_jc_df)

  rm(rmats)
  gc()

}

# merge results across splice events
print("Merging splice events...")
merged_enr_jc_event_df <- rbindlist(event_list[c("SE", "RI", "A3SS", "A5SS")])

# sort rows so the output is reproducible across runs. Leading on junction (and
# splice_id, which embeds the same coordinates) keeps identical strings in long
# runs, which compresses far better than sample-major order; the remaining
# columns are appended so the ordering is total and therefore deterministic.
setorderv(merged_enr_jc_event_df,
          unique(c("junction", "splice_id", names(merged_enr_jc_event_df))))

# write to output
arrow::write_parquet(merged_enr_jc_event_df,
             file.path(results_dir,
                       "tumor-enriched-oncofetal-junction-splice-events.parquet"),
             compression = "zstd")

# print session info
sessionInfo()
