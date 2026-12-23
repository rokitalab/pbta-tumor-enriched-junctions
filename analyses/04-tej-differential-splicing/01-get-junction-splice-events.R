## Extract PBTA splice events associated with TESJs
##
## Ryan Corbett
##
## Feb 2026

# This script performs the following:
# - Loads cohort-filtered PBTA rMATS parquet files (written by
#   02-pbta-junction-processing/01-get-junction-counts.R) and generates splice
#   event IDs
# - Uses junction-only A3SS/A5SS PSI, long / (long + short), matching the
#   control PSIs (TUMOR_PSI_JUNCTION_ONLY=FALSE uses rMATS IncLevel1)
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
# DS_RESULTS_DIR redirects outputs and TEJ_RESULTS_DIR the 03-classify-tejs
# inputs (e.g. for a test run)
results_dir <- Sys.getenv("DS_RESULTS_DIR",
                          unset = file.path(analysis_dir, "results"))
tej_results_dir <- Sys.getenv("TEJ_RESULTS_DIR",
                              unset = file.path(root_dir, "analyses",
                                                "03-classify-tejs", "results"))

# A3SS/A5SS tumor PSI is long / (long + short) from the rMATS junction counts,
# the definition of the control PSIs (01-ctrl-rmats-processing,
# CTRL_PSI_JUNCTION_ONLY); TUMOR_PSI_JUNCTION_ONLY=FALSE uses rMATS IncLevel1
tumor_psi_junction_only <- isTRUE(as.logical(Sys.getenv("TUMOR_PSI_JUNCTION_ONLY",
                                                        unset = "TRUE")))

if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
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

enr_jc_file <- file.path(tej_results_dir,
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
  if (tumor_psi_junction_only && event %in% c("A3SS", "A5SS")) {
    # junction-only PSI, long / (long + short), from the rMATS junction counts
    # (rMATS IncLevel1 also counts unspliced reads across the short
    # exon's splice site). Records with no junction reads are dropped.
    print(glue::glue("using junction-only {event} tumor PSI..."))
    rmats <- open_dataset(file_list[[event]]) %>%
      dplyr::filter(geneSymbol %in% tej_genes,
                    long_to_flanking_count + short_to_flanking_count > 0) %>%
      dplyr::select(all_of(c("sample_id", "geneSymbol", event_coord_cols[[event]],
                             "long_to_flanking_count", "short_to_flanking_count"))) %>%
      collect() %>%
      as.data.table()
    rmats[, IncLevel1 := long_to_flanking_count /
            (long_to_flanking_count + short_to_flanking_count)]
    rmats[, c("long_to_flanking_count", "short_to_flanking_count") := NULL]
  } else {
    rmats <- open_dataset(file_list[[event]]) %>%
      dplyr::filter(geneSymbol %in% tej_genes, !is.na(IncLevel1)) %>%
      dplyr::select(all_of(c("sample_id", "geneSymbol",
                             event_coord_cols[[event]], "IncLevel1"))) %>%
      collect() %>%
      as.data.table()
  }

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
