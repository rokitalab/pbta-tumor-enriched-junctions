## Brain cell type splice event junction & target count matrix generation 
##
## Ryan Corbett
##
## Jan 2026

# This script performs the following:
# - loads cohort-filtered control rMATS parquet files (written by
#   01-ctrl-rmats-processing), reading only rows for control cohort samples that
#   may hold a recurrent TEJ
# - pulls splice event junction coordinates, keeps recurrent TEJs (matched by
#   junction only, not gene symbol) and normalizes against rMATS input reads
# - fills junction/sample values that rMATS did not report from STAR unique
#   junction reads, with the same function, read counts and per-sample scale
#   factors as the STAR CPM fill in 01-ctrl-rmats-processing (0 when STAR has no
#   reads). Retained-intron junctions have no STAR intron and keep rMATS values
#   only (NA where rMATS reported none). Set CTRL_CPM_STAR_FILL=FALSE for an
#   rMATS-only matrix
# - saves a per-sample control TEJ CPM matrix with a row for every recurrent TEJ
#   (rMATS-only: a row for every recurrent TEJ rMATS reported in a control)

library(tidyverse)
library(arrow)
library(stringr)
library(data.table)

### Set directory paths
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
analysis_dir <- file.path(root_dir, "analyses", "05-summarize-TEJs")
results_dir <- file.path(analysis_dir, "results")

source(file.path(analysis_dir,
                 "util", "rmats-processing-functions.R"))

# STAR fill functions from 01-ctrl-rmats-processing. Loaded into their own
# environment because both modules' util scripts define functions with the same
# names (e.g. create_junction_df())
ctrl_module_dir <- file.path(root_dir, "analyses", "01-ctrl-rmats-processing")
ctrl_fns <- new.env()
sys.source(file.path(ctrl_module_dir, "util", "rmats-processing-functions.R"),
           envir = ctrl_fns)
sys.source(file.path(ctrl_module_dir, "util", "star-junction-functions.R"),
           envir = ctrl_fns)

# Set file paths

# cohort-filtered control rMATS tables (suffix-free sample IDs, 0-based starts)
ctrl_rmats_dir <- file.path(root_dir, "analyses",
                            "01-ctrl-rmats-processing",
                            "results",
                            "ctrl-cohort-filtered-rmats")

# GTEx
gtex_se_file <- file.path(ctrl_rmats_dir,
                          "gtex-cohort-filtered-rmats_SE.parquet")
gtex_ri_file <- file.path(ctrl_rmats_dir,
                          "gtex-cohort-filtered-rmats_RI.parquet")
gtex_a3ss_file <- file.path(ctrl_rmats_dir,
                            "gtex-cohort-filtered-rmats_A3SS.parquet")
gtex_a5ss_file <- file.path(ctrl_rmats_dir,
                            "gtex-cohort-filtered-rmats_A5SS.parquet")
gtex_read_file <- file.path(data_dir,
                            "gtex_input_read_counts.tsv")

# Evo-devo
evodevo_se_file <- file.path(ctrl_rmats_dir,
                             "evodevo-cohort-filtered-rmats_SE.parquet")
evodevo_ri_file <- file.path(ctrl_rmats_dir,
                             "evodevo-cohort-filtered-rmats_RI.parquet")
evodevo_a3ss_file <- file.path(ctrl_rmats_dir,
                               "evodevo-cohort-filtered-rmats_A3SS.parquet")
evodevo_a5ss_file <- file.path(ctrl_rmats_dir,
                               "evodevo-cohort-filtered-rmats_A5SS.parquet")
evodevo_read_file <- file.path(data_dir,
                               "evodevo_input_read_counts.tsv")

# Pediatric brain 
pedbrain_se_file <- file.path(ctrl_rmats_dir,
                              "normal_ped_brain-cohort-filtered-rmats_SE.parquet")
pedbrain_ri_file <- file.path(ctrl_rmats_dir,
                              "normal_ped_brain-cohort-filtered-rmats_RI.parquet")
pedbrain_a3ss_file <- file.path(ctrl_rmats_dir,
                                "normal_ped_brain-cohort-filtered-rmats_A3SS.parquet")
pedbrain_a5ss_file <- file.path(ctrl_rmats_dir,
                                "normal_ped_brain-cohort-filtered-rmats_A5SS.parquet")
pedbrain_read_file <- file.path(data_dir,
                                "normal_ped_brain_input_read_counts.tsv")

# cell type
celltype_se_file <- file.path(ctrl_rmats_dir,
                              "brain_cell_type-cohort-filtered-rmats_SE.parquet")
celltype_ri_file <- file.path(ctrl_rmats_dir,
                              "brain_cell_type-cohort-filtered-rmats_RI.parquet")
celltype_a3ss_file <- file.path(ctrl_rmats_dir,
                                "brain_cell_type-cohort-filtered-rmats_A3SS.parquet")
celltype_a5ss_file <- file.path(ctrl_rmats_dir,
                                "brain_cell_type-cohort-filtered-rmats_A5SS.parquet")
celltype_read_file <- file.path(data_dir,
                                "brain_cell_type_input_read_counts.tsv")

ctrl_hist_file <- file.path(root_dir, "analyses",
                            "00-create-cohort-histologies",
                            "results",
                            "control-cohort-histologies.tsv")

# STAR junction counts and per-sample STAR-to-rMATS scale factors
control_sj_file <- file.path(data_dir, "SJ.merged.control-cohort.parquet")
star_diag_dir <- file.path(ctrl_module_dir, "results", "star-fill-diagnostics")

recur_tej_file <- file.path(results_dir,
                             "recurrent-primary-tumor-enriched-oncofetal-splice-junctions.tsv.gz")

# Wrangle data
recur_tej_df <- read_tsv(recur_tej_file)

# Load read counts
gtex_read_cts <- read_tsv(gtex_read_file) %>%
  dplyr::mutate(sample_id = str_remove(sample_id, "_[^_]+$"))


# Load control cohort histologies (generated in 00-create-cohort-histologies)
ctrl_hist <- read_tsv(ctrl_hist_file)

evodevo_read_cts <- read_tsv(evodevo_read_file) %>%
  dplyr::mutate(sample_id = str_remove(sample_id, "_[^_]+$"))

pedbrain_read_cts <- read_tsv(pedbrain_read_file) %>%
  dplyr::mutate(sample_id = str_remove(sample_id, "_[^_]+$"))

celltype_read_cts <- read_tsv(celltype_read_file) %>%
  dplyr::mutate(sample_id = str_remove(sample_id, "_[^_]+$"))

gtex_list <- list("A3SS" = gtex_a3ss_file,
                  "A5SS" = gtex_a5ss_file,
                  "SE" = gtex_se_file,
                  "RI" = gtex_ri_file)

evodevo_list <- list("A3SS" = evodevo_a3ss_file,
                    "A5SS" = evodevo_a5ss_file,
                    "SE" = evodevo_se_file,
                    "RI" = evodevo_ri_file)

pedbrain_list <- list("A3SS" = pedbrain_a3ss_file,
                      "A5SS" = pedbrain_a5ss_file,
                      "SE" = pedbrain_se_file,
                      "RI" = pedbrain_ri_file)

celltype_list <- list("A3SS" = celltype_a3ss_file,
                      "A5SS" = celltype_a5ss_file,
                      "SE" = celltype_se_file,
                      "RI" = celltype_ri_file)

cohort_list <- list("GTEx" = gtex_list,
                    "Evo-devo" = evodevo_list,
                    "Pedbrain" = pedbrain_list,
                    "Celltype" = celltype_list)

read_cts <- gtex_read_cts %>%
  bind_rows(evodevo_read_cts,
            pedbrain_read_cts,
            celltype_read_cts)

# map cohort list names to histologies `cohort` values
hist_cohort_names <- c("GTEx" = "GTEx",
                       "Evo-devo" = "Evo-devo",
                       "Pedbrain" = "Pediatric brain",
                       "Celltype" = "Pediatric brain cell type")

# Most rMATS records hold no recurrent TEJ. A junction ID is
# "{chr}:{start}-{end}_{start}-{end}", and its first end is one of the event's
# coordinates below, so DuckDB reads only records with a TEJ's first end on a
# TEJ chromosome. This keeps some records without a TEJ; those are removed by the
# exact junction match after the junctions are built.
tej_chrs <- unique(str_remove(recur_tej_df$junction, ":.*"))
tej_ends <- unique(as.integer(str_match(recur_tej_df$junction,
                                        "^[^:]+:[^-]+-([^_]+)_")[, 2]))
if (anyNA(tej_ends)) {
  stop("Recurrent TEJ junction IDs are not {chr}:{start}-{end}_{start}-{end}.")
}
# `downstreamES + 1`: starts are 0-based in the files and 1-based in the IDs
junction_end_cols <- list("SE" = c("upstreamEE", "exonEnd"),
                          "RI" = c("upstreamEE", "downstreamES + 1"),
                          "A3SS" = c("flankingEE", "longExonEnd", "shortEE"),
                          "A5SS" = c("flankingEE", "longExonEnd", "shortEE"))

con <- DBI::dbConnect(duckdb::duckdb())
DBI::dbWriteTable(con, "tej_chrs", data.frame(chr = tej_chrs))
DBI::dbWriteTable(con, "tej_ends", data.frame(tej_end = tej_ends))

read_tej_rmats <- function(file, event, sample_ids) {
  duckdb::duckdb_register(con, "cohort_samples", data.frame(sample_id = sample_ids))
  on.exit(duckdb::duckdb_unregister(con, "cohort_samples"))
  has_tej_end <- paste0(junction_end_cols[[event]],
                        " IN (SELECT tej_end FROM tej_ends)", collapse = " OR ")
  as.data.table(DBI::dbGetQuery(con, paste0(
    "SELECT * FROM read_parquet(", DBI::dbQuoteString(con, file), ")",
    " WHERE sample_id IN (SELECT sample_id FROM cohort_samples)",
    " AND chr IN (SELECT chr FROM tej_chrs)",
    " AND (", has_tej_end, ")"
  )))
}

cohort_jc_list <- list()

for (cohort in names(cohort_list)){
  
  print(glue::glue("Processing {cohort}..."))
  
  # get cohort rmats file list
  file_list <- cohort_list[[cohort]]
  
  # define cohort histologies
  hist <- ctrl_hist %>%
    dplyr::filter(cohort == hist_cohort_names[[.env$cohort]])
  cohort_ids <- unique(hist$sample_id)
  
  # create empty list to store junction counts
  jc_list <- list()
  
  # loop through event types
  for (event in names(file_list)){
    
    print(glue::glue("loading {cohort} {event} rmats..."))
    # Rows are not filtered by gene: rMATS can report the same junction under
    # different gene symbols, so TEJs are matched by junction below.
    rmats <- read_tej_rmats(file_list[[event]], event, cohort_ids)
    
    n <- nrow(rmats)
    chunk_size = 1e7
    
    starts <- seq(1, n, by = chunk_size)
    
    chunk_df_list <-list()
    
    print(glue::glue("processing {cohort} {event} rmats chunks..."))
    for (i in 1:length(starts)) {
      
      print(glue::glue("processing chunk {i}..."))
      
      start <- starts[i]
      
      idx <- start:min(start + chunk_size - 1, n)
      
      rmats_chunk <- rmats[idx,]
      
      chunk_df_list[[i]] <- create_junction_df(rmats_chunk,
                                               event_type = event) %>%
        dplyr::filter(junction %in% recur_tej_df$junction)
      
    }
    
    # merge chunks
    jc_list[[event]] <- bind_rows(chunk_df_list)
    
  }
  
  # merge jc counts across events
  cohort_jc_list[[cohort]] <- bind_rows(jc_list)
  
}

DBI::dbDisconnect(con, shutdown = TRUE)

print("Merging cohorts...")
merged_ctrl_tej_df <- cohort_jc_list[["GTEx"]] %>%
  bind_rows(cohort_jc_list[["Evo-devo"]],
            cohort_jc_list[["Pedbrain"]],
            cohort_jc_list[["Celltype"]])

# Generate tej cpm matrix
print("Generating TEJ cpm matrix...")
if (ctrl_fns$cpm_star_fill_on()) {
  
  tej_junctions <- sort(unique(recur_tej_df$junction), method = "radix")
  ctrl_ids <- unique(ctrl_hist$sample_id)
  read_cts_dt <- as.data.table(read_cts)[sample_id %chin% ctrl_ids,
                                         .(sample_id, used_read_count)]
  
  # scale factors estimated by the 01-ctrl-rmats-processing STAR CPM fill;
  # Evo-Devo postnatal samples are listed in two files with the same factor
  star_scale <- list.files(star_diag_dir, pattern = "-star-fill-sample-summary.tsv$",
                           full.names = TRUE) %>%
    lapply(fread, select = c("sample_id", "star_scale")) %>%
    rbindlist() %>%
    unique()
  
  # every control sample needs exactly one read count and one scale factor
  for (tbl in list(read_cts_dt, star_scale)) {
    if (anyDuplicated(tbl$sample_id) || !all(ctrl_ids %in% tbl$sample_id)) {
      stop("Every control sample needs exactly one rMATS read count and one ",
           "STAR scale factor (star-fill-diagnostics from 01-ctrl-rmats-processing).")
    }
  }
  
  print("Loading control STAR junction counts...")
  star_df <- ctrl_fns$load_star_junctions(control_sj_file, sample_ids = ctrl_ids)
  star_fill <- ctrl_fns$prepare_star_fill(star_df, tej_junctions)
  rm(star_df)
  
  # rMATS CPMs, with junctions coded as positions in `tej_junctions`
  tej_cpm_df <- ctrl_fns$compute_junction_cpm(merged_ctrl_tej_df, read_cts_dt)
  tej_cpm_df[, junction := chmatch(junction, tej_junctions)]
  
  # the fill covers junctions with at least one record, so add one empty record
  # for each TEJ that rMATS did not report in any control sample
  absent_tejs <- setdiff(seq_along(tej_junctions), tej_cpm_df$junction)
  if (length(absent_tejs) > 0) {
    tej_cpm_df <- rbind(tej_cpm_df,
                        data.table(sample_id = ctrl_ids[[1]],
                                   junction = absent_tejs),
                        fill = TRUE)
  }
  
  filled_cpm_df <- ctrl_fns$fill_junction_cpm_from_star(tej_cpm_df,
                                                        sample_ids = ctrl_ids,
                                                        star_fill = star_fill,
                                                        read_cts = read_cts_dt,
                                                        star_scale = star_scale)$cpm
  
  print(glue::glue("{length(absent_tejs)} of {length(tej_junctions)} TEJs have no ",
                   "control rMATS record; {sum(is.na(star_fill$jc_intron))} TEJs are ",
                   "retained-intron junctions that STAR cannot fill."))
  print("Junction/sample values by source:")
  print(filled_cpm_df[!is.na(junction_cpm), .N, by = cpm_source])
  
  ctrl_tej_cpm_mat <- dcast(filled_cpm_df, junction ~ sample_id,
                            value.var = "junction_cpm")
  ctrl_tej_cpm_mat[, junction := tej_junctions[junction]]
  
} else {
  
  ctrl_tej_cpm_mat <- generate_norm_junction_mat(merged_ctrl_tej_df,
                                                 read_cts,
                                                 "sample_id")
  
}

# write to output
arrow::write_parquet(ctrl_tej_cpm_mat,
                     file.path(results_dir,
                               "tumor-enriched-oncofetal-splice-junction-cpm-ctrls.parquet"),
                     compression = "zstd")


# print session info
sessionInfo()

