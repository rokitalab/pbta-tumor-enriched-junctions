## Calculate TESJ differential splicing
##
## Ryan Corbett
##
## Feb 2026

# This script performs the following:
# - Loads PBTA splice event data frame and control cohort PSI matrices
# - calculates dPSIs between tumor event PSIs and control cohort PSIs
# - Determine consensus differential splicing event associated with each junction, when available
# - Filter TESJs for those associated with differential splicing event

library(tidyverse)
library(stringr)
library(data.table)

### Set directory paths
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
analysis_dir <- file.path(root_dir, "analyses", "04-tej-differential-splicing")
results_dir <- file.path(analysis_dir, "results")

# Set file paths
enr_jc_splice_events_file <- file.path(results_dir,
                                       "tumor-enriched-oncofetal-junction-splice-events.parquet")

gtex_psi_file <- file.path(root_dir, "analyses",
                           "01-ctrl-rmats-processing",
                           "results",
                           "gtex-brain-merged-psi-mat.parquet")

evodevo_psi_file <- file.path(root_dir, "analyses",
                              "01-ctrl-rmats-processing",
                              "results",
                              "evodevo-merged-postnatal-collapsed-psi-mat.parquet")

pedbrain_psi_file <- file.path(root_dir, "analyses",
                               "01-ctrl-rmats-processing",
                               "results",
                               "normal-pedbrain-merged-psi-mat.parquet")

enr_jcs_annotated_file <- file.path(root_dir, "analyses",
                                    "03-classify-tejs",
                                    "results",
                                    "tumor-enriched-oncofetal-splice-junctions-domain-expr-annotated.tsv.gz")

# Wrangle data
enr_jc_splice_event_df <- as.data.table(arrow::read_parquet(enr_jc_splice_events_file))

# Retain the original tumor-enrichment classification in each module output.
# The splice-event table is generated from rMATS records, so it does not
# itself contain this junction-level annotation.
enr_jcs_annotated_df <- read_tsv(enr_jcs_annotated_file)
criteria_by_id <- unique(data.table(id = paste0(enr_jcs_annotated_df$sample_id, "-",
                                                enr_jcs_annotated_df$junction),
                                    criteria = enr_jcs_annotated_df$criteria))

# load control cohort PSI matrices
ctrl_psi_mats <- lapply(list(gtex_psi_file,
                             evodevo_psi_file,
                             pedbrain_psi_file),
                        function(f) as.data.table(arrow::read_parquet(f)))

# control cohort PSI columns
join_cols <- c("splice_id", "splicing_case")
ctrl_cols <- unlist(lapply(ctrl_psi_mats, function(x) setdiff(names(x), join_cols)))

if (anyDuplicated(ctrl_cols)) {
  stop("Control cohort PSI matrices share column names: ",
       paste(unique(ctrl_cols[duplicated(ctrl_cols)]), collapse = ", "))
}

# each splice event must appear once per control matrix for the joins below
if (any(vapply(ctrl_psi_mats, function(x) anyDuplicated(x, by = join_cols) > 0, logical(1)))) {
  stop("Control cohort PSI matrices contain duplicate splice_id/splicing_case rows")
}

# calculate mean dPSIs between tumor and normals
enr_jc_dpsi_df <- enr_jc_splice_event_df
enr_jc_dpsi_df[, splice_id := as.character(splice_id)]
enr_jc_dpsi_df[, junction := as.character(junction)]

# join control cohort PSIs
for (ctrl_mat in ctrl_psi_mats) {
  value_cols <- setdiff(names(ctrl_mat), join_cols)
  enr_jc_dpsi_df[ctrl_mat, on = join_cols, (value_cols) := mget(paste0("i.", value_cols))]
}

# calculate dPSIs for each tumor-control cohort pair, and mean PSI and dPSI across control cohorts
ctrl_psi <- as.matrix(enr_jc_dpsi_df[, ..ctrl_cols])
enr_jc_dpsi_df[, mean_psi := rowMeans(ctrl_psi, na.rm = TRUE)]
enr_jc_dpsi_df[, mean_dpsi := rowMeans(psi - ctrl_psi, na.rm = TRUE)]
rm(ctrl_psi)

# create sample-junction id
enr_jc_dpsi_df[, id := paste0(sample_id, "-", junction)]

# define junction differential splicing classifications:
# dpsi and/or psi support an inclusion-like or skipping-like event
inclusion_supported <- enr_jc_dpsi_df[, mean_dpsi > 0.1 | (mean_psi < 0.025 & psi > 0.1)]
skipping_supported <- enr_jc_dpsi_df[, mean_dpsi < -0.1 | (mean_psi > 0.975 & psi < 0.9)]

enr_jc_dpsi_df[, type_resolved := fcase(
  # If junction type is exon inclusion and dpsi and/or psi support exon inclusion
  type == "exon inclusion" & inclusion_supported, "exon inclusion",
  # If junction type is exon skipping and dpsi and/or psi support exon skipping
  type == "exon skipping" & skipping_supported, "exon skipping",
  # If junction type is intron retention and dpsi and/or psi support intron retention
  type == "intron retention" & inclusion_supported, "intron retention",
  # If junction type is Alt SS and dpsi and/or psi support event
  type == "A3SS+" & inclusion_supported, "A3SS+",
  type == "A3SS-" & skipping_supported, "A3SS-",
  type == "A5SS+" & inclusion_supported, "A5SS+",
  type == "A5SS-" & skipping_supported, "A5SS-",
  is.nan(mean_dpsi), "Unknown",
  default = "No diff splice event"
)]
rm(inclusion_supported, skipping_supported)

### Get sample consensus diff splice events

resolved_cols <- c("id", "sample_id", "junction", "splice_id",
                   "psi", "mean_dpsi", "type_resolved")

no_event_types <- c("No diff splice event", "Unknown")

# First, identify all sample-junction pairs with single diff splice event
ids_1_n <- enr_jc_dpsi_df[!is.nan(mean_dpsi) & type_resolved != "No diff splice event",
                          .N, by = id][N == 1, id]

# extract from full df
resolved_1_n <- enr_jc_dpsi_df[id %chin% ids_1_n &
                                 !is.nan(mean_dpsi) &
                                 type_resolved != "No diff splice event",
                               ..resolved_cols]

# Next, identify sample-junction pairs associated with diff splice events of the same type
ids_1_n_collapsed <- unique(enr_jc_dpsi_df[!type_resolved %chin% no_event_types &
                                             !id %chin% ids_1_n,
                                           .(id, type_resolved)])[, .N, by = id][N == 1, id]

# extract ids from full data frame, and only retain splice event with max |dPSI|
resolved_1_n_collapsed <- enr_jc_dpsi_df[id %chin% ids_1_n_collapsed &
                                           !is.nan(mean_dpsi) &
                                           type_resolved != "No diff splice event",
                                         ..resolved_cols]
# splice_id breaks ties deterministically; without it, rows with equal
# |dPSI| are kept in input order, which is not reproducible across runs
resolved_1_n_collapsed <- unique(resolved_1_n_collapsed[order(-abs(mean_dpsi), splice_id,
                                                              na.last = TRUE)],
                                 by = "id")

# Next, take splice event with greatest mean_dPSI and assign as resolved splice event
resolved_top_dpsi <- enr_jc_dpsi_df[!type_resolved %chin% no_event_types &
                                      !id %chin% c(ids_1_n, ids_1_n_collapsed),
                                    ..resolved_cols]
resolved_top_dpsi <- unique(resolved_top_dpsi[order(-abs(mean_dpsi), splice_id,
                                                    na.last = TRUE)],
                            by = "id")

# Next, take all splice events with no records in any control cohort
resolved_na_dpsi <- enr_jc_dpsi_df[type_resolved == "Unknown" &
                                     !id %chin% c(ids_1_n,
                                                  ids_1_n_collapsed,
                                                  resolved_top_dpsi$id),
                                   .(id, sample_id, junction, splice_id,
                                     psi, mean_dpsi, type, type_resolved)]

# determine if PSI supports greater than 10% reads supporting event (psi > 0.1 for inclusion events, psi < 0.9 for loss events)
resolved_na_dpsi[, type_resolved := fcase(
  type %chin% c("A3SS+", "A5SS+", "exon inclusion") & psi > 0.1, type,
  type == "intron retention" & psi > 0.1, "intron retention",
  type %chin% c("A3SS-", "A5SS-", "exon skipping") & psi < 0.9, type,
  # otherwise keep the existing value; fcase's `default` must be length 1,
  # so use an all-TRUE condition for a row-wise fallback
  rep(TRUE, .N), type_resolved
)]
resolved_na_dpsi <- resolved_na_dpsi[type_resolved != "Unknown"]

# calculate deviation to rank splice event psis, and keep event with greatest deviation
resolved_na_dpsi[, deviation := fcase(
  type_resolved %chin% c("A3SS+", "A5SS+",
                         "exon inclusion", "intron retention"), psi,
  type_resolved %chin% c("A3SS-", "A5SS-", "exon skipping"), 1 - psi
)]
resolved_na_dpsi <- unique(resolved_na_dpsi[order(-deviation, splice_id,
                                                  na.last = TRUE)],
                           by = "id")

# merge sample junction consensus diff splice events
merged_resolved_df <- rbindlist(list(resolved_1_n,
                                     resolved_1_n_collapsed,
                                     resolved_top_dpsi,
                                     resolved_na_dpsi),
                                use.names = TRUE, fill = TRUE)
setnames(merged_resolved_df, "type_resolved", "event_type_sample")
setcolorder(merged_resolved_df, c("id", "sample_id", "junction", "splice_id",
                                  "psi", "mean_dpsi", "event_type_sample",
                                  "type", "deviation"))

rm(enr_jc_dpsi_df)

### define junction-level consensus diff splice event

# Get consensus diff splice event type for each junction:
# N diff splice event types and median mean dPSI per junction
consensus_jc_df <- merged_resolved_df[, .(type_n = .N,
                                          median_dpsi = median(mean_dpsi)),
                                      keyby = .(junction, event_type_sample)]

# Order junctions by desc freq of diff splice event types, and median dPSI;
# keep diff splice event with highest N (or higher median dPSI) as consensus call
consensus_jc_df <- unique(consensus_jc_df[order(junction, -type_n, -abs(median_dpsi),
                                                na.last = TRUE)],
                          by = "junction")
setnames(consensus_jc_df, "event_type_sample", "consensus_jc_event_type")

merged_resolved_df[consensus_jc_df, on = "junction",
                   consensus_jc_event_type := i.consensus_jc_event_type]

merged_resolved_df <- criteria_by_id[merged_resolved_df, on = "id",
                                     allow.cartesian = TRUE]
setcolorder(merged_resolved_df, c(setdiff(names(merged_resolved_df), "criteria"),
                                  "criteria"))

# sort rows so the output is reproducible across runs. Leading on junction (and
# splice_id, which embeds the same coordinates) keeps identical strings in long
# runs, which compresses far better than sample-major order; the remaining
# columns are appended so the ordering is total and therefore deterministic.
setorderv(merged_resolved_df,
          unique(c("junction", "splice_id", names(merged_resolved_df))))

merged_resolved_df <- as_tibble(merged_resolved_df)

# write tsv
write_tsv(merged_resolved_df,
          file.path(results_dir,
                    "tumor-enriched-oncofetal-junction-diff-splice-event-annotation.tsv.gz"))

# load domain-annotated, expression filtered junction df
enr_jcs_annotated_filtered_df <- enr_jcs_annotated_df %>%
  dplyr::mutate(id = paste0(sample_id, "-", junction)) %>%
  dplyr::filter(id %in% merged_resolved_df$id) %>%
  # splice_id, psi and mean_dpsi are carried through so downstream modules can
  # report the magnitude of the splicing change, not just its type. These are
  # the values of the single splice event resolved for this sample-junction
  # pair, so merged_resolved_df holds one value per id and the join adds no
  # rows. mean_dpsi is NaN where the resolved splice event has no record in
  # any control cohort (~39% of rows) -- that is "not measurable", not "no
  # change", and must not be read as zero.
  left_join(merged_resolved_df %>%
              dplyr::select(id,
                            # named _sample to match event_type_sample: this is
                            # the event resolved for THIS sample. The splice_id
                            # in recurrent-primary-tej-associated-splice-events
                            # .tsv is the junction-level representative and can
                            # differ, so the two must not be conflated.
                            splice_id_sample = splice_id,
                            psi, mean_dpsi,
                            event_type_sample, consensus_jc_event_type),
            by = "id",
            relationship = "many-to-many") %>%
  # rename sample_id col to BS_ID for downstream analyses
  dplyr::rename(Kids_First_Biospecimen_ID = sample_id)

# sort rows so the output is reproducible across runs. Leading on junction (and
# splice_id, which embeds the same coordinates) keeps identical strings in long
# runs, which compresses far better than sample-major order; the remaining
# columns are appended so the ordering is total and therefore deterministic.
enr_jcs_annotated_filtered_df <- as.data.table(enr_jcs_annotated_filtered_df)
setorderv(enr_jcs_annotated_filtered_df,
          unique(c("junction", "splice_id_sample",
                   names(enr_jcs_annotated_filtered_df))))

# write to output
arrow::write_parquet(enr_jcs_annotated_filtered_df,
              file.path(results_dir,
                        "tumor-enriched-oncofetal-diff-splice-junctions.parquet"),
              compression = "zstd")
