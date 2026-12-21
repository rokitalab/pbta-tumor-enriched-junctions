## STAR-derived control junction CPM matrices for PBTA junctions absent from
## the control rMATS matrices
##
## Ryan Corbett
## Dec 2026
##
## PBTA junctions that are missing from a control junction CPM matrix
## (01-ctrl-rmats-processing) get control CPMs from STAR unique reads of the
## matrix's reference samples, on the rMATS scale used by the STAR-filled
## matrices:
##   CPM = STAR unique reads / rMATS used_read_count * 1e6 * star_scale
## where star_scale is the per-sample factor estimated in
## 01-ctrl-rmats-processing (star-fill-diagnostics sample summaries). Samples
## without STAR reads for a junction have CPM 0. Groups and summary functions
## match 01-ctrl-rmats-processing: mean, except the prenatal week-binned
## matrix, which is a median. Retained-intron junctions are skipped (they have
## no STAR intron).
##
## 01-classify-tumor-enriched-junctions.R uses these rows to fill control
## matrix cells of junctions missing from only some cohorts, and to classify
## tumor-specific candidates that have unique reads in a reference sample;
## 02-classify-oncofetal-junctions.R adds the Evo-Devo rows.
##
## Optional settings (environment variables; defaults give the standard run):
## - CTRL_RESULTS_DIR: STAR-filled control results (matrices, scale factors,
##   Evo-Devo metadata); default 01-ctrl-rmats-processing/results
## - TEJ_RESULTS_DIR: module results directory; default results
## - STAR_ONLY_CTRL_DIR: output directory; default
##   <TEJ_RESULTS_DIR>/star-only-ctrl-matrices
## - TEJ_SAMPLE_IDS: file of PBTA sample IDs (one per line) whose junctions
##   are candidates; default all samples in the PBTA junction CPM file
## - STAR_ONLY_SCOPE: "per-matrix" (default) writes, for each output matrix,
##   rows for the candidate junctions absent from that control matrix (so
##   junctions missing from only some cohorts are covered); "all" writes rows
##   only for junctions absent from all three step-01 matrices (GTEx brain,
##   postnatal Evo-Devo, pediatric brain)

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
analysis_dir <- file.path(root_dir, "analyses", "03-classify-tejs")
ctrl_results_dir <- Sys.getenv(
  "CTRL_RESULTS_DIR",
  unset = file.path(root_dir, "analyses", "01-ctrl-rmats-processing", "results")
)
results_dir <- Sys.getenv("TEJ_RESULTS_DIR",
                          unset = file.path(analysis_dir, "results"))
out_dir <- Sys.getenv("STAR_ONLY_CTRL_DIR",
                      unset = file.path(results_dir, "star-only-ctrl-matrices"))
if (!nzchar(out_dir)) stop("STAR_ONLY_CTRL_DIR is set but empty.")
sample_ids_file <- Sys.getenv("TEJ_SAMPLE_IDS", unset = "")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
print(glue::glue("Control results: {ctrl_results_dir}"))
print(glue::glue("Output: {out_dir}"))
star_diag_dir <- file.path(ctrl_results_dir, "star-fill-diagnostics")
if (!dir.exists(star_diag_dir)) {
  stop(glue::glue("{star_diag_dir} not found: run 01-ctrl-rmats-processing with ",
                  "the STAR CPM fill on (the default)."))
}

pbta_junction_file <- file.path(root_dir, "analyses",
                                "02-pbta-junction-processing", "results",
                                "pbta-merged-norm-batch-corrected-junction-cts.parquet")
control_sj_file <- file.path(data_dir, "SJ.merged.control-cohort.tsv.gz")
ctrl_hist_file <- file.path(root_dir, "analyses", "00-create-cohort-histologies",
                            "results", "control-cohort-histologies.tsv")

## Candidate junctions -------------------------------------------------------

pbta_ds <- arrow::open_dataset(pbta_junction_file)
if (nzchar(sample_ids_file)) {
  sample_ids <- unique(readLines(sample_ids_file))
  pbta_ds <- pbta_ds %>% dplyr::filter(sample_id %in% sample_ids)
} else {
  sample_ids <- pbta_ds %>% dplyr::distinct(sample_id) %>% dplyr::collect() %>%
    dplyr::pull(sample_id)
}
pbta_jcs <- pbta_ds %>%
  dplyr::distinct(junction) %>%
  dplyr::collect() %>%
  dplyr::pull(junction)

scope <- Sys.getenv("STAR_ONLY_SCOPE", unset = "per-matrix")
stopifnot(scope %in% c("all", "per-matrix"))
ctrl_matrix_jcs <- function(prefix) {
  arrow::read_parquet(file.path(ctrl_results_dir,
                                glue::glue("{prefix}-norm-junction-sd-mat.parquet")),
                      col_select = "junction")$junction
}
step01_prefixes <- c("gtex-brain-merged", "evodevo-merged-postnatal",
                     "normal-pedbrain-merged")
all_prefixes <- c("gtex-brain-merged", "evodevo-merged-postnatal",
                  "evodevo-merged-postnatal-stage",
                  "evodevo-merged-prenatal-week-binned", "normal-pedbrain-merged")
# candidate junctions for each output matrix
if (scope == "all") {
  ctrl_jcs <- unique(unlist(lapply(step01_prefixes, ctrl_matrix_jcs)))
  absent_jcs <- setdiff(pbta_jcs, ctrl_jcs)
  matrix_cands <- setNames(rep(list(absent_jcs), length(all_prefixes)), all_prefixes)
} else {
  matrix_cands <- setNames(lapply(all_prefixes, function(p) setdiff(pbta_jcs, ctrl_matrix_jcs(p))),
                           all_prefixes)
}

# splice junctions only (retained introns have no STAR intron)
cand <- data.table(junction = unique(unlist(matrix_cands)))
cand[, `:=`(
  chr = sub(":.*", "", junction),
  up_end = as.integer(sub("^[^:]+:[0-9]+-([0-9]+)_.*$", "\\1", junction)),
  down_start = as.integer(sub("^.*_([0-9]+)-[0-9]+$", "\\1", junction))
)]
cand <- cand[!is.na(up_end) & !is.na(down_start) & down_start - up_end >= 2L]
cand[, `:=`(intron_start = up_end + 1L, intron_end = down_start - 1L)]
print(glue::glue("{length(pbta_jcs)} junctions in {length(sample_ids)} samples; ",
                 "{nrow(cand)} splice junctions absent from the control ",
                 "matrices (scope: {scope})."))
for (p in names(matrix_cands)) {
  matrix_cands[[p]] <- intersect(matrix_cands[[p]], cand$junction)
  print(glue::glue("  {p}: {length(matrix_cands[[p]])} candidate junctions"))
}

## Reference samples, groups, read counts and scale factors ------------------

ctrl_hist <- read_tsv(ctrl_hist_file, col_types = cols(.default = "c"))

# GTEx brain: by gtex_subgroup
gtex_groups <- read_tsv(file.path(data_dir, "histologies.tsv"),
                        guess_max = 1e5, show_col_types = FALSE) %>%
  dplyr::filter(Kids_First_Biospecimen_ID %in%
                  ctrl_hist$sample_id[ctrl_hist$cohort == "GTEx"]) %>%
  dplyr::transmute(sample_id = Kids_First_Biospecimen_ID, group = gtex_subgroup)

# Evo-Devo: groups as written by 02-create-evodevo-matrices.R
evodevo_meta <- read_tsv(file.path(ctrl_results_dir,
                                   "evodevo-brain-prenatal-week-binned-metadata.tsv"),
                         show_col_types = FALSE) %>%
  dplyr::filter(Kids_First_Biospecimen_ID %in%
                  ctrl_hist$sample_id[ctrl_hist$cohort == "Evo-devo"])
evodevo_group <- function(col) {
  evodevo_meta %>%
    dplyr::filter(!is.na(.data[[col]])) %>%
    dplyr::transmute(sample_id = Kids_First_Biospecimen_ID, group = .data[[col]])
}

# pediatric brain: by primary_site
pedbrain_groups <- read_tsv(file.path(data_dir, "ped-normal-brain-histologies.tsv"),
                            show_col_types = FALSE) %>%
  dplyr::filter(sample_id %in%
                  ctrl_hist$sample_id[ctrl_hist$cohort == "Pediatric brain"]) %>%
  dplyr::transmute(sample_id, group = primary_site)

read_cts <- function(file) {
  read_tsv(file.path(data_dir, file), show_col_types = FALSE) %>%
    dplyr::transmute(sample_id = sub("_.*", "", sample_id), used_read_count)
}
scale_factors <- function(prefix) {
  read_tsv(file.path(star_diag_dir, glue::glue("{prefix}-star-fill-sample-summary.tsv")),
           show_col_types = FALSE) %>%
    dplyr::select(sample_id, star_scale)
}

# one entry per output matrix
matrix_sets <- list(
  list(prefix = "gtex-brain-merged", groups = gtex_groups,
       read_file = "gtex_input_read_counts.tsv", scale = "gtex-brain",
       summary = "mean"),
  list(prefix = "evodevo-merged-postnatal",
       groups = evodevo_group("evodevo_postnatal_group"),
       read_file = "evodevo_input_read_counts.tsv",
       scale = "evodevo-merged-postnatal", summary = "mean"),
  list(prefix = "evodevo-merged-postnatal-stage",
       groups = evodevo_group("evodevo_postnatal_stage_group"),
       read_file = "evodevo_input_read_counts.tsv",
       scale = "evodevo-merged-postnatal-stage", summary = "mean"),
  list(prefix = "evodevo-merged-prenatal-week-binned",
       groups = evodevo_group("evodevo_prenatal_week_group"),
       read_file = "evodevo_input_read_counts.tsv",
       scale = "evodevo-merged-prenatal-week-binned", summary = "median"),
  list(prefix = "normal-pedbrain-merged", groups = pedbrain_groups,
       read_file = "normal_ped_brain_input_read_counts.tsv",
       scale = "normal-pedbrain", summary = "mean")
)

# per-sample CPM factor: 1e6 * star_scale / used_read_count
sample_info <- rbindlist(lapply(matrix_sets, function(x) {
  as.data.table(x$groups) %>%
    merge(as.data.table(read_cts(x$read_file)), by = "sample_id", all.x = TRUE) %>%
    merge(as.data.table(scale_factors(x$scale)), by = "sample_id", all.x = TRUE) %>%
    .[, prefix := x$prefix]
}))
if (anyNA(sample_info$used_read_count) || anyNA(sample_info$star_scale)) {
  stop("Every reference sample needs an rMATS read count and a STAR scale factor.")
}
sample_info[, cpm_factor := 1e6 * star_scale / used_read_count]
print(sample_info[, .(n_samples = uniqueN(sample_id), n_groups = uniqueN(group)),
                  by = prefix])

## STAR unique reads for the candidate introns --------------------------------

ref_ids <- unique(sample_info$sample_id)
ids_file <- tempfile(fileext = ".txt")
lookup_file <- tempfile(fileext = ".tsv")
star_file <- tempfile(fileext = ".tsv")
on.exit(unlink(c(ids_file, lookup_file, star_file)), add = TRUE)
writeLines(ref_ids, ids_file)
fwrite(unique(cand[, .(chr, intron_start, intron_end)]), lookup_file,
       sep = "\t", col.names = FALSE)

header <- names(fread(cmd = glue::glue("zcat {shQuote(control_sj_file)} | head -n 1")))
col_idx <- match(c("sample_id", "chr", "intron_start", "intron_end", "unique_reads"),
                 header)
stopifnot(!anyNA(col_idx))
awk_program <- paste(
  "BEGIN { FS=OFS=\"\\t\" }",
  "FILENAME==ARGV[1] { ids[$1]=1; next }",
  "FILENAME==ARGV[2] { wanted[$1 FS $2 FS $3]=1; next }",
  "FNR==1 { next }",
  "($s in ids) && $u > 0 && (($c FS $a FS $b) in wanted) { print $s, $c, $a, $b, $u }"
)
awk_vars <- paste0("-v ", c("s", "c", "a", "b", "u"), "=", col_idx, collapse = " ")
cmd <- paste("zcat", shQuote(control_sj_file), "| awk", awk_vars,
             shQuote(awk_program), shQuote(ids_file), shQuote(lookup_file), "-")
print("Scanning the control SJ file...")
status <- system2("bash", c("-c", shQuote(cmd)), stdout = star_file)
if (status != 0) stop("Failed to scan the control SJ file.")

star <- fread(star_file, header = FALSE,
              col.names = c("sample_id", "chr", "intron_start", "intron_end",
                            "unique_reads"),
              colClasses = c("character", "character", "integer", "integer",
                             "integer"))
if (anyDuplicated(star[, .(sample_id, chr, intron_start, intron_end)])) {
  stop("The control SJ file has more than one row per sample and intron.")
}
print(glue::glue("{nrow(star)} STAR sample-intron rows with unique reads."))

# map introns to candidate junctions (an intron can belong to several)
star_jc <- merge(star, cand[, .(junction, chr, intron_start, intron_end)],
                 by = c("chr", "intron_start", "intron_end"),
                 allow.cartesian = TRUE)

# Per-sample STAR-derived CPMs. Only samples with unique reads are listed; every
# other reference sample (see the sample table below) has CPM 0 for the
# junction. A sample's read count and scale factor are the same in every
# matrix it belongs to.
sample_cpm_info <- unique(sample_info[, .(sample_id, used_read_count,
                                          star_scale, cpm_factor)])
if (anyDuplicated(sample_cpm_info$sample_id)) {
  stop("A reference sample has more than one read count or STAR scale factor.")
}
sample_cpm <- merge(star_jc[, .(junction, sample_id, unique_reads)],
                    sample_cpm_info, by = "sample_id")
sample_cpm[, star_cpm := unique_reads * cpm_factor]
setcolorder(sample_cpm, c("junction", "sample_id", "unique_reads",
                          "used_read_count", "star_scale", "star_cpm"))
sample_cpm[, cpm_factor := NULL]
setkey(sample_cpm, junction, sample_id)
arrow::write_parquet(sample_cpm,
                     file.path(out_dir, "star-only-ctrl-junction-sample-cpm.parquet"),
                     compression = "zstd")

# Reference samples: the matrix and group each belongs to, with the values
# used to calculate its CPMs.
fwrite(sample_info[, .(matrix = prefix, group, sample_id, used_read_count,
                       star_scale)],
       file.path(out_dir, "star-only-ctrl-samples.tsv"), sep = "\t")
rm(sample_cpm)

## Summarize by group ---------------------------------------------------------

summarize_set <- function(x) {
  info <- sample_info[prefix == x$prefix]
  group_n <- info[, .(n = .N), by = group]
  vals <- merge(star_jc[junction %chin% matrix_cands[[x$prefix]],
                        .(junction, sample_id, unique_reads)],
                info[, .(sample_id, group, cpm_factor)], by = "sample_id")
  vals[, cpm := unique_reads * cpm_factor]

  # every candidate x group starts at CPM 0 in all samples
  grid <- CJ(junction = matrix_cands[[x$prefix]], group = group_n$group, unique = TRUE)
  grid <- merge(grid, group_n, by = "group")

  if (x$summary == "mean") {
    agg <- vals[, .(s = sum(cpm), ss = sum(cpm^2)), by = .(junction, group)]
    grid <- merge(grid, agg, by = c("junction", "group"), all.x = TRUE)
    grid[is.na(s), `:=`(s = 0, ss = 0)]
    grid[, ct := s / n]
  } else {
    # median over all group samples, padding samples without reads with 0
    agg <- merge(vals, group_n, by = "group")[
      , .(med = median(c(cpm, rep(0, n[1] - .N)))), by = .(junction, group)]
    grid <- merge(grid, agg, by = c("junction", "group"), all.x = TRUE)
    grid[, ct := fcoalesce(med, 0)]
    agg2 <- vals[, .(s = sum(cpm), ss = sum(cpm^2)), by = .(junction, group)]
    grid <- merge(grid, agg2, by = c("junction", "group"), all.x = TRUE)
    grid[is.na(s), `:=`(s = 0, ss = 0)]
  }
  # sample SD over all group samples (NA for a single-sample group)
  grid[, sd := fifelse(n > 1, sqrt(pmax(ss - s^2 / n, 0) / (n - 1)), NA_real_)]

  ct <- dcast(grid, junction ~ group, value.var = "ct")
  sd <- dcast(grid, junction ~ group, value.var = "sd")
  arrow::write_parquet(ct, file.path(out_dir,
                                     glue::glue("{x$prefix}-norm-junction-ct-mat.parquet")))
  arrow::write_parquet(sd, file.path(out_dir,
                                     glue::glue("{x$prefix}-norm-junction-sd-mat.parquet")))
  tibble(prefix = x$prefix, n_junctions = nrow(ct),
         n_with_reads = uniqueN(vals$junction))
}

summary_df <- bind_rows(lapply(matrix_sets, summarize_set))
print(summary_df)
write_tsv(summary_df, file.path(out_dir, "star-only-ctrl-matrix-summary.tsv"))

sessionInfo()
