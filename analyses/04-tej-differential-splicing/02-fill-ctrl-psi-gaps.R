## Fill control PSI gaps for TEJ splice events
##
## Ryan Corbett
## Dec 2026
##
## 03-get-junction-diff-splicing.R compares tumor PSIs of TEJ splice events
## with control group PSIs from the 01-ctrl-rmats-processing matrices (GTEx
## brain, Evo-Devo postnatal collapsed, pediatric brain). An event with no
## rMATS record in any sample of a cohort has no row in that cohort's matrix,
## and the module 01 STAR PSI fill (which only fills samples of events the
## cohort's rMATS reports) does not reach it. For every SE/A3SS/A5SS event in
## the 01-get-junction-splice-events.R table that is missing from a control
## matrix, this script adds a row of group PSIs calculated from STAR unique
## junction reads of the cohort's reference samples, with the module 01 fill
## rules:
##   SE:        PSI = ((up + down) / 2) / ((up + down) / 2 + skip)
##   A3SS/A5SS: PSI = long / (long + short)
## A sample's STAR PSI is used only with at least CTRL_PSI_STAR_MIN_READS
## (default 8) reads over the event's junctions; group PSI is the mean over
## those samples (NA when none qualifies, as in module 01). Retained-intron
## events are not filled. Rows of events the matrix already has are unchanged.
##
## Optional settings (environment variables; defaults give the standard run):
## - DS_RESULTS_DIR: module results directory (input events table); default
##   results
## - CTRL_RESULTS_DIR: module 01 results with the three PSI matrices and the
##   Evo-Devo metadata; default 01-ctrl-rmats-processing/results
## - CTRL_PSI_DIR: output directory for the filled matrices (same file names),
##   read by 03-get-junction-diff-splicing.R; default
##   <DS_RESULTS_DIR>/ctrl-psi-gap-filled
## - CTRL_PSI_STAR_MIN_READS: minimum STAR reads for a sample's PSI; default 8

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
analysis_dir <- file.path(root_dir, "analyses", "04-tej-differential-splicing")
results_dir <- Sys.getenv("DS_RESULTS_DIR",
                          unset = file.path(analysis_dir, "results"))
ctrl_dir <- Sys.getenv("CTRL_RESULTS_DIR",
                       unset = file.path(root_dir, "analyses",
                                         "01-ctrl-rmats-processing", "results"))
out_dir <- Sys.getenv("CTRL_PSI_DIR",
                      unset = file.path(results_dir, "ctrl-psi-gap-filled"))
min_reads <- as.integer(Sys.getenv("CTRL_PSI_STAR_MIN_READS", unset = "8"))
stopifnot(!is.na(min_reads), min_reads >= 1)
if (normalizePath(out_dir, mustWork = FALSE) == normalizePath(ctrl_dir, mustWork = FALSE)) {
  stop("CTRL_PSI_DIR must differ from CTRL_RESULTS_DIR (the filled matrices ",
       "have the same file names).")
}
events_file <- file.path(results_dir,
                         "tumor-enriched-oncofetal-junction-splice-events.parquet")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
print(glue::glue("Control PSI matrices: {ctrl_dir}"))
print(glue::glue("Filled matrices: {out_dir} (>= {min_reads} STAR reads)"))
control_sj_file <- file.path(data_dir, "SJ.merged.control-cohort.tsv.gz")

psi_files <- c(gtex = "gtex-brain-merged-psi-mat.parquet",
               evodevo = "evodevo-merged-postnatal-collapsed-psi-mat.parquet",
               pedbrain = "normal-pedbrain-merged-psi-mat.parquet")

## Reference samples and groups ---------------------------------------------

ctrl_hist <- read_tsv(file.path(root_dir, "analyses", "00-create-cohort-histologies",
                                "results", "control-cohort-histologies.tsv"),
                      col_types = cols(.default = "c"))
groups <- rbindlist(list(
  read_tsv(file.path(data_dir, "histologies.tsv"), guess_max = 1e5, show_col_types = FALSE) %>%
    dplyr::filter(Kids_First_Biospecimen_ID %in% ctrl_hist$sample_id[ctrl_hist$cohort == "GTEx"]) %>%
    dplyr::transmute(sample_id = Kids_First_Biospecimen_ID, group = gtex_subgroup,
                     matrix = "gtex", cohort_prefix = "gtex"),
  read_tsv(file.path(ctrl_dir, "evodevo-brain-prenatal-week-binned-metadata.tsv"),
           show_col_types = FALSE) %>%
    dplyr::filter(Kids_First_Biospecimen_ID %in% ctrl_hist$sample_id[ctrl_hist$cohort == "Evo-devo"],
                  !is.na(evodevo_postnatal_group)) %>%
    dplyr::transmute(sample_id = Kids_First_Biospecimen_ID, group = evodevo_postnatal_group,
                     matrix = "evodevo", cohort_prefix = "evodevo"),
  read_tsv(file.path(data_dir, "ped-normal-brain-histologies.tsv"), show_col_types = FALSE) %>%
    dplyr::filter(sample_id %in% ctrl_hist$sample_id[ctrl_hist$cohort == "Pediatric brain"]) %>%
    dplyr::transmute(sample_id, group = primary_site, matrix = "pedbrain",
                     cohort_prefix = "normal_ped_brain")
))
print(groups[, .(n_samples = .N, n_groups = uniqueN(group)), by = matrix])

rmats_mats <- lapply(psi_files, function(f) as.data.table(arrow::read_parquet(file.path(ctrl_dir, f))))
for (m in names(rmats_mats)) {
  if (!setequal(setdiff(names(rmats_mats[[m]]), c("splice_id", "splicing_case")),
                unique(groups[matrix == m, group]))) {
    stop(glue::glue("Groups for {m} do not match the rMATS PSI matrix columns."))
  }
}

## Events and their junction introns ----------------------------------------

events <- unique(as.data.table(arrow::read_parquet(events_file,
                                                    col_select = c("splice_id", "splicing_case"))))
events <- events[splicing_case %chin% c("SE", "A3SS", "A5SS")]

# splice_id: chr:a1-a2_b1-b2_c1-c2_strand with 1-based starts
# SE: target exon, upstream exon, downstream exon
# A3SS/A5SS: long exon, short exon, flanking exon
id_re <- "^(.+):([0-9]+)-([0-9]+)_([0-9]+)-([0-9]+)_([0-9]+)-([0-9]+)_([+-])$"
if (!all(grepl(id_re, events$splice_id))) stop("Unexpected splice_id format.")
m <- regmatches(events$splice_id, regexec(id_re, events$splice_id))
m <- do.call(rbind, m)
events[, chr := m[, 2]]
events[, `:=`(a1 = as.integer(m[, 3]), a2 = as.integer(m[, 4]), b1 = as.integer(m[, 5]),
              b2 = as.integer(m[, 6]), c1 = as.integer(m[, 7]), c2 = as.integer(m[, 8]))]
rm(m)
# intron coordinates (1-based, inclusive); role inc = inclusion, skip = exclusion
introns <- rbind(
  events[splicing_case == "SE", .(splice_id, splicing_case, role = "inc", chr,
                                  start = b2 + 1L, end = a1 - 1L)],
  events[splicing_case == "SE", .(splice_id, splicing_case, role = "inc", chr,
                                  start = a2 + 1L, end = c1 - 1L)],
  events[splicing_case == "SE", .(splice_id, splicing_case, role = "skip", chr,
                                  start = b2 + 1L, end = c1 - 1L)],
  # A3SS/A5SS: flanking exon upstream (genomic) of the long/short exons, or downstream
  events[splicing_case != "SE" & c2 < a1, .(splice_id, splicing_case, role = "inc", chr,
                                            start = c2 + 1L, end = a1 - 1L)],
  events[splicing_case != "SE" & c2 < a1, .(splice_id, splicing_case, role = "skip", chr,
                                            start = c2 + 1L, end = b1 - 1L)],
  events[splicing_case != "SE" & c2 >= a1, .(splice_id, splicing_case, role = "inc", chr,
                                             start = a2 + 1L, end = c1 - 1L)],
  events[splicing_case != "SE" & c2 >= a1, .(splice_id, splicing_case, role = "skip", chr,
                                             start = b2 + 1L, end = c1 - 1L)]
)
if (any(introns$end < introns$start)) stop("Some event introns have negative length.")
n_roles <- introns[, .N, by = .(splice_id, splicing_case)]
expected <- fifelse(n_roles$splicing_case == "SE", 3L, 2L)
if (any(n_roles$N != expected)) stop("Unexpected number of junctions for some events.")
print(events[, .N, by = splicing_case])

## STAR reads for those introns in the reference samples ----------------------

ids_file <- tempfile(); lookup_file <- tempfile(); star_file <- tempfile()
on.exit(unlink(c(ids_file, lookup_file, star_file)), add = TRUE)
writeLines(unique(groups$sample_id), ids_file)
fwrite(unique(introns[, .(chr, start, end)]), lookup_file, sep = "\t", col.names = FALSE)
header <- names(fread(cmd = glue::glue("zcat {shQuote(control_sj_file)} | head -n 1")))
col_idx <- match(c("sample_id", "chr", "intron_start", "intron_end", "unique_reads"), header)
awk_program <- paste(
  "BEGIN { FS=OFS=\"\\t\" }",
  "FILENAME==ARGV[1] { ids[$1]=1; next }",
  "FILENAME==ARGV[2] { wanted[$1 FS $2 FS $3]=1; next }",
  "FNR==1 { next }",
  "($s in ids) && $u > 0 && (($c FS $a FS $b) in wanted) { print $s, $c, $a, $b, $u }"
)
awk_vars <- paste0("-v ", c("s", "c", "a", "b", "u"), "=", col_idx, collapse = " ")
print("Scanning the control SJ file...")
status <- system2("bash", c("-c", shQuote(paste(
  "zcat", shQuote(control_sj_file), "| awk", awk_vars, shQuote(awk_program),
  shQuote(ids_file), shQuote(lookup_file), "-"))), stdout = star_file)
if (status != 0) stop("Failed to scan the control SJ file.")
star <- fread(star_file, header = FALSE,
              col.names = c("sample_id", "chr", "start", "end", "reads"),
              colClasses = c("character", "character", "integer", "integer", "integer"))
star <- star[, .(reads = sum(reads)), by = .(sample_id, chr, start, end)]

# per sample and event: inclusion and skipping junction reads (sparse: only
# sample-event pairs with any reads)
se <- merge(introns, star, by = c("chr", "start", "end"), allow.cartesian = TRUE)
star_psi <- dcast(se, splice_id + splicing_case + sample_id ~ role,
                  value.var = "reads", fun.aggregate = sum, fill = 0L)
if (!"inc" %in% names(star_psi)) star_psi[, inc := 0L]
if (!"skip" %in% names(star_psi)) star_psi[, skip := 0L]
star_psi[, n_inc_jc := fifelse(splicing_case == "SE", 2, 1)]
star_psi[, star_reads := inc + skip]
star_psi[, star_psi := (inc / n_inc_jc) / (inc / n_inc_jc + skip)]
star_psi[, usable := star_reads >= min_reads]
arrow::write_parquet(star_psi[, .(splice_id, splicing_case, sample_id, inc, skip,
                                  star_reads, star_psi, usable)],
                     file.path(out_dir, "star-ctrl-psi-gap-sample.parquet"), compression = "zstd")
print(glue::glue("{nrow(star_psi)} sample-event pairs with STAR reads; ",
                 "{sum(star_psi$usable)} with >= {min_reads} reads."))

## Group means ----------------------------------------------------------------

group_means <- function(psi_long) {
  # psi_long: splice_id, splicing_case, sample_id, psi (non-missing values only)
  x <- merge(psi_long, groups[, .(sample_id, group, matrix)], by = "sample_id",
             allow.cartesian = TRUE)
  x <- x[, .(psi = mean(psi)), by = .(matrix, splice_id, splicing_case, group)]
  lapply(setNames(names(psi_files), names(psi_files)), function(m) {
    w <- dcast(x[matrix == m], splice_id + splicing_case ~ group, value.var = "psi")
    for (g in setdiff(unique(groups[matrix == m, group]), names(w))) set(w, j = g, value = NA_real_)
    w
  })
}
key <- function(dt) paste(dt$splice_id, dt$splicing_case)
star_use <- star_psi[usable == TRUE, .(splice_id, splicing_case, sample_id, psi = star_psi)]
star_means <- group_means(star_use)

## Fill missing rows per matrix ----------------------------------------------

counts <- list()
for (m in names(psi_files)) {
  have <- key(rmats_mats[[m]])
  absent <- events[!key(events) %chin% have, .(splice_id, splicing_case)]
  absent[, in_other := key(absent) %chin% unlist(lapply(rmats_mats[setdiff(names(rmats_mats), m)], key))]
  add <- star_means[[m]][key(star_means[[m]]) %chin% key(absent)]
  out <- rbind(rmats_mats[[m]], add, use.names = TRUE, fill = TRUE)
  if (anyDuplicated(out[, .(splice_id, splicing_case)])) stop("Duplicate rows after filling.")
  arrow::write_parquet(out, file.path(out_dir, psi_files[[m]]), compression = "zstd")
  absent[, added := key(absent) %chin% key(add)]
  absent[, gap := fifelse(in_other, "missing from this cohort only",
                          "missing from all three cohorts")]
  counts[[m]] <- absent[, .(n_events_missing = .N, n_rows_added = sum(added)),
                        by = .(splicing_case, gap)][, matrix := m]
}
counts <- rbindlist(counts)
setcolorder(counts, c("matrix", "splicing_case", "gap"))
print(counts)
fwrite(counts, file.path(out_dir, "ctrl-psi-gap-fill-summary.tsv"), sep = "\t")

sessionInfo()
