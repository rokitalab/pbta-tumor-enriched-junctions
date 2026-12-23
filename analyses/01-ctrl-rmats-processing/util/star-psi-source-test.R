## Are STAR-derived and rMATS-derived PSIs comparable?
##
## For a random set of ~500 control splice events (SE, A3SS, A5SS) with rMATS
## PSI in some samples and missing in others, PSI is recalculated from STAR
## unique junction reads (SJ.merged.control-cohort.tsv.gz) as a junction-count
## PSI in which every junction has the same effective length:
##   SE:        PSI = ((up + down) / 2) / ((up + down) / 2 + skip)
##   A3SS/A5SS: PSI = long / (long + short)
## (up/down: inclusion junction reads; skip: skipping junction reads; long /
## short: junction reads of the long / short exon).
##
## rMATS IncLevel1 differs in how it counts inclusion: for SE, IJC counts a
## read spanning both inclusion junctions once and IncFormLen is shorter than
## two junctions for exons shorter than a read; for A3SS/A5SS, IJC adds
## unspliced reads crossing the short exon's splice site
## (across_short_boundary_count) and IncFormLen includes that boundary. The
## same junction-count PSI is therefore also calculated from the rMATS
## per-junction counts ("rMATS per-junction PSI"), to separate counting
## differences from differences between the two sources. The earlier
## length-normalized version (junction counts / IncFormLen, SkipFormLen) is
## kept as `star_psi_len` for comparison.
##
## Retained-intron events are excluded: their inclusion counts are exon-intron
## boundary reads, which STAR junction files do not contain.
##
## Cohorts: Evo-Devo (prenatal and postnatal) and pediatric brain. GTEx is not
## included: its raw rMATS files hold every tissue and are too large to load
## for this test.
##
## Usage (from analyses/01-ctrl-rmats-processing, in the project container):
##   Rscript --vanilla util/star-psi-source-test.R [n_events]

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
n_events <- if (length(args) >= 1) as.integer(args[1]) else 500L
set.seed(2026)

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
module_dir <- file.path(root_dir, "analyses", "01-ctrl-rmats-processing")
out_dir <- file.path(module_dir, "results-star-fill-scaled", "psi-source-test")
plot_dir <- file.path(out_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

control_sj_file <- file.path(data_dir, "SJ.merged.control-cohort.tsv.gz")
ctrl_hist <- read_tsv(file.path(root_dir, "analyses", "00-create-cohort-histologies",
                                "results", "control-cohort-histologies.tsv"),
                      col_types = cols(.default = "c"))

cohorts <- list(
  "Evo-devo" = list(prefix = "evodevo",
                    samples = ctrl_hist$sample_id[ctrl_hist$cohort == "Evo-devo"]),
  "Pediatric brain" = list(prefix = "normal_ped_brain",
                           samples = ctrl_hist$sample_id[ctrl_hist$cohort == "Pediatric brain"])
)
event_types <- c("SE", "A3SS", "A5SS")
# events per type: half SE, a quarter each A3SS and A5SS
n_by_type <- c(SE = round(n_events / 2), A3SS = round(n_events / 4))
n_by_type["A5SS"] <- n_events - sum(n_by_type)

# Okabe-Ito
okabe <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00",
           "#CC79A7", "#999999")
theme_set(theme_bw(base_size = 11))

## Load rMATS events ---------------------------------------------------------

# intron coordinates (1-based, inclusive) of each event's junctions;
# rMATS start columns are 0-based, end columns 1-based
add_introns <- function(df, type) {
  if (type == "SE") {
    df[, `:=`(
      inc1_start = upstreamEE + 1L, inc1_end = exonStart_0base,
      inc2_start = exonEnd + 1L, inc2_end = downstreamES,
      skip_start = upstreamEE + 1L, skip_end = downstreamES,
      alt_len = exonEnd - exonStart_0base
    )]
  } else {
    # flanking exon upstream (genomic) of the long/short exons, or downstream
    up <- df$flankingEE <= df$longExonStart_0base
    df[, `:=`(
      inc1_start = fifelse(up, flankingEE + 1L, longExonEnd + 1L),
      inc1_end = fifelse(up, longExonStart_0base, flankingES),
      inc2_start = NA_integer_, inc2_end = NA_integer_,
      skip_start = fifelse(up, flankingEE + 1L, shortEE + 1L),
      skip_end = fifelse(up, shortES, flankingES),
      # length of the alternative region (long minus short exon)
      alt_len = (longExonEnd - longExonStart_0base) - (shortEE - shortES)
    )]
  }
  df
}

load_events <- function(type) {
  rbindlist(imap(cohorts, function(x, cohort) {
    df <- qs2::qs_read(file.path(data_dir, glue::glue("{x$prefix}-rmats_merged_raw_{type}.qs2")),
                       nthreads = if (qs2:::check_TBB()) 8L else 1L)
    setDT(df)
    if (is.factor(df$sample_id)) df[, sample_id := as.character(sample_id)]
    df[, sample_id := sub("_.*", "", sample_id)]
    df <- df[sample_id %chin% x$samples]
    coord_cols <- rmats_event_coord_cols[[type]]
    df[, (coord_cols) := lapply(.SD, as.integer), .SDcols = coord_cols]
    count_cols <- if (type == "SE") {
      c("upstream_to_target_count", "target_to_downstream_count", "upstream_to_downstream_count")
    } else c("long_to_flanking_count", "short_to_flanking_count")
    keep <- c("sample_id", "geneSymbol", "chr", "strand", coord_cols, "IJC_SAMPLE_1",
              "SJC_SAMPLE_1", "IncFormLen", "SkipFormLen", "IncLevel1", count_cols)
    df <- df[, ..keep]
    if (type == "SE") {
      setnames(df, count_cols, c("rm_inc1", "rm_inc2", "rm_skip"))
      df[, splice_id := paste0(chr, ":", exonStart_0base, "-", exonEnd, "_", upstreamES, "-",
                               upstreamEE, "_", downstreamES, "-", downstreamEE, "_", strand)]
    } else {
      setnames(df, count_cols, c("rm_inc1", "rm_skip"))
      df[, rm_inc2 := 0L]
      df[, splice_id := paste0(chr, ":", longExonStart_0base, "-", longExonEnd, "_", shortES,
                               "-", shortEE, "_", flankingES, "-", flankingEE, "_", strand)]
    }
    df <- add_introns(df, type)
    df[, `:=`(cohort = cohort, event_type = type)]
    df[, c("sample_id", "cohort", "event_type", "splice_id", "geneSymbol", "chr",
           "inc1_start", "inc1_end", "inc2_start", "inc2_end", "skip_start", "skip_end",
           "alt_len", "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IncFormLen", "SkipFormLen",
           "IncLevel1", "rm_inc1", "rm_inc2", "rm_skip"), with = FALSE]
  }))
}

source(file.path(module_dir, "util", "rmats-processing-functions.R"))

n_samples_total <- sum(lengths(map(cohorts, "samples")))
selected <- list()
for (type in event_types) {
  print(glue::glue("Loading {type} rMATS events..."))
  ev <- load_events(type)
  ev <- unique(ev, by = c("sample_id", "splice_id"))

  # eligible: rMATS PSI in >= 3 samples and missing (no record or NA) in >= 3
  elig <- ev[, .(n_psi = sum(!is.na(IncLevel1))), by = splice_id][
    n_psi >= 3 & n_samples_total - n_psi >= 3]
  pick <- sample(elig$splice_id, min(n_by_type[[type]], nrow(elig)))
  print(glue::glue("{type}: {nrow(elig)} eligible events, {length(pick)} selected."))
  selected[[type]] <- ev[splice_id %chin% pick]
  rm(ev); gc()
}
ev <- rbindlist(selected)

## STAR junction reads for the selected events ------------------------------

samples <- rbindlist(imap(cohorts, ~ data.table(sample_id = .x$samples, cohort = .y)))
introns <- unique(rbind(
  ev[, .(chr, start = inc1_start, end = inc1_end)],
  ev[!is.na(inc2_start), .(chr, start = inc2_start, end = inc2_end)],
  ev[, .(chr, start = skip_start, end = skip_end)]
))
ids_file <- tempfile(); lookup_file <- tempfile(); star_file <- tempfile()
writeLines(samples$sample_id, ids_file)
fwrite(introns, lookup_file, sep = "\t", col.names = FALSE)
header <- names(fread(cmd = glue::glue("zcat {shQuote(control_sj_file)} | head -n 1")))
col_idx <- match(c("sample_id", "chr", "intron_start", "intron_end", "unique_reads"), header)
awk_program <- paste(
  "BEGIN { FS=OFS=\"\\t\" }",
  "FILENAME==ARGV[1] { ids[$1]=1; next }",
  "FILENAME==ARGV[2] { wanted[$1 FS $2 FS $3]=1; next }",
  "FNR==1 { next }",
  "($s in ids) && (($c FS $a FS $b) in wanted) { print $s, $c, $a, $b, $u }"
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
missing_star <- setdiff(samples$sample_id, star$sample_id)
if (length(missing_star) > 0) {
  warning(glue::glue("{length(missing_star)} sample(s) have no STAR rows for these introns."))
}

## Sample x event table -------------------------------------------------------

events <- unique(ev[, .(splice_id, event_type, geneSymbol, chr, inc1_start, inc1_end,
                        inc2_start, inc2_end, skip_start, skip_end, alt_len)],
                 by = "splice_id")
grid <- CJ(splice_id = events$splice_id, sample_id = samples$sample_id)
grid[samples, on = "sample_id", cohort := i.cohort]
grid <- events[grid, on = "splice_id"]
grid <- ev[, .(sample_id, splice_id, IJC_SAMPLE_1, SJC_SAMPLE_1, IncFormLen, SkipFormLen,
               IncLevel1, rm_inc1, rm_inc2, rm_skip)][grid, on = .(sample_id, splice_id)]

if (nrow(grid) != nrow(events) * nrow(samples) ||
    anyDuplicated(grid, by = c("splice_id", "sample_id"))) {
  stop("The sample x event table must have one row per sample and event.")
}

# STAR reads per junction (update joins keep one row per sample and event)
grid[, `:=`(star_inc1 = 0L, star_inc2 = 0L, star_skip = 0L)]
grid[star, on = .(sample_id, chr, inc1_start = start, inc1_end = end), star_inc1 := i.reads]
grid[star, on = .(sample_id, chr, inc2_start = start, inc2_end = end), star_inc2 := i.reads]
grid[star, on = .(sample_id, chr, skip_start = start, skip_end = end), star_skip := i.reads]

# effective lengths: the sample's own, else the event's cohort median, else
# the event's overall median
grid[, `:=`(inc_len_c = median(IncFormLen, na.rm = TRUE),
            skip_len_c = median(SkipFormLen, na.rm = TRUE)), by = .(splice_id, cohort)]
grid[, `:=`(inc_len_a = median(IncFormLen, na.rm = TRUE),
            skip_len_a = median(SkipFormLen, na.rm = TRUE)), by = splice_id]
grid[, inc_len := fcoalesce(as.numeric(IncFormLen), inc_len_c, inc_len_a)]
grid[, skip_len := fcoalesce(as.numeric(SkipFormLen), skip_len_c, skip_len_a)]
grid[, c("inc_len_c", "skip_len_c", "inc_len_a", "skip_len_a") := NULL]

psi_from <- function(i, s, li, ls) {
  fifelse(i + s > 0, (i / li) / (i / li + s / ls), NA_real_)
}
grid[, star_inc := star_inc1 + star_inc2]
# junction-count PSI: SE has two inclusion junctions, A3SS/A5SS one
grid[, n_inc_jc := fifelse(event_type == "SE", 2, 1)]
grid[, star_psi := psi_from(star_inc, star_skip, n_inc_jc, 1)]
grid[, rmats_indiv_psi := psi_from(rm_inc1 + rm_inc2, rm_skip, n_inc_jc, 1)]
grid[, star_psi_len := psi_from(star_inc, star_skip, inc_len, skip_len)]
grid[, rmats_reads := IJC_SAMPLE_1 + SJC_SAMPLE_1]
grid[, star_reads := star_inc + star_skip]
grid[, status := fcase(!is.na(IncLevel1), "rMATS PSI",
                       !is.na(IJC_SAMPLE_1), "rMATS record, PSI NA",
                       default = "no rMATS record")]
grid[, short_alt := fifelse(alt_len < 50, "< 50 bp", ">= 50 bp")]

# check the PSI formula reproduces rMATS IncLevel1 from IJC/SJC
grid[, rmats_formula_psi := psi_from(IJC_SAMPLE_1, SJC_SAMPLE_1, IncFormLen, SkipFormLen)]
formula_check <- grid[status == "rMATS PSI",
                      .(n = .N, max_abs_diff = max(abs(rmats_formula_psi - IncLevel1)),
                        pct_within_0.001 = mean(abs(rmats_formula_psi - IncLevel1) <= 0.001) * 100),
                      by = event_type]
fwrite(grid, file.path(out_dir, "psi-source-sample-event.tsv.gz"), sep = "\t")

## 1. Paired agreement where rMATS has a PSI -----------------------------------

paired <- grid[status == "rMATS PSI" & !is.na(star_psi)]
paired[, depth := cut(rmats_reads, c(0, 9, 19, 49, 99, Inf),
                      labels = c("1-9", "10-19", "20-49", "50-99", ">=100"))]
agree <- function(x, y) {
  list(n = length(x), pearson_r = cor(x, y), mean_diff = mean(y - x),
       median_abs_diff = median(abs(y - x)), pct_abs_diff_le_0.05 = mean(abs(y - x) <= 0.05) * 100,
       pct_abs_diff_gt_0.1 = mean(abs(y - x) > 0.1) * 100)
}
agreement <- rbind(
  paired[, c(comparison = "STAR vs rMATS IncLevel1", agree(IncLevel1, star_psi)), by = event_type],
  paired[, c(comparison = "rMATS per-junction vs rMATS IncLevel1", agree(IncLevel1, rmats_indiv_psi)), by = event_type],
  paired[!is.na(rmats_indiv_psi), c(comparison = "STAR vs rMATS per-junction", agree(rmats_indiv_psi, star_psi)), by = event_type],
  paired[!is.na(star_psi_len), c(comparison = "STAR (IncFormLen-normalized, earlier) vs rMATS IncLevel1", agree(IncLevel1, star_psi_len)), by = event_type]
)
agreement_depth <- paired[, c(comparison = "STAR vs rMATS IncLevel1", agree(IncLevel1, star_psi)),
                          by = .(event_type, depth)][order(event_type, depth)]
agreement_alt <- paired[, c(comparison = "STAR vs rMATS IncLevel1", agree(IncLevel1, star_psi)),
                        by = .(event_type, short_alt)]
fwrite(agreement, file.path(out_dir, "paired-agreement.tsv"), sep = "\t")
fwrite(agreement_depth, file.path(out_dir, "paired-agreement-by-depth.tsv"), sep = "\t")
fwrite(agreement_alt, file.path(out_dir, "paired-agreement-by-alt-length.tsv"), sep = "\t")

# per-event bias: paired t-test of d = STAR PSI - rMATS PSI (SD floored at 0.02)
bias_test <- function(d) {
  n <- length(d)
  if (n < 3) return(list(n_paired = n, mean_d = mean(d), p = NA_real_))
  s <- max(sd(d), 0.02)
  list(n_paired = n, mean_d = mean(d), p = 2 * pt(-abs(mean(d) / (s / sqrt(n))), df = n - 1))
}
event_bias <- paired[, c(bias_test(star_psi - IncLevel1),
                         list(mean_d_indiv = mean(star_psi - rmats_indiv_psi, na.rm = TRUE),
                              mean_d_count = mean(rmats_indiv_psi - IncLevel1, na.rm = TRUE))),
                     by = .(splice_id, event_type, geneSymbol, alt_len)]
event_bias[, q := p.adjust(p, "BH")]
event_bias[, biased := !is.na(q) & q < 0.05 & abs(mean_d) >= 0.1]
event_bias[, direction := fcase(biased & mean_d > 0, "STAR higher",
                                biased & mean_d < 0, "rMATS higher", default = "none")]
fwrite(event_bias, file.path(out_dir, "event-bias.tsv"), sep = "\t")
bias_summary <- event_bias[, .(n_events = .N, n_tested = sum(!is.na(p)),
                               n_biased = sum(biased), n_star_higher = sum(direction == "STAR higher"),
                               n_rmats_higher = sum(direction == "rMATS higher"),
                               median_abs_mean_d = median(abs(mean_d))),
                           by = event_type]
bias_by_alt <- event_bias[!is.na(p), .(n_tested = .N, n_biased = sum(biased),
                                       pct_biased = round(100 * mean(biased), 1)),
                          by = .(event_type, short_alt = fifelse(alt_len < 50, "< 50 bp", ">= 50 bp"))]
fwrite(bias_summary, file.path(out_dir, "event-bias-summary.tsv"), sep = "\t")
fwrite(bias_by_alt, file.path(out_dir, "event-bias-by-alt-length.tsv"), sep = "\t")

## 2. Filling samples rMATS did not report -------------------------------------

fill_counts <- grid[, .(n_cells = .N, n_star_psi = sum(!is.na(star_psi)),
                        pct_star_psi = round(100 * mean(!is.na(star_psi)), 1),
                        median_star_reads = as.numeric(median(star_reads))),
                    by = .(event_type, status)][order(event_type, status)]
fwrite(fill_counts, file.path(out_dir, "fill-counts.tsv"), sep = "\t")

# Deviation from the event's mean rMATS PSI in the same cohort: STAR-filled
# samples vs rMATS samples (leave-one-out mean, so a sample is not compared
# with itself).
grid[, `:=`(rm_sum = sum(IncLevel1, na.rm = TRUE), rm_n = sum(!is.na(IncLevel1))),
     by = .(splice_id, cohort)]
dev <- rbind(
  grid[status == "rMATS PSI" & rm_n >= 3,
       .(splice_id, event_type, cohort, source = "rMATS sample (leave-one-out)",
         deviation = IncLevel1 - (rm_sum - IncLevel1) / (rm_n - 1), reads = rmats_reads)],
  grid[status != "rMATS PSI" & !is.na(star_psi) & rm_n >= 2,
       .(splice_id, event_type, cohort, source = "STAR-filled sample",
         deviation = star_psi - rm_sum / rm_n, reads = star_reads)]
)
dev_summary <- dev[, .(n = .N, mean_deviation = mean(deviation),
                       median_abs_deviation = median(abs(deviation)),
                       pct_abs_dev_gt_0.2 = round(100 * mean(abs(deviation) > 0.2), 1),
                       median_reads = as.numeric(median(reads))),
                   by = .(event_type, source)][order(event_type, source)]
# depth-matched comparison: STAR-filled samples usually have few reads
dev[, depth := cut(reads, c(0, 4, 9, 19, Inf), labels = c("1-4", "5-9", "10-19", ">=20"))]
dev_by_depth <- dev[, .(n = .N, median_abs_deviation = median(abs(deviation)),
                        pct_abs_dev_gt_0.2 = round(100 * mean(abs(deviation) > 0.2), 1)),
                    by = .(event_type, depth, source)][order(event_type, depth, source)]
fwrite(dev_summary, file.path(out_dir, "fill-deviation.tsv"), sep = "\t")
fwrite(dev_by_depth, file.path(out_dir, "fill-deviation-by-depth.tsv"), sep = "\t")

# effect of filling on the event's cohort mean PSI
group_effect <- grid[rm_n >= 1, .(rmats_mean = mean(IncLevel1, na.rm = TRUE),
                                  filled_mean = mean(fcoalesce(IncLevel1, star_psi), na.rm = TRUE),
                                  n_rmats = sum(!is.na(IncLevel1)),
                                  n_filled = sum(is.na(IncLevel1) & !is.na(star_psi))),
                     by = .(splice_id, event_type, cohort)]
group_effect[, diff := filled_mean - rmats_mean]
group_summary <- group_effect[, .(n_event_cohorts = .N,
                                  median_n_filled = as.numeric(median(n_filled)),
                                  median_abs_diff = median(abs(diff)),
                                  pct_abs_diff_gt_0.05 = round(100 * mean(abs(diff) > 0.05), 1),
                                  pct_abs_diff_gt_0.1 = round(100 * mean(abs(diff) > 0.1), 1)),
                              by = .(event_type, cohort)]
fwrite(group_effect, file.path(out_dir, "group-mean-effect.tsv"), sep = "\t")
fwrite(group_summary, file.path(out_dir, "group-mean-effect-summary.tsv"), sep = "\t")

## Plots ---------------------------------------------------------------------

p <- ggplot(paired, aes(IncLevel1, star_psi)) +
  geom_bin2d(bins = 50) +
  geom_abline(linetype = 2, colour = "grey40") +
  scale_fill_viridis_c(trans = "log10") +
  facet_wrap(~ event_type) +
  coord_equal() +
  labs(x = "rMATS PSI (IncLevel1)", y = "STAR-derived PSI",
       title = "Samples with an rMATS PSI: STAR vs rMATS")
ggsave(file.path(plot_dir, "paired-psi-scatter.pdf"), p, width = 10, height = 4)

p <- paired %>%
  pivot_longer(c(star_psi, rmats_indiv_psi), names_to = "source", values_to = "psi") %>%
  mutate(source = recode(source, star_psi = "STAR", rmats_indiv_psi = "rMATS per-junction")) %>%
  ggplot(aes(depth, psi - IncLevel1, fill = source)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3) +
  scale_fill_manual(values = okabe[c(5, 1)]) +
  facet_wrap(~ event_type) +
  labs(x = "rMATS reads (IJC + SJC)", y = "PSI minus rMATS IncLevel1", fill = NULL,
       title = "PSI difference from rMATS by read depth")
ggsave(file.path(plot_dir, "paired-psi-diff-by-depth.pdf"), p, width = 11, height = 4)

p <- ggplot(event_bias, aes(mean_d, -log10(q), colour = direction)) +
  geom_point(alpha = 0.7) +
  geom_vline(xintercept = c(-0.1, 0.1), linetype = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = 2) +
  scale_colour_manual(values = c(none = okabe[8], `STAR higher` = okabe[6],
                                 `rMATS higher` = okabe[5])) +
  facet_wrap(~ event_type) +
  labs(x = "mean (STAR PSI - rMATS PSI)", y = "-log10 q", colour = NULL,
       title = "Per-event STAR vs rMATS PSI bias")
ggsave(file.path(plot_dir, "event-bias-volcano.pdf"), p, width = 10, height = 4)

p <- ggplot(dev, aes(abs(deviation), colour = source)) +
  stat_ecdf() +
  scale_colour_manual(values = okabe[c(5, 6)]) +
  facet_grid(event_type ~ depth) +
  labs(x = "|PSI - event's mean rMATS PSI in cohort|", y = "cumulative fraction", colour = NULL,
       title = "STAR-filled vs rMATS samples, by read depth of the sample's value")
ggsave(file.path(plot_dir, "fill-deviation-ecdf.pdf"), p, width = 11, height = 7)

## Print ---------------------------------------------------------------------

for (x in list(formula_check = formula_check, agreement = agreement,
               agreement_depth = agreement_depth, agreement_alt = agreement_alt,
               bias_summary = bias_summary, bias_by_alt = bias_by_alt,
               fill_counts = fill_counts, dev_summary = dev_summary,
               dev_by_depth = dev_by_depth, group_summary = group_summary)) {
  print(as.data.frame(x))
}
sessionInfo()
