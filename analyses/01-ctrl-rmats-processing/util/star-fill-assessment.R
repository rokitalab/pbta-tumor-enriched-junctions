## Can STAR-derived junction CPMs stand in for rMATS junction CPMs that rMATS
## did not report?
##
## Plots and tables assessing the STAR fill of control junction CPMs
## (`fill_junction_cpm_from_star()` in rmats-processing-functions.R), per
## STAR-filled control cohort:
##
##   1. Calibration: paired cells (samples where rMATS reported the junction),
##      STAR vs rMATS log2(CPM + 1), unscaled and scaled, with Lin's
##      concordance correlation (CCC) and Spearman rho; Bland-Altman plots;
##      per-sample scale factors and residual per-sample offsets.
##   2. Junction-level bias: paired t-test of per-junction log2 differences
##      (as in star-source-bias-test.R), volcano plots, and fraction of biased
##      junctions by expression, intron annotation and flanking exon length.
##   3. Transfer: distribution of filled STAR values vs paired values, filled
##      STAR values vs the junction's rMATS expression in the samples where
##      rMATS reported it, bias vs fraction of samples filled, and a masking
##      test (hold out 20% of paired cells, re-estimate per-sample scale
##      factors on the rest, predict the held-out rMATS CPMs from STAR).
##   4. Impact: per junction x summary group, rMATS-only summary CPM (over
##      samples rMATS reported, as in the unfilled matrices) vs STAR-filled
##      summary CPM and SD.
##
## Cell-level analyses (1 calibration scatter / Bland-Altman, 3, 4) rebuild
## the junction x sample fill grid from the cohort-filtered rMATS parquet
## files, the rMATS input read counts, STAR SJ counts and the per-sample scale
## factors saved in the STAR fill diagnostics. For large cohorts a
## deterministic subset of junctions is used: junction "chr:a-b_c-d" is kept
## when (b + c) %% keep_mod == 0, so every record of a kept junction is kept.
## Junction-level analyses (2, bias vs fill fraction) use the full diagnostics.
##
## Usage (from analyses/01-ctrl-rmats-processing, in the project container):
##   Rscript --vanilla util/star-fill-assessment.R [scaled results dir] [unscaled results dir]
## Defaults: results-star-fill-scaled, results-star-fill-test.
## Per-cohort cell-level summaries are cached in <out dir>/cache; delete them
## to recompute. Set STAR_ASSESS_COHORTS (comma-separated cohort keys) to run
## a subset.

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(ggplot2)
  library(patchwork)
})

set.seed(2026)

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data")
module_dir <- file.path(root_dir, "analyses", "01-ctrl-rmats-processing")
source(file.path(module_dir, "util", "rmats-processing-functions.R"))
source(file.path(module_dir, "util", "star-junction-functions.R"))

args <- commandArgs(trailingOnly = TRUE)
scaled_dir <- if (length(args) >= 1) args[[1]] else file.path(module_dir, "results-star-fill-scaled")
unscaled_dir <- if (length(args) >= 2) args[[2]] else file.path(module_dir, "results-star-fill-test")
out_dir <- file.path(scaled_dir, "star-fill-assessment")
plot_dir <- file.path(out_dir, "plots")
cache_dir <- file.path(out_dir, "cache")
for (d in c(plot_dir, cache_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

rmats_cache_dir <- file.path(scaled_dir, "ctrl-cohort-filtered-rmats")
control_sj_file <- file.path(data_dir, "SJ.merged.control-cohort.parquet")
ctrl_hist <- fread(file.path(root_dir, "analyses", "00-create-cohort-histologies",
                             "results", "control-cohort-histologies.tsv"))

# ---- thresholds -------------------------------------------------------------

min_paired <- 3L          # junction bias test: minimum paired samples
fdr <- 0.05
min_effect <- log2(1.5)   # |mean log2 difference| for a biased junction
sd_floor <- 0.05          # as in star-source-bias-test.R
bin_w <- 0.1              # log2(CPM + 1) bin width for 2D plots
mask_frac <- 0.2          # fraction of paired cells held out in the masking test
min_scale_reads <- 5L     # as in star_scale_chunk_ratios()
expr_breaks <- c(-Inf, 0.1, 1, 2, 4, Inf)
expr_labels <- c("<0.1", "0.1-1", "1-2", "2-4", ">4")

# ---- cohorts ----------------------------------------------------------------

ids_for <- function(x) ctrl_hist$sample_id[ctrl_hist$cohort == x]

evodevo_meta <- fread(file.path(scaled_dir, "evodevo-brain-prenatal-week-binned-metadata.tsv"))

cohorts <- list(
  "gtex-brain" = list(
    label = "GTEx brain", rmats_prefix = "gtex",
    read_file = "gtex_input_read_counts.tsv", summary_fun = "mean", keep_mod = 10L,
    groups = function() {
      h <- fread(file.path(data_dir, "histologies.tsv"),
                 select = c("Kids_First_Biospecimen_ID", "gtex_subgroup"))
      h[Kids_First_Biospecimen_ID %chin% ids_for("GTEx"),
        .(sample_id = Kids_First_Biospecimen_ID, summary_group = gtex_subgroup)]
    }),
  "evodevo-merged-postnatal" = list(
    label = "Evo-devo postnatal", rmats_prefix = "evodevo",
    read_file = "evodevo_input_read_counts.tsv", summary_fun = "mean", keep_mod = 4L,
    groups = function() {
      evodevo_meta[!is.na(evodevo_postnatal_group) & evodevo_postnatal_group != "",
                   .(sample_id = Kids_First_Biospecimen_ID,
                     summary_group = evodevo_postnatal_group)]
    }),
  "evodevo-merged-prenatal-week-binned" = list(
    label = "Evo-devo prenatal", rmats_prefix = "evodevo",
    read_file = "evodevo_input_read_counts.tsv", summary_fun = "median", keep_mod = 4L,
    groups = function() {
      evodevo_meta[!is.na(evodevo_prenatal_week_group) & evodevo_prenatal_week_group != "",
                   .(sample_id = Kids_First_Biospecimen_ID,
                     summary_group = evodevo_prenatal_week_group)]
    }),
  "normal-pedbrain" = list(
    label = "Pediatric brain", rmats_prefix = "normal_ped_brain",
    read_file = "normal_ped_brain_input_read_counts.tsv", summary_fun = "mean", keep_mod = 1L,
    groups = function() {
      h <- fread(file.path(data_dir, "ped-normal-brain-histologies.tsv"),
                 select = c("sample_id", "primary_site"))
      h[sample_id %chin% ids_for("Pediatric brain"),
        .(sample_id, summary_group = primary_site)]
    }),
  "normal-brain-celltype" = list(
    label = "Brain cell type", rmats_prefix = "brain_cell_type",
    read_file = "brain_cell_type_input_read_counts.tsv", summary_fun = "mean", keep_mod = 1L,
    groups = function() {
      h <- fread(file.path(data_dir, "GSE73721-normal-histologies.tsv"),
                 select = c("Run", "cell_type"))
      unique(h[Run %chin% ids_for("Pediatric brain cell type"),
               .(sample_id = Run, summary_group = cell_type)])
    })
)

run_keys <- Sys.getenv("STAR_ASSESS_COHORTS", unset = "")
run_keys <- if (nzchar(run_keys)) strsplit(run_keys, ",")[[1]] else names(cohorts)
cohorts <- cohorts[run_keys]
cohort_labels <- vapply(cohorts, `[[`, character(1), "label")
cohort_levels <- unname(cohort_labels)

# ---- helpers ----------------------------------------------------------------

npg <- ggsci::pal_npg()(10)
theme_set(theme_bw(base_size = 10) +
            theme(strip.background = element_rect(fill = "grey95"),
                  panel.grid.minor = element_blank()))

binv <- function(x, w = bin_w) floor(x / w) * w + w / 2

# Lin's concordance correlation coefficient
lin_ccc <- function(x, y) {
  mx <- mean(x); my <- mean(y)
  2 * cov(x, y) / (var(x) + var(y) + (mx - my)^2)
}

# upstream exon end (b) and downstream exon start (c) of "chr:a-b_c-d"
junction_parts <- function(j) {
  m <- tstrsplit(sub("^[^:]+:", "", j), "[-_]", fixed = FALSE)
  data.table(a = as.integer(m[[1]]), b = as.integer(m[[2]]),
             c = as.integer(m[[3]]), d = as.integer(m[[4]]))
}

keep_junctions <- function(j, keep_mod) {
  if (keep_mod <= 1L) return(rep(TRUE, length(j)))
  u <- unique(j)
  p <- junction_parts(u)
  keep_u <- u[(p$b + p$c) %% keep_mod == 0L]
  j %chin% keep_u
}

# Read a cohort-filtered rMATS parquet (0-based starts, suffix-free sample IDs)
# for the requested samples, convert starts to 1-based, and return the
# long-form junction table restricted to the kept junctions.
load_cohort_junctions <- function(rmats_prefix, sample_ids, keep_mod) {
  rbindlist(lapply(c("SE", "RI", "A3SS", "A5SS"), function(ev) {
    f <- file.path(rmats_cache_dir, glue::glue("{rmats_prefix}-cohort-filtered-rmats_{ev}.parquet"))
    message("  reading ", basename(f))
    df <- as.data.table(dplyr::collect(dplyr::filter(open_dataset(f),
                                                     sample_id %in% sample_ids)))
    for (col in rmats_start_coord_cols[[ev]]) set(df, j = col, value = as.integer(df[[col]]) + 1L)
    jdf <- create_junction_df(define_junctions_targets(df, event_type = ev), event_type = ev)
    rm(df); gc()
    jdf[keep_junctions(junction, keep_mod)]
  }), use.names = TRUE)
}

read_sample_diag <- function(dir, prefix) {
  f <- file.path(dir, "star-fill-diagnostics", glue::glue("{prefix}-star-fill-sample-summary.tsv"))
  if (!file.exists(f)) return(NULL)
  fread(f)
}

# ---- cell-level summaries per cohort ---------------------------------------

summarize_cohort_cells <- function(key, cfg) {

  groups <- cfg$groups()
  sample_ids <- unique(groups$sample_id)
  message(glue::glue("{cfg$label}: {length(sample_ids)} samples, keep 1/{cfg$keep_mod} of junctions"))

  scale_df <- read_sample_diag(scaled_dir, key)[, .(sample_id, star_scale)]
  if (anyNA(match(sample_ids, scale_df$sample_id))) stop("samples missing STAR scale factors: ", key)

  read_cts <- fread(file.path(data_dir, cfg$read_file))[
    , .(sample_id = sub("_.*", "", sample_id), used_read_count)]

  junction_df <- load_cohort_junctions(cfg$rmats_prefix, sample_ids, cfg$keep_mod)
  junction_levels <- sort(unique(junction_df$junction), method = "radix")
  junction_df[, junction := chmatch(junction, junction_levels)]
  setkey(junction_df, junction)

  message("  loading STAR junctions")
  star_fill <- prepare_star_fill(load_star_junctions(control_sj_file, sample_ids),
                                 junction_levels)

  message("  filling ", length(junction_levels), " junctions")
  chunk_size <- 1e5L
  starts <- seq.int(1L, length(junction_levels), by = chunk_size)
  grid <- rbindlist(lapply(starts, function(s) {
    ids <- s:min(s + chunk_size - 1L, length(junction_levels))
    chunk_cpm <- compute_junction_cpm(junction_df[.(ids), nomatch = 0L], read_cts)
    g <- fill_junction_cpm_from_star(chunk_cpm, sample_ids = sample_ids,
                                     star_fill = star_fill, read_cts = read_cts,
                                     star_scale = scale_df)$grid
    g[chunk_cpm, on = .(junction, sample_id), rmats_count := i.junction_count]
    g[, .(junction, sample_id, rmats_count, rmats_cpm,
          star_count = fcoalesce(star_count, 0L), used_read_count, star_scale, star_cpm)]
  }))
  rm(junction_df, star_fill); gc()

  grid[, `:=`(paired = !is.na(rmats_cpm),
              l_rmats = log2(rmats_cpm + 1),
              l_star = log2(star_cpm + 1),
              l_star_raw = log2(star_count / used_read_count * 1e6 + 1))]

  out <- list()
  p <- grid[paired == TRUE]

  # 1. calibration: 2D bins, concordance and Bland-Altman summaries
  long <- rbind(p[, .(scaling = "unscaled", x = l_rmats, y = l_star_raw)],
                p[, .(scaling = "scaled", x = l_rmats, y = l_star)])
  out$scatter_bins <- long[, .N, by = .(scaling, xb = binv(x), yb = binv(y))]
  long[, `:=`(m = (x + y) / 2, d = y - x)]
  out$ba_bins <- long[, .N, by = .(scaling, mb = binv(m), db = binv(d, 0.05))]
  out$ba_trend <- long[, .(n = .N, median_d = median(d), mean_d = mean(d),
                           q025 = quantile(d, 0.025), q975 = quantile(d, 0.975)),
                       by = .(scaling, mb = binv(m, 0.25))]
  sub_idx <- if (nrow(p) > 1e6) sample(nrow(p), 1e6) else seq_len(nrow(p))
  out$concordance <- long[, .(n_cells = .N,
                              ccc = lin_ccc(x, y),
                              pearson = cor(x, y),
                              mean_diff = mean(d), sd_diff = sd(d),
                              frac_within_1.5x = mean(abs(d) < log2(1.5)),
                              frac_rmats0_star_pos = mean(x == 0 & y > 0),
                              frac_rmats_pos_star0 = mean(x > 0 & y == 0)),
                          by = scaling]
  out$concordance[, spearman := c(
    unscaled = cor(p$l_rmats[sub_idx], p$l_star_raw[sub_idx], method = "spearman"),
    scaled = cor(p$l_rmats[sub_idx], p$l_star[sub_idx], method = "spearman"))[scaling]]
  out$concordance_by_expr <- p[, .(n_cells = .N, mean_diff = mean(l_star - l_rmats),
                                   median_abs_diff = median(abs(l_star - l_rmats)),
                                   frac_within_1.5x = mean(abs(l_star - l_rmats) < log2(1.5))),
                               by = .(expr_bin = cut(l_rmats, expr_breaks, expr_labels, right = FALSE))]
  rm(long)

  # 3a. distributions of paired and filled values
  jc_expr <- p[, .(jc_median_rmats = median(l_rmats), jc_n_paired = .N), by = junction]
  f <- grid[paired == FALSE]
  f[jc_expr, on = "junction", `:=`(jc_median_rmats = i.jc_median_rmats)]
  out$value_hist <- rbind(
    p[, .N, by = .(xb = binv(l_rmats))][, value := "rMATS, paired cells"],
    p[, .N, by = .(xb = binv(l_star))][, value := "STAR, paired cells"],
    f[, .N, by = .(xb = binv(l_star))][, value := "STAR, filled cells"])
  out$fill_counts <- data.table(
    n_cells = nrow(grid), n_paired = nrow(p), n_filled = nrow(f),
    n_filled_zero = f[, sum(star_count == 0L)],
    n_filled_ge_paired_median = f[, sum(l_star >= jc_median_rmats & star_count > 0L)],
    n_filled_ge1cpm = f[, sum(star_cpm >= 1)],
    n_junctions = uniqueN(grid$junction))

  # 3b. filled STAR value vs the junction's median rMATS value in paired cells
  out$filled_vs_jc_bins <- f[, .N, by = .(xb = binv(jc_median_rmats), yb = binv(l_star))]
  out$filled_vs_jc_trend <- f[, .(n = .N, median_y = median(l_star),
                                  q25 = quantile(l_star, 0.25), q75 = quantile(l_star, 0.75),
                                  q90 = quantile(l_star, 0.9), frac_zero = mean(star_count == 0L)),
                              by = .(xb = binv(jc_median_rmats, 0.25))]

  # 3c. masking test
  p[, test := runif(.N) < mask_frac]
  train_scale <- p[test == FALSE & rmats_count >= min_scale_reads & star_count >= min_scale_reads,
                   .(scale_train = exp(median(log(rmats_count / star_count))), n_train = .N),
                   by = sample_id]
  tst <- p[test == TRUE]
  tst[train_scale, on = "sample_id", scale_train := i.scale_train]
  tst[is.na(scale_train), scale_train := median(train_scale$scale_train)]
  tst[, `:=`(e_unscaled = l_star_raw - l_rmats,
             e_pipeline = l_star - l_rmats,
             e_heldout = log2(star_count / used_read_count * 1e6 * scale_train + 1) - l_rmats,
             expr_bin = cut(l_rmats, expr_breaks, expr_labels, right = FALSE))]
  mlong <- melt(tst[, .(expr_bin, unscaled = e_unscaled, `pipeline scale` = e_pipeline,
                        `held-out scale` = e_heldout)],
                id.vars = "expr_bin", variable.name = "prediction", value.name = "err")
  out$masking <- rbind(
    mlong[, .(n = .N, bias = mean(err), median_abs_err = median(abs(err)),
              q90_abs_err = quantile(abs(err), 0.9), frac_within_1.5x = mean(abs(err) < log2(1.5))),
          by = .(prediction, expr_bin)],
    mlong[, .(expr_bin = "all", n = .N, bias = mean(err), median_abs_err = median(abs(err)),
              q90_abs_err = quantile(abs(err), 0.9), frac_within_1.5x = mean(abs(err) < log2(1.5))),
          by = prediction])
  out$scale_compare <- train_scale[scale_df, on = "sample_id"]
  rm(tst, mlong, p, f); gc()

  # 4. group summaries: rMATS-only vs STAR-filled
  gg <- grid[groups, on = "sample_id", nomatch = 0L, allow.cartesian = TRUE]
  if (cfg$summary_fun == "median") {
    out$group <- gg[, .(n_samples = .N, n_paired = sum(paired),
                        rmats_only = median(rmats_cpm, na.rm = TRUE),
                        filled = median(fcoalesce(rmats_cpm, star_cpm)),
                        sd_rmats_only = sd(rmats_cpm, na.rm = TRUE),
                        sd_filled = sd(fcoalesce(rmats_cpm, star_cpm))),
                    by = .(summary_group, junction)]
  } else {
    out$group <- gg[, .(n_samples = .N, n_paired = sum(paired),
                        rmats_only = mean(rmats_cpm, na.rm = TRUE),
                        filled = mean(fcoalesce(rmats_cpm, star_cpm)),
                        sd_rmats_only = sd(rmats_cpm, na.rm = TRUE),
                        sd_filled = sd(fcoalesce(rmats_cpm, star_cpm))),
                    by = .(summary_group, junction)]
  }
  out$group[is.nan(rmats_only), rmats_only := NA_real_]
  out$group[, junction := NULL]
  out$summary_fun <- cfg$summary_fun
  out$keep_mod <- cfg$keep_mod
  out
}

cell <- list()
for (key in names(cohorts)) {
  cache_file <- file.path(cache_dir, glue::glue("{key}-cell-summaries.rds"))
  if (file.exists(cache_file)) {
    message("Using cached ", cache_file)
    cell[[key]] <- readRDS(cache_file)
  } else {
    cell[[key]] <- summarize_cohort_cells(key, cohorts[[key]])
    saveRDS(cell[[key]], cache_file)
    gc()
  }
}

# bind one component across cohorts, with a cohort label column
bind_cell <- function(name) {
  rbindlist(lapply(names(cell), function(k) {
    x <- as.data.table(cell[[k]][[name]])
    x[, cohort := factor(cohort_labels[[k]], levels = cohort_levels)]
    x
  }), use.names = TRUE, fill = TRUE)
}

scaling_levels <- c("unscaled", "scaled")

# ---- junction-level bias (full diagnostics) -------------------------------

test_junctions <- function(dir, key) {
  f <- file.path(dir, "star-fill-diagnostics", glue::glue("{key}-star-fill-junction-summary.parquet"))
  if (!file.exists(f)) return(NULL)
  jc <- as.data.table(read_parquet(f))
  jc[, n_filled := fcoalesce(n_filled, 0L)]
  jc <- jc[!is.na(n_paired) & n_paired >= min_paired & n_rmats_pos + n_star_pos > 0]
  jc[, sd_eff := pmax(fcoalesce(sd_diff, 0), sd_floor)]
  jc[, t := mean_diff / (sd_eff / sqrt(n_paired))]
  jc[, p := 2 * pt(-abs(t), df = n_paired - 1)]
  jc[, q := p.adjust(p, "BH")]
  jc[, biased := q < fdr & abs(mean_diff) >= min_effect]
  jc[, intron_class := fifelse(is.na(star_annotated), "absent from STAR",
                               fifelse(star_annotated == 1L, "annotated", "novel"))]
  jc[, expr_bin := cut(mean_log2_rmats, expr_breaks, expr_labels, right = FALSE)]
  parts <- junction_parts(jc$junction)
  jc[, min_exon_len := pmin(parts$b - parts$a + 1L, parts$d - parts$c + 1L)]
  jc[, exon_bin := cut(min_exon_len, c(-Inf, 50, 100, 200, Inf),
                       c("<50", "50-99", "100-199", ">=200"), right = FALSE)]
  jc[, fill_frac := n_filled / (n_filled + n_paired)]
  jc[, fill_bin := cut(fill_frac, c(-Inf, 0, 0.25, 0.5, 0.75, 1),
                       c("0", "(0,0.25]", "(0.25,0.5]", "(0.5,0.75]", "(0.75,1)"))]
  jc[, .(junction, n_paired, n_filled, mean_log2_rmats, mean_diff, q, biased,
         intron_class, expr_bin, exon_bin, fill_bin)]
}

jc_res <- rbindlist(lapply(names(cohorts), function(k) {
  rbindlist(list(unscaled = test_junctions(unscaled_dir, k),
                 scaled = test_junctions(scaled_dir, k)), idcol = "scaling")[
    , cohort := factor(cohort_labels[[k]], levels = cohort_levels)]
}))
jc_res[, scaling := factor(scaling, scaling_levels)]

bias_frac <- function(by) {
  jc_res[, .(n_junctions = .N, n_biased = sum(biased),
             frac_biased = mean(biased),
             frac_star_higher = mean(biased & mean_diff > 0),
             frac_rmats_higher = mean(biased & mean_diff < 0)),
         by = c("cohort", "scaling", by)]
}
bias_tables <- list(overall = bias_frac(character(0)),
                    expression = bias_frac("expr_bin"),
                    intron_class = bias_frac("intron_class"),
                    min_exon_length = bias_frac("exon_bin"),
                    fill_fraction = bias_frac("fill_bin"))
for (nm in names(bias_tables)) {
  fwrite(bias_tables[[nm]][order(cohort, scaling)],
         file.path(out_dir, glue::glue("junction-bias-by-{nm}.tsv")), sep = "\t")
}

# ---- sample-level diagnostics ----------------------------------------------

sample_diag <- rbindlist(lapply(names(cohorts), function(k) {
  u <- read_sample_diag(unscaled_dir, k)
  s <- read_sample_diag(scaled_dir, k)
  s <- s[u[, .(sample_id, mean_diff_unscaled = mean_diff)], on = "sample_id"]
  s[, cohort := factor(cohort_labels[[k]], levels = cohort_levels)]
  s
}), fill = TRUE)
sample_diag[, scale_source := fifelse(n_scale_junctions >= 1000L, "own sample", "set median")]
fwrite(sample_diag, file.path(out_dir, "sample-scale-and-offset.tsv"), sep = "\t")

# ---- write cell-level tables ------------------------------------------------

concordance <- bind_cell("concordance")[, scaling := factor(scaling, scaling_levels)]
fwrite(concordance[order(cohort, scaling)], file.path(out_dir, "paired-concordance.tsv"), sep = "\t")
fwrite(bind_cell("concordance_by_expr")[order(cohort, expr_bin)],
       file.path(out_dir, "paired-concordance-by-expression.tsv"), sep = "\t")
fill_counts <- bind_cell("fill_counts")
fill_counts[, `:=`(frac_filled = n_filled / n_cells,
                   frac_filled_zero = n_filled_zero / n_filled,
                   frac_filled_ge1cpm = n_filled_ge1cpm / n_filled,
                   frac_filled_ge_paired_median = n_filled_ge_paired_median / n_filled,
                   junction_subsample = paste0("1/", vapply(cell, `[[`, integer(1), "keep_mod")))]
fwrite(fill_counts, file.path(out_dir, "fill-counts.tsv"), sep = "\t")
masking <- bind_cell("masking")
fwrite(masking[order(cohort, prediction, expr_bin)], file.path(out_dir, "masking-test.tsv"), sep = "\t")

group <- bind_cell("group")
group[, `:=`(fill_frac = 1 - n_paired / n_samples,
             l_rmats_only = log2(rmats_only + 1), l_filled = log2(filled + 1))]
group[, fill_bin := cut(fill_frac, c(-Inf, 0, 0.25, 0.5, 0.75, 0.999, 1),
                        c("0", "(0,0.25]", "(0.25,0.5]", "(0.5,0.75]", "(0.75,1)", "1 (no rMATS)"))]
group_summary <- group[, .(n = .N,
                           frac_no_rmats_value = mean(is.na(rmats_only)),
                           median_lfc_mean = median(l_filled - l_rmats_only, na.rm = TRUE),
                           median_log2_sd_ratio = median(log2((sd_filled + 0.01) / (sd_rmats_only + 0.01)),
                                                         na.rm = TRUE),
                           frac_filled_ge1cpm_no_rmats = sum(is.na(rmats_only) & filled >= 1) / .N),
                       by = .(cohort, fill_bin)][order(cohort, fill_bin)]
fwrite(group_summary, file.path(out_dir, "group-summary-impact.tsv"), sep = "\t")

# ---- plots ------------------------------------------------------------------

save_pdf <- function(p, name, w, h) {
  ggsave(file.path(plot_dir, name), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(plot_dir, sub("\\.pdf$", ".png", name)), p, width = w, height = h, dpi = 150)
}
n_coh <- length(cohort_levels)
fill_log <- scale_fill_viridis_c(trans = "log10", name = "cells", option = "D")

# 01 paired concordance
sb <- bind_cell("scatter_bins")[, scaling := factor(scaling, scaling_levels)]
lab <- concordance[, .(cohort, scaling,
                       label = sprintf("CCC = %.3f\nrho = %.3f\nmean diff = %+.3f\nn = %s",
                                       ccc, spearman, mean_diff, format(n_cells, big.mark = ",")))]
p1 <- ggplot(sb, aes(xb, yb, fill = N)) +
  geom_tile(width = bin_w, height = bin_w) +
  geom_abline(linetype = "dashed", colour = "grey30") +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.1, size = 2.6) +
  facet_grid(scaling ~ cohort) + fill_log + coord_equal() +
  labs(x = "rMATS log2(CPM + 1)", y = "STAR log2(CPM + 1)",
       title = "STAR vs rMATS junction CPM in samples where rMATS reported the junction")
save_pdf(p1, "01-paired-concordance.pdf", 3 * n_coh + 1.5, 7)

# 02 Bland-Altman
bab <- bind_cell("ba_bins")[, scaling := factor(scaling, scaling_levels)]
bat <- bind_cell("ba_trend")[n >= 500][, scaling := factor(scaling, scaling_levels)]
p2 <- ggplot(bab, aes(mb, db, fill = N)) +
  geom_tile(width = bin_w, height = 0.05) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_hline(yintercept = c(-1, 1) * min_effect, linetype = "dotted", colour = "grey30") +
  geom_line(data = bat, aes(mb, median_d), inherit.aes = FALSE, colour = npg[1], linewidth = 0.7) +
  geom_line(data = bat, aes(mb, q025), inherit.aes = FALSE, colour = npg[1], linetype = "dashed") +
  geom_line(data = bat, aes(mb, q975), inherit.aes = FALSE, colour = npg[1], linetype = "dashed") +
  facet_grid(scaling ~ cohort) + fill_log + coord_cartesian(ylim = c(-3, 3)) +
  labs(x = "mean of STAR and rMATS log2(CPM + 1)", y = "STAR - rMATS log2(CPM + 1)",
       title = "Bland-Altman: paired cells",
       subtitle = "red: median and 2.5/97.5% quantiles by mean bin; dotted: +/- log2(1.5)")
save_pdf(p2, "02-bland-altman.pdf", 3 * n_coh + 1.5, 6.5)

# 03 sample scale factors and residual offsets
p3a <- ggplot(sample_diag, aes(cohort, star_scale, colour = scale_source)) +
  geom_boxplot(outlier.shape = NA, colour = "grey50") +
  geom_jitter(width = 0.2, height = 0, size = 1.2, alpha = 0.8) +
  scale_colour_manual(values = npg[c(4, 1)], name = "scale factor") +
  labs(x = NULL, y = "STAR scale factor (rMATS / STAR)") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
sd_long <- melt(sample_diag[, .(cohort, sample_id, unscaled = mean_diff_unscaled, scaled = mean_diff)],
                id.vars = c("cohort", "sample_id"), variable.name = "scaling", value.name = "mean_diff")
p3b <- ggplot(sd_long, aes(cohort, mean_diff, colour = scaling)) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.7),
             size = 1, alpha = 0.8) +
  scale_colour_manual(values = npg[c(4, 1)]) +
  labs(x = NULL, y = "per-sample mean STAR - rMATS log2(CPM + 1)") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_pdf(p3a + p3b + plot_annotation(title = "Per-sample STAR scale factors and residual offsets"),
         "03-sample-scale-factors.pdf", 10, 4.5)

# 04 junction bias volcano
jv <- jc_res[, .N, by = .(cohort, scaling, x = round(mean_diff / 0.05) * 0.05,
                          y = round(pmin(-log10(q), 50) / 0.5) * 0.5)]
bias_lab <- bias_tables$overall[, .(cohort, scaling,
                                    label = sprintf("%s / %s biased (%.2f%%)",
                                                    format(n_biased, big.mark = ","),
                                                    format(n_junctions, big.mark = ","),
                                                    100 * frac_biased))]
p4 <- ggplot(jv, aes(x, y, fill = N)) +
  geom_tile(width = 0.05, height = 0.5) +
  geom_vline(xintercept = c(-1, 1) * min_effect, linetype = "dotted") +
  geom_hline(yintercept = -log10(fdr), linetype = "dotted") +
  geom_text(data = bias_lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.3, size = 2.6) +
  facet_grid(scaling ~ cohort) + scale_fill_viridis_c(trans = "log10", name = "junctions") +
  coord_cartesian(xlim = c(-3, 3)) +
  labs(x = "per-junction mean STAR - rMATS log2(CPM + 1)", y = "-log10 BH q (capped at 50)",
       title = "Junction-level source bias (paired t-test, full diagnostics)")
save_pdf(p4, "04-junction-bias-volcano.pdf", 3 * n_coh + 1.5, 6.5)

# 05 biased fraction by class
class_long <- rbind(
  bias_tables$expression[, .(cohort, scaling, panel = "mean rMATS log2(CPM + 1)", level = as.character(expr_bin),
                             frac_star_higher, frac_rmats_higher, n_junctions)],
  bias_tables$intron_class[, .(cohort, scaling, panel = "STAR intron annotation", level = intron_class,
                               frac_star_higher, frac_rmats_higher, n_junctions)],
  bias_tables$min_exon_length[, .(cohort, scaling, panel = "shorter flanking exon (bp)", level = as.character(exon_bin),
                                  frac_star_higher, frac_rmats_higher, n_junctions)])
class_long[, level := factor(level, unique(c(expr_labels, "annotated", "novel", "absent from STAR",
                                             "<50", "50-99", "100-199", ">=200")))]
class_long <- melt(class_long[scaling == "scaled"],
                   measure.vars = c("frac_star_higher", "frac_rmats_higher"),
                   variable.name = "direction", value.name = "frac")
class_long[, direction := factor(direction, c("frac_star_higher", "frac_rmats_higher"),
                                 c("STAR higher", "rMATS higher"))]
p5 <- ggplot(class_long, aes(level, 100 * frac, fill = direction)) +
  geom_col() +
  facet_grid(cohort ~ panel, scales = "free") +
  scale_fill_manual(values = npg[c(1, 2)]) +
  labs(x = NULL, y = "% of junctions biased (scaled)",
       title = "Biased junctions by junction class, after scaling") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_pdf(p5, "05-junction-bias-by-class.pdf", 9, 2.2 * n_coh + 1)

# 06 filled vs paired value distributions
vh <- bind_cell("value_hist")[order(cohort, value, xb)]
vh[, ecdf := cumsum(N) / sum(N), by = .(cohort, value)]
vh[, value := factor(value, c("rMATS, paired cells", "STAR, paired cells", "STAR, filled cells"))]
p6a <- ggplot(vh, aes(xb, ecdf, colour = value)) +
  geom_step() + facet_wrap(~cohort, nrow = 1) +
  scale_colour_manual(values = npg[c(4, 1, 3)], name = NULL) +
  labs(x = "log2(CPM + 1)", y = "cumulative fraction of cells") +
  theme(legend.position = "bottom")
fc_long <- melt(fill_counts[, .(cohort,
                                `STAR = 0` = frac_filled_zero,
                                `STAR > 0, < 1 CPM` = 1 - frac_filled_zero - frac_filled_ge1cpm,
                                `STAR >= 1 CPM` = frac_filled_ge1cpm)],
                id.vars = "cohort", variable.name = "filled value", value.name = "frac")
p6b <- ggplot(fc_long, aes(cohort, frac, fill = `filled value`)) +
  geom_col() + scale_fill_manual(values = npg[c(9, 6, 1)]) +
  geom_text(data = fill_counts, aes(cohort, 1.03, label = sprintf("%.0f%% of cells filled", 100 * frac_filled)),
            inherit.aes = FALSE, size = 2.6) +
  labs(x = NULL, y = "fraction of filled cells") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_pdf(p6a / p6b + plot_layout(heights = c(1, 1)) +
           plot_annotation(title = "What do filled values look like?"),
         "06-filled-vs-paired-distribution.pdf", 3 * n_coh + 1, 8)

# 07 filled STAR value vs the junction's expression where rMATS reported it
fjb <- bind_cell("filled_vs_jc_bins")
fjt <- bind_cell("filled_vs_jc_trend")[n >= 500]
p7 <- ggplot(fjb, aes(xb, yb, fill = N)) +
  geom_tile(width = bin_w, height = bin_w) +
  geom_abline(linetype = "dashed", colour = "grey30") +
  geom_line(data = fjt, aes(xb, median_y), inherit.aes = FALSE, colour = npg[1], linewidth = 0.7) +
  geom_line(data = fjt, aes(xb, q90), inherit.aes = FALSE, colour = npg[1], linetype = "dashed") +
  facet_wrap(~cohort, nrow = 1) + fill_log + coord_equal() +
  labs(x = "junction median rMATS log2(CPM + 1), samples rMATS reported",
       y = "filled STAR log2(CPM + 1)",
       title = "Filled values vs the junction's expression where rMATS reported it",
       subtitle = "red: median (solid) and 90th percentile (dashed) of filled values")
save_pdf(p7, "07-filled-vs-junction-expression.pdf", 3 * n_coh + 1, 4)

# 08 bias vs fraction of samples filled (scaled)
p8 <- ggplot(jc_res[scaling == "scaled"], aes(fill_bin, mean_diff)) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_hline(yintercept = c(-1, 1) * min_effect, linetype = "dotted") +
  geom_boxplot(outlier.size = 0.2, outlier.alpha = 0.2, fill = npg[4], alpha = 0.5) +
  facet_wrap(~cohort, nrow = 1) + coord_cartesian(ylim = c(-1.5, 1.5)) +
  labs(x = "fraction of the junction's samples filled from STAR",
       y = "per-junction mean STAR - rMATS log2(CPM + 1)",
       title = "Is source bias larger for junctions that rely more on STAR? (scaled)") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_pdf(p8, "08-bias-by-fill-fraction.pdf", 3 * n_coh + 1, 4)

# 09 masking test
mk <- masking[expr_bin != "all"]
mk[, `:=`(expr_bin = factor(expr_bin, expr_labels),
          prediction = factor(prediction, c("unscaled", "pipeline scale", "held-out scale")))]
p9a <- ggplot(mk, aes(expr_bin, median_abs_err, colour = prediction, group = prediction)) +
  geom_line() + geom_point() + facet_wrap(~cohort, nrow = 1) +
  scale_colour_manual(values = npg[c(4, 2, 1)]) +
  labs(x = "held-out rMATS log2(CPM + 1)", y = "median |error| (log2)")
p9b <- ggplot(mk, aes(expr_bin, bias, colour = prediction, group = prediction)) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_line() + geom_point() + facet_wrap(~cohort, nrow = 1) +
  scale_colour_manual(values = npg[c(4, 2, 1)]) +
  labs(x = "held-out rMATS log2(CPM + 1)", y = "mean error (log2, STAR - rMATS)")
save_pdf(p9a / p9b + plot_layout(guides = "collect") +
           plot_annotation(title = sprintf("Masking test: %.0f%% of paired cells held out and predicted from STAR",
                                           100 * mask_frac)),
         "09-masking-test.pdf", 3 * n_coh + 2, 6)

# 10 impact on group summary CPMs
gb <- group[!is.na(l_rmats_only), .N, by = .(cohort, xb = binv(l_rmats_only), yb = binv(l_filled))]
p10a <- ggplot(gb, aes(xb, yb, fill = N)) +
  geom_tile(width = bin_w, height = bin_w) +
  geom_abline(linetype = "dashed", colour = "grey30") +
  facet_wrap(~cohort, nrow = 1) + scale_fill_viridis_c(trans = "log10", name = "junction x group") +
  coord_equal() +
  labs(x = "rMATS-only summary log2(CPM + 1)", y = "STAR-filled summary log2(CPM + 1)")
p10b <- ggplot(group[!is.na(l_rmats_only)], aes(fill_bin, l_filled - l_rmats_only)) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_boxplot(outlier.shape = NA, fill = npg[2], alpha = 0.5) +
  facet_wrap(~cohort, nrow = 1) + coord_cartesian(ylim = c(-2, 1)) +
  labs(x = "fraction of the group's samples filled", y = "filled - rMATS-only\nlog2(summary CPM + 1)") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
p10c <- ggplot(group[!is.na(sd_rmats_only)],
               aes(fill_bin, log2((sd_filled + 0.01) / (sd_rmats_only + 0.01)))) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_boxplot(outlier.shape = NA, fill = npg[3], alpha = 0.5) +
  facet_wrap(~cohort, nrow = 1) + coord_cartesian(ylim = c(-3, 5)) +
  labs(x = "fraction of the group's samples filled", y = "log2 SD ratio\n(filled / rMATS-only)") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
# junction x group pairs with no rMATS value in any of the group's samples:
# absent from the rMATS-only matrix, given a value by the fill
nr <- group[, .(`STAR = 0` = sum(is.na(rmats_only) & filled == 0) / .N,
                `STAR > 0, < 1 CPM` = sum(is.na(rmats_only) & filled > 0 & filled < 1) / .N,
                `STAR >= 1 CPM` = sum(is.na(rmats_only) & filled >= 1) / .N),
            by = cohort]
nr <- melt(nr, id.vars = "cohort", variable.name = "filled summary", value.name = "frac")
p10d <- ggplot(nr, aes(cohort, 100 * frac, fill = `filled summary`)) +
  geom_col() + scale_fill_manual(values = npg[c(9, 6, 1)]) +
  labs(x = NULL, y = "% of junction x group pairs\nwith no rMATS value in group") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_pdf(p10a / p10b / p10c / p10d +
           plot_annotation(title = "Impact on control summary CPM and SD per junction and group",
                           subtitle = "rMATS-only = summary over samples rMATS reported (unfilled matrices)"),
         "10-group-summary-impact.pdf", 3 * n_coh + 1, 14)

message("Done. Plots in ", plot_dir)
sessionInfo()
