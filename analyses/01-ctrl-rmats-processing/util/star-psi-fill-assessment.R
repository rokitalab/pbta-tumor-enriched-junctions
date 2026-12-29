## Can STAR-derived PSIs stand in for rMATS PSIs that rMATS did not report?
##
## Plots and tables assessing the STAR PSI fill of control PSI matrices
## (`fill_psi_from_star()` in rmats-processing-functions.R; on when the module
## runs with CTRL_PSI_STAR_FILL=TRUE), per STAR-filled control cohort and
## event type (SE, A3SS, A5SS; RI cannot be filled from STAR):
##
##   1. Missingness: sample x event cells without an rMATS PSI (no rMATS
##      record, or a record without reads), and how many have STAR reads, by
##      STAR read depth. Both kinds of missing cell are filled.
##   2. Calibration: cells with both an rMATS PSI and STAR reads, STAR PSI vs
##      rMATS IncLevel1, with Lin's CCC, Pearson r and absolute differences, by
##      STAR read depth. The rMATS per-junction PSI (same junction-count
##      formula, rMATS junction counts) separates differences in how PSI is
##      counted (rMATS IJC/SJC and effective lengths) from differences between
##      the two aligners' junction reads.
##   3. Event-level bias: per event, paired t-test of STAR - rMATS PSI over
##      cells with >= min_reads STAR reads (SD floored at 0.02); biased when
##      BH q < 0.05 and |mean difference| >= 0.1 (as in star-psi-source-test.R).
##   4. Transfer: (a) prediction test: for paired cells, error of the STAR PSI
##      vs the alternative the unfilled matrices use (the group's mean rMATS
##      PSI over the other samples), by STAR depth; (b) filled cells vs paired
##      cells: |STAR PSI - group rMATS mean| at matched STAR depth, to see
##      whether cells rMATS left out behave like the ones it reported; (c) bias
##      vs fraction of the event's samples filled.
##   5. Impact: per event x summary group, rMATS-only summary PSI (as in the
##      unfilled matrices) vs STAR-filled summary PSI at several read
##      thresholds: values gained, values changed, and changes that cross the
##      module 04 PSI thresholds (control mean PSI < 0.025 or > 0.975).
##
## Cell-level grids are rebuilt from the cohort-filtered rMATS parquet files
## and STAR SJ counts with the module's own functions. For GTEx a
## deterministic subset of events is used (event code %% keep_mod == 0).
##
## Usage (from analyses/01-ctrl-rmats-processing, in the project container):
##   Rscript --vanilla util/star-psi-fill-assessment.R [results dir]
## Default results dir: results-psi-star-fill. Per-cohort grids are cached in
## <results dir>/star-psi-fill-assessment/cache; delete them to recompute. Set
## STAR_PSI_ASSESS_DATASETS (comma-separated dataset keys) to run a subset.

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
res_dir <- if (length(args) >= 1) args[[1]] else file.path(module_dir, "results-psi-star-fill")
out_dir <- file.path(res_dir, "star-psi-fill-assessment")
plot_dir <- file.path(out_dir, "plots")
cache_dir <- file.path(out_dir, "cache")
for (d in c(plot_dir, cache_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

rmats_cache_dir <- file.path(res_dir, "ctrl-cohort-filtered-rmats")
control_sj_file <- file.path(data_dir, "SJ.merged.control-cohort.parquet")
ctrl_hist <- fread(file.path(root_dir, "analyses", "00-create-cohort-histologies",
                             "results", "control-cohort-histologies.tsv"))

# ---- thresholds -------------------------------------------------------------

min_reads <- 10L                  # pipeline default (CTRL_PSI_STAR_MIN_READS)
thresholds <- c(1L, 5L, 10L, 20L) # read thresholds compared for the fill
min_paired <- 3L                  # event bias test: minimum paired cells
fdr <- 0.05
min_effect <- 0.1                 # |mean PSI difference| for a biased event
sd_floor <- 0.02
depth_breaks <- c(-Inf, 0, 4, 9, 19, 49, Inf)
depth_labels <- c("0", "1-4", "5-9", "10-19", "20-49", ">=50")
bin_w <- 0.02

# ---- cohorts ----------------------------------------------------------------

ids_for <- function(x) ctrl_hist$sample_id[ctrl_hist$cohort == x]
evodevo_meta <- fread(file.path(res_dir, "evodevo-brain-prenatal-week-binned-metadata.tsv"))

# datasets: one cell grid each; groupings: the PSI matrices built from it
datasets <- list(
  "gtex-brain" = list(
    label = "GTEx brain", rmats_prefix = "gtex", keep_mod = 5L,
    groupings = function() {
      h <- fread(file.path(data_dir, "histologies.tsv"),
                 select = c("Kids_First_Biospecimen_ID", "gtex_subgroup"))
      list("GTEx brain" = list(summary_fun = "mean", groups = h[
        Kids_First_Biospecimen_ID %chin% ids_for("GTEx"),
        .(sample_id = Kids_First_Biospecimen_ID, summary_group = gtex_subgroup)]))
    }),
  "evodevo" = list(
    label = "Evo-devo", rmats_prefix = "evodevo", keep_mod = 1L,
    groupings = function() {
      list("Evo-devo postnatal" = list(summary_fun = "mean", groups = evodevo_meta[
             !is.na(evodevo_postnatal_group) & evodevo_postnatal_group != "",
             .(sample_id = Kids_First_Biospecimen_ID,
               summary_group = sub("-.*", "", evodevo_postnatal_group))]),
           "Evo-devo prenatal" = list(summary_fun = "median", groups = evodevo_meta[
             !is.na(evodevo_prenatal_week_group) & evodevo_prenatal_week_group != "",
             .(sample_id = Kids_First_Biospecimen_ID,
               summary_group = evodevo_prenatal_week_group)]))
    }),
  "normal-pedbrain" = list(
    label = "Pediatric brain", rmats_prefix = "normal_ped_brain", keep_mod = 1L,
    groupings = function() {
      h <- fread(file.path(data_dir, "ped-normal-brain-histologies.tsv"),
                 select = c("sample_id", "primary_site"))
      list("Pediatric brain" = list(summary_fun = "mean", groups = h[
        sample_id %chin% ids_for("Pediatric brain"), .(sample_id, summary_group = primary_site)]))
    }),
  "normal-brain-celltype" = list(
    label = "Brain cell type", rmats_prefix = "brain_cell_type", keep_mod = 1L,
    groupings = function() {
      h <- fread(file.path(data_dir, "GSE73721-normal-histologies.tsv"),
                 select = c("Run", "cell_type"))
      list("Brain cell type" = list(summary_fun = "mean", groups = unique(h[
        Run %chin% ids_for("Pediatric brain cell type"), .(sample_id = Run, summary_group = cell_type)])))
    })
)

run_keys <- Sys.getenv("STAR_PSI_ASSESS_DATASETS", unset = "")
if (nzchar(run_keys)) datasets <- datasets[strsplit(run_keys, ",")[[1]]]

# ---- helpers ----------------------------------------------------------------

npg <- ggsci::pal_npg()(10)
theme_set(theme_bw(base_size = 10) +
            theme(strip.background = element_rect(fill = "grey95"),
                  panel.grid.minor = element_blank()))
binv <- function(x, w = bin_w) pmin(floor(x / w) * w + w / 2, 1 - w / 2)
lin_ccc <- function(x, y) {
  mx <- mean(x); my <- mean(y)
  2 * cov(x, y) / (var(x) + var(y) + (mx - my)^2)
}
depth_bin <- function(x) cut(x, depth_breaks, depth_labels)

# Cell grid for one dataset: every event with an rMATS record among the
# dataset's samples x every sample
build_grid <- function(cfg, sample_ids) {
  star_df <- load_star_junctions(control_sj_file, sample_ids)
  grid <- rbindlist(lapply(star_psi_event_types, function(ev) {
    f <- file.path(rmats_cache_dir, glue::glue("{cfg$rmats_prefix}-cohort-filtered-rmats_{ev}.parquet"))
    message("  ", basename(f))
    df <- as.data.table(dplyr::collect(dplyr::filter(open_dataset(f), sample_id %in% sample_ids)))
    for (col in rmats_start_coord_cols[[ev]]) set(df, j = col, value = as.integer(df[[col]]) + 1L)
    inputs <- star_psi_inputs(df, ev, sample_ids)
    rm(df); gc()
    if (cfg$keep_mod > 1L) {
      inputs$events <- inputs$events[event %% cfg$keep_mod == 0L]
      inputs$rows <- inputs$rows[event %% cfg$keep_mod == 0L]
    }
    jl <- unique(na.omit(c(inputs$events$inc1_jc, inputs$events$inc2_jc, inputs$events$skip_jc)))
    sf <- prepare_star_fill(star_df, jl)
    ids <- inputs$events$event
    starts <- seq.int(1L, length(ids), by = 5e4L)
    g <- rbindlist(lapply(starts, function(s) {
      star_psi_grid(inputs, ids[s:min(s + 5e4L - 1L, length(ids))], sample_ids, sf, jl)
    }))
    g[, event_type := ev]
    g[, event := NULL]
    g
  }))
  grid[, `:=`(rmats_reads = rm_inc + rm_skip,
              rmats_jc_psi = fifelse(rm_inc + rm_skip > 0,
                                     (rm_inc / n_inc_jc) / (rm_inc / n_inc_jc + rm_skip), NA_real_),
              status = fcase(!is.na(rmats_psi), "rMATS PSI",
                             has_record, "rMATS record, no PSI",
                             default = "no rMATS record"))]
  grid[, star_reads0 := fcoalesce(star_reads, 0L)]
  grid
}

# ---- per-dataset summaries --------------------------------------------------

summarize_dataset <- function(key, cfg) {

  groupings <- cfg$groupings()
  sample_ids <- unique(unlist(lapply(groupings, function(x) x$groups$sample_id)))
  message(glue::glue("{cfg$label}: {length(sample_ids)} samples, 1/{cfg$keep_mod} of events"))
  grid <- build_grid(cfg, sample_ids)
  out <- list(keep_mod = cfg$keep_mod)

  # 1. missingness and fillability
  out$missing <- grid[, .N, by = .(event_type, status, depth = depth_bin(star_reads0))]
  out$fillable <- rbindlist(lapply(thresholds, function(t) {
    grid[, .(threshold = t, n_cells = .N, n_rmats = sum(status == "rMATS PSI"),
             n_missing = sum(status != "rMATS PSI"),
             n_no_record = sum(status == "no rMATS record"),
             n_fillable = sum(status != "rMATS PSI" & star_reads0 >= t),
             n_fillable_record_na = sum(status == "rMATS record, no PSI" & star_reads0 >= t),
             n_events = uniqueN(splice_id)), by = event_type]
  }))

  # 2. calibration (paired: rMATS PSI and >= 1 STAR read)
  p <- grid[status == "rMATS PSI" & !is.na(star_psi)]
  p[, `:=`(d = star_psi - rmats_psi, depth = depth_bin(star_reads0))]
  agree <- function(x, y) list(n = length(x), ccc = lin_ccc(x, y), pearson = cor(x, y),
                               mean_diff = mean(y - x), median_abs_diff = median(abs(y - x)),
                               pct_le_0.05 = 100 * mean(abs(y - x) <= 0.05),
                               pct_gt_0.1 = 100 * mean(abs(y - x) > 0.1))
  out$agreement <- rbind(
    p[, c(comparison = "STAR vs rMATS IncLevel1", agree(rmats_psi, star_psi)), by = event_type],
    p[!is.na(rmats_jc_psi), c(comparison = "STAR vs rMATS per-junction", agree(rmats_jc_psi, star_psi)), by = event_type],
    p[!is.na(rmats_jc_psi), c(comparison = "rMATS per-junction vs IncLevel1", agree(rmats_psi, rmats_jc_psi)), by = event_type])
  out$agreement_ge_min <- p[star_reads0 >= min_reads,
                            c(comparison = "STAR vs rMATS IncLevel1", agree(rmats_psi, star_psi)), by = event_type]
  out$agreement_depth <- rbind(
    p[, c(comparison = "STAR vs rMATS IncLevel1", agree(rmats_psi, star_psi)), by = .(event_type, depth)],
    p[!is.na(rmats_jc_psi), c(comparison = "STAR vs rMATS per-junction", agree(rmats_jc_psi, star_psi)),
      by = .(event_type, depth)])
  out$scatter_bins <- p[star_reads0 >= min_reads, .N,
                        by = .(event_type, xb = binv(rmats_psi), yb = binv(star_psi))]

  # 3. event-level bias over cells with >= min_reads STAR reads
  pm <- p[star_reads0 >= min_reads]
  out$event_bias <- pm[, .(n_paired = .N, mean_diff = mean(d), sd_diff = sd(d),
                           mean_rmats_psi = mean(rmats_psi), alt_len = alt_len[1],
                           median_star_reads = as.numeric(median(star_reads0))),
                       by = .(event_type, splice_id)]
  n_samples <- length(sample_ids)
  fill_n <- grid[status != "rMATS PSI" & star_reads0 >= min_reads, .(n_filled = .N), by = splice_id]
  out$event_bias[fill_n, on = "splice_id", n_filled := i.n_filled]
  out$event_bias[is.na(n_filled), n_filled := 0L]
  out$event_bias[, fill_frac := n_filled / (n_filled + n_paired)]

  # 4a/b. prediction and transfer vs the group mean rMATS PSI
  gg_all <- list()
  for (gname in names(groupings)) {
    gr <- groupings[[gname]]$groups
    gg <- grid[gr, on = "sample_id", nomatch = 0L, allow.cartesian = TRUE]
    gg[, `:=`(rm_sum = sum(rmats_psi, na.rm = TRUE), rm_n = sum(!is.na(rmats_psi))),
       by = .(splice_id, summary_group)]
    pred <- gg[status == "rMATS PSI" & rm_n >= 3 & !is.na(star_psi)]
    pred[, `:=`(loo_mean = (rm_sum - rmats_psi) / (rm_n - 1), depth = depth_bin(star_reads0))]
    pred_long <- rbind(pred[, .(event_type, depth, predictor = "STAR PSI (this sample)",
                                err = star_psi - rmats_psi)],
                       pred[, .(event_type, depth, predictor = "group mean rMATS PSI (other samples)",
                                err = loo_mean - rmats_psi)])
    tr <- rbind(
      pred[, .(event_type, depth, cells = "rMATS reported (paired)", dev = star_psi - loo_mean)],
      gg[status != "rMATS PSI" & rm_n >= 2 & !is.na(star_psi),
         .(event_type, depth = depth_bin(star_reads0), cells = "rMATS missing (filled)",
           dev = star_psi - rm_sum / rm_n)])
    gg_all[[gname]] <- list(
      prediction = pred_long[, .(n = .N, median_abs_err = median(abs(err)),
                                 mean_abs_err = mean(abs(err)), pct_gt_0.1 = 100 * mean(abs(err) > 0.1)),
                             by = .(event_type, depth, predictor)],
      transfer = tr[, .(n = .N, mean_dev = mean(dev), median_abs_dev = median(abs(dev)),
                        q90_abs_dev = quantile(abs(dev), 0.9), pct_gt_0.2 = 100 * mean(abs(dev) > 0.2)),
                    by = .(event_type, depth, cells)],
      transfer_hist = tr[, .N, by = .(event_type, depth, cells, xb = round(dev / 0.05) * 0.05)])

    # 5. impact on group summary PSI at each read threshold
    fun <- groupings[[gname]]$summary_fun
    imp <- rbindlist(lapply(thresholds, function(t) {
      gg[, val := fifelse(!is.na(rmats_psi), rmats_psi,
                          fifelse(!has_record & star_reads0 >= t, star_psi, NA_real_))]
      if (fun == "median") {
        x <- gg[, .(rmats_only = median(rmats_psi, na.rm = TRUE), filled = median(val, na.rm = TRUE),
                    n_samples = .N, n_rmats = sum(!is.na(rmats_psi)), n_filled = sum(is.na(rmats_psi) & !is.na(val))),
                by = .(event_type, splice_id, summary_group)]
      } else {
        x <- gg[, .(rmats_only = mean(rmats_psi, na.rm = TRUE), filled = mean(val, na.rm = TRUE),
                    n_samples = .N, n_rmats = sum(!is.na(rmats_psi)), n_filled = sum(is.na(rmats_psi) & !is.na(val))),
                by = .(event_type, splice_id, summary_group)]
      }
      x[, threshold := t]
      x
    }))
    gg[, val := NULL]
    imp[is.nan(rmats_only), rmats_only := NA_real_]
    imp[is.nan(filled), filled := NA_real_]
    gg_all[[gname]]$impact <- imp[, .(event_type, summary_group, threshold, rmats_only, filled,
                                      n_samples, n_rmats, n_filled)]
    rm(gg, pred, pred_long, tr); gc()
  }
  out$groupings <- gg_all
  rm(grid, p, pm); gc()
  out
}

res <- list()
for (key in names(datasets)) {
  cache_file <- file.path(cache_dir, glue::glue("{key}-psi-summaries.rds"))
  if (file.exists(cache_file)) {
    message("Using cached ", cache_file)
    res[[key]] <- readRDS(cache_file)
  } else {
    res[[key]] <- summarize_dataset(key, datasets[[key]])
    saveRDS(res[[key]], cache_file)
    gc()
  }
}

ds_levels <- vapply(datasets, `[[`, character(1), "label")
grouping_levels <- c("GTEx brain", "Evo-devo postnatal", "Evo-devo prenatal",
                     "Pediatric brain", "Brain cell type")
ev_levels <- star_psi_event_types

bind_ds <- function(name) {
  rbindlist(lapply(names(res), function(k) {
    x <- as.data.table(res[[k]][[name]])
    x[, cohort := factor(ds_levels[[k]], levels = ds_levels)]
    x
  }), use.names = TRUE, fill = TRUE)[, event_type := factor(event_type, ev_levels)][]
}
bind_grp <- function(name) {
  rbindlist(lapply(res, function(r) {
    rbindlist(lapply(names(r$groupings), function(g) {
      x <- as.data.table(r$groupings[[g]][[name]])
      x[, grouping := factor(g, levels = grouping_levels)]
      x
    }))
  }), use.names = TRUE, fill = TRUE)[, event_type := factor(event_type, ev_levels)][]
}

# ---- tables -----------------------------------------------------------------

missing <- bind_ds("missing")
fillable <- bind_ds("fillable")
fillable[, `:=`(pct_missing = 100 * n_missing / n_cells,
                pct_missing_no_record = 100 * n_no_record / n_missing,
                pct_no_record_fillable = 100 * n_fillable / n_no_record,
                pct_cells_with_psi_after = 100 * (n_rmats + n_fillable) / n_cells)]
fwrite(fillable[order(cohort, event_type, threshold)], file.path(out_dir, "fillable-cells.tsv"), sep = "\t")
miss_tab <- dcast(missing, cohort + event_type + status ~ depth, value.var = "N", fill = 0)
fwrite(miss_tab, file.path(out_dir, "cells-by-status-and-star-depth.tsv"), sep = "\t")

agreement <- bind_ds("agreement")
fwrite(agreement[order(comparison, cohort, event_type)], file.path(out_dir, "paired-agreement.tsv"), sep = "\t")
agreement_min <- bind_ds("agreement_ge_min")
fwrite(agreement_min[order(cohort, event_type)],
       file.path(out_dir, glue::glue("paired-agreement-star-ge{min_reads}-reads.tsv")), sep = "\t")
agreement_depth <- bind_ds("agreement_depth")
fwrite(agreement_depth[order(comparison, cohort, event_type, depth)],
       file.path(out_dir, "paired-agreement-by-star-depth.tsv"), sep = "\t")

eb <- bind_ds("event_bias")
eb <- eb[n_paired >= min_paired]
eb[, sd_eff := pmax(fcoalesce(sd_diff, 0), sd_floor)]
eb[, p := 2 * pt(-abs(mean_diff / (sd_eff / sqrt(n_paired))), df = n_paired - 1)]
eb[, q := p.adjust(p, "BH"), by = cohort]
eb[, biased := q < fdr & abs(mean_diff) >= min_effect]
eb[, `:=`(alt_bin = cut(alt_len, c(-Inf, 49, 99, Inf), c("<50", "50-99", ">=100")),
          psi_bin = cut(mean_rmats_psi, c(-Inf, 0.1, 0.9, Inf), c("<0.1", "0.1-0.9", ">0.9")),
          fill_bin = cut(fill_frac, c(-Inf, 0, 0.25, 0.5, 0.75, 1), c("0", "(0,0.25]", "(0.25,0.5]",
                                                                       "(0.5,0.75]", "(0.75,1]")))]
bias_frac <- function(by) {
  eb[, .(n_events = .N, n_biased = sum(biased), pct_biased = 100 * mean(biased),
         pct_star_higher = 100 * mean(biased & mean_diff > 0),
         pct_rmats_higher = 100 * mean(biased & mean_diff < 0)),
     by = c("cohort", "event_type", by)][order(cohort, event_type)]
}
bias_tables <- list(overall = bias_frac(character(0)), alt_length = bias_frac("alt_bin"),
                    psi_level = bias_frac("psi_bin"), fill_fraction = bias_frac("fill_bin"))
for (nm in names(bias_tables)) {
  fwrite(bias_tables[[nm]], file.path(out_dir, glue::glue("event-bias-by-{nm}.tsv")), sep = "\t")
}
fwrite(eb[biased == TRUE][order(cohort, event_type, -abs(mean_diff))],
       file.path(out_dir, "biased-events.tsv"), sep = "\t")

prediction <- bind_grp("prediction")
fwrite(prediction[order(grouping, event_type, depth, predictor)],
       file.path(out_dir, "prediction-test.tsv"), sep = "\t")
transfer <- bind_grp("transfer")
fwrite(transfer[order(grouping, event_type, depth, cells)],
       file.path(out_dir, "filled-vs-paired-deviation.tsv"), sep = "\t")

impact <- bind_grp("impact")
impact[, `:=`(diff = filled - rmats_only,
              crosses_04 = !is.na(rmats_only) & !is.na(filled) &
                ((rmats_only < 0.025) != (filled < 0.025) | (rmats_only > 0.975) != (filled > 0.975)))]
impact[, fill_bin := cut(n_filled / n_samples, c(-Inf, 0, 0.25, 0.5, 0.75, 1),
                         c("0", "(0,0.25]", "(0.25,0.5]", "(0.5,0.75]", "(0.75,1]"))]
impact_summary <- impact[, .(n_event_groups = .N,
                             pct_rmats_value = 100 * mean(!is.na(rmats_only)),
                             pct_filled_value = 100 * mean(!is.na(filled)),
                             pct_gained = 100 * mean(is.na(rmats_only) & !is.na(filled)),
                             pct_changed_gt_0.05 = 100 * mean(abs(diff) > 0.05, na.rm = TRUE),
                             pct_changed_gt_0.1 = 100 * mean(abs(diff) > 0.1, na.rm = TRUE),
                             median_abs_change = median(abs(diff), na.rm = TRUE),
                             pct_cross_04_thresholds = 100 * mean(crosses_04, na.rm = TRUE)),
                         by = .(grouping, event_type, threshold)][order(grouping, event_type, threshold)]
fwrite(impact_summary, file.path(out_dir, "group-psi-impact.tsv"), sep = "\t")
impact_fill <- impact[threshold == min_reads & !is.na(diff),
                      .(n = .N, median_abs_change = median(abs(diff)),
                        pct_changed_gt_0.1 = 100 * mean(abs(diff) > 0.1)),
                      by = .(grouping, event_type, fill_bin)][order(grouping, event_type, fill_bin)]
fwrite(impact_fill, file.path(out_dir, "group-psi-impact-by-fill-fraction.tsv"), sep = "\t")

# ---- plots ------------------------------------------------------------------

save_plot <- function(p, name, w, h) {
  ggsave(file.path(plot_dir, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(plot_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200)
}
n_ds <- length(ds_levels)
depth_cols <- setNames(c("grey80", rev(viridisLite::viridis(5, end = 0.9))), depth_labels)

# 01 missing cells by STAR depth
m1 <- missing[, .(N = sum(N)), by = .(cohort, event_type, status, depth)]
m1[, frac := N / sum(N), by = .(cohort, event_type)]
m1[, status := factor(status, c("rMATS PSI", "rMATS record, no PSI", "no rMATS record"))]
m1[, depth := factor(depth, depth_labels)]
p1 <- ggplot(m1, aes(status, 100 * frac, fill = depth)) +
  geom_col() + facet_grid(event_type ~ cohort) +
  scale_fill_manual(values = depth_cols, name = "STAR reads") +
  labs(x = NULL, y = "% of sample x event cells",
       title = "Sample x event cells by rMATS status and STAR read depth") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(p1, "01-missing-cells-star-depth", 2.6 * n_ds + 1.5, 6.5)

# 02 paired scatter (>= min_reads STAR reads)
sb <- bind_ds("scatter_bins")
lab <- agreement_min[, .(cohort, event_type,
                         label = sprintf("CCC = %.3f\nmedian |d| = %.3f\n|d| > 0.1: %.1f%%\nn = %s",
                                         ccc, median_abs_diff, pct_gt_0.1, format(n, big.mark = ",")))]
p2 <- ggplot(sb, aes(xb, yb, fill = N)) +
  geom_tile(width = bin_w, height = bin_w) +
  geom_abline(linetype = "dashed", colour = "grey30") +
  geom_label(data = lab, aes(x = 0.02, y = 0.98, label = label), inherit.aes = FALSE,
             hjust = 0, vjust = 1, size = 2.3, label.size = 0, fill = alpha("white", 0.7)) +
  facet_grid(event_type ~ cohort) +
  scale_fill_viridis_c(trans = "log10", name = "cells") + coord_equal() +
  scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = "rMATS PSI (IncLevel1)", y = "STAR PSI",
       title = glue::glue("STAR vs rMATS PSI where rMATS reported a PSI (STAR >= {min_reads} reads)"))
save_plot(p2, "02-paired-psi-scatter", 2.6 * n_ds + 1.5, 7.5)

# 03 agreement by STAR depth: STAR vs IncLevel1 and vs rMATS per-junction PSI
ad <- agreement_depth[depth != "0"]
ad[, depth := factor(depth, depth_labels)]
p3 <- ggplot(ad, aes(depth, pct_gt_0.1, colour = comparison, group = comparison)) +
  geom_line() + geom_point(aes(size = n)) +
  facet_grid(event_type ~ cohort) +
  scale_colour_manual(values = npg[c(1, 4)], name = NULL) +
  scale_size_area(max_size = 2.5, guide = "none") +
  labs(x = "STAR reads for the event", y = "% of paired cells with |STAR - rMATS PSI| > 0.1",
       title = "Disagreement falls with read depth",
       subtitle = "rMATS per-junction PSI: same formula as STAR, rMATS junction counts (separates counting from aligner)") +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(p3, "03-agreement-by-depth", 2.6 * n_ds + 1.5, 7)

# 04 event bias volcano
jv <- eb[, .N, by = .(cohort, event_type, x = round(mean_diff / 0.02) * 0.02,
                      y = round(pmin(-log10(q), 30) / 0.5) * 0.5)]
blab <- bias_tables$overall[, .(cohort, event_type,
                                label = sprintf("%s / %s biased (%.1f%%)", format(n_biased, big.mark = ","),
                                                format(n_events, big.mark = ","), pct_biased))]
p4 <- ggplot(jv, aes(x, y, fill = N)) +
  geom_tile(width = 0.02, height = 0.5) +
  geom_vline(xintercept = c(-1, 1) * min_effect, linetype = "dotted") +
  geom_hline(yintercept = -log10(fdr), linetype = "dotted") +
  geom_text(data = blab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.4, size = 2.4) +
  facet_grid(event_type ~ cohort) + coord_cartesian(xlim = c(-0.6, 0.6)) +
  scale_fill_viridis_c(trans = "log10", name = "events") +
  labs(x = "per-event mean STAR - rMATS PSI", y = "-log10 BH q (capped at 30)",
       title = glue::glue("Event-level source bias (paired cells with >= {min_reads} STAR reads)"))
save_plot(p4, "04-event-bias-volcano", 2.6 * n_ds + 1.5, 6.5)

# 05 biased fraction by alternative length and PSI level
bl <- rbind(bias_tables$alt_length[, .(cohort, event_type, panel = "alternative region (bp)",
                                       level = as.character(alt_bin), pct_star_higher, pct_rmats_higher)],
            bias_tables$psi_level[, .(cohort, event_type, panel = "mean rMATS PSI",
                                      level = as.character(psi_bin), pct_star_higher, pct_rmats_higher)])
bl[, level := factor(level, c("<50", "50-99", ">=100", "<0.1", "0.1-0.9", ">0.9"))]
bl <- melt(bl, measure.vars = c("pct_star_higher", "pct_rmats_higher"), variable.name = "direction",
           value.name = "pct")
bl[, direction := factor(direction, c("pct_star_higher", "pct_rmats_higher"), c("STAR higher", "rMATS higher"))]
p5 <- ggplot(bl, aes(level, pct, fill = direction)) +
  geom_col() + facet_grid(event_type + panel ~ cohort, scales = "free_x") +
  scale_fill_manual(values = npg[c(1, 2)], name = NULL) +
  labs(x = NULL, y = "% of events biased", title = "Biased events by event class") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(p5, "05-event-bias-by-class", 2.6 * n_ds + 1.5, 9)

# 06 prediction test
pr <- prediction[depth != "0"]
pr[, depth := factor(depth, depth_labels)]
p6 <- ggplot(pr, aes(depth, median_abs_err, colour = predictor, group = predictor)) +
  geom_line() + geom_point() +
  facet_grid(event_type ~ grouping) +
  scale_colour_manual(values = npg[c(4, 1)], name = "predicting the sample's rMATS PSI with") +
  labs(x = "STAR reads for the event in the sample", y = "median |error|",
       title = "Does the sample's STAR PSI predict its rMATS PSI better than leaving it out?",
       subtitle = "cells with an rMATS PSI; group mean over >= 2 other samples with an rMATS PSI") +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1))
if (nrow(pr) > 0) save_plot(p6, "06-prediction-test", 2.4 * length(unique(pr$grouping)) + 1.5, 7)

# 07 filled vs paired deviation from the group's rMATS mean, matched STAR depth
tr <- transfer[depth != "0"]
tr[, depth := factor(depth, depth_labels)]
p7 <- ggplot(tr, aes(depth, median_abs_dev, colour = cells, group = cells)) +
  geom_line() + geom_point() +
  facet_grid(event_type ~ grouping) +
  scale_colour_manual(values = npg[c(4, 1)], name = NULL) +
  labs(x = "STAR reads for the event in the sample", y = "median |STAR PSI - group rMATS mean|",
       title = "Do cells rMATS left out behave like the ones it reported?",
       subtitle = "both use the sample's STAR PSI; group mean over the group's rMATS PSIs (leave-one-out for reported cells)") +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1))
if (nrow(tr) > 0) save_plot(p7, "07-filled-vs-paired-deviation", 2.4 * length(unique(tr$grouping)) + 1.5, 7)

# 08 impact on group PSI
im <- impact[threshold == min_reads & !is.na(rmats_only) & !is.na(filled)]
ib <- im[, .N, by = .(grouping, event_type, xb = binv(rmats_only), yb = binv(filled))]
p8a <- ggplot(ib, aes(xb, yb, fill = N)) +
  geom_tile(width = bin_w, height = bin_w) +
  geom_abline(linetype = "dashed", colour = "grey30") +
  facet_grid(event_type ~ grouping) + coord_equal() +
  scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  scale_fill_viridis_c(trans = "log10", name = "event x group") +
  labs(x = "rMATS-only group PSI", y = "STAR-filled group PSI")
save_plot(p8a + plot_annotation(title = glue::glue("Group PSI before and after the fill (>= {min_reads} STAR reads)")),
          "08-group-psi-impact-scatter", 2.4 * length(unique(im$grouping)) + 1.5, 7)

is_long <- melt(impact_summary, id.vars = c("grouping", "event_type", "threshold"),
                measure.vars = c("pct_gained", "pct_changed_gt_0.1", "pct_cross_04_thresholds"),
                variable.name = "metric", value.name = "pct")
is_long[, metric := factor(metric, c("pct_gained", "pct_changed_gt_0.1", "pct_cross_04_thresholds"),
                           c("event x group gaining a PSI\n(no rMATS PSI in group)",
                             "group PSI changed by > 0.1",
                             "crosses module 04 control\nthresholds (0.025 / 0.975)"))]
p8b <- ggplot(is_long, aes(factor(threshold), pct, colour = grouping, group = grouping)) +
  geom_line() + geom_point() +
  facet_grid(metric ~ event_type, scales = "free_y") +
  scale_colour_manual(values = npg[c(1, 2, 3, 4, 5)], name = NULL) +
  labs(x = "minimum STAR reads for a filled PSI", y = "% of event x group pairs",
       title = "Impact of the fill on control group PSIs, by read threshold")
save_plot(p8b, "09-group-psi-impact-by-threshold", 9, 7)

message("Done. Plots in ", plot_dir)
sessionInfo()
