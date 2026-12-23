# Test for junction-level differences between rMATS- and STAR-derived junction
# CPMs in each STAR-filled control cohort, before and after per-sample STAR
# scaling.
#
# For each junction, the per-sample paired difference
#   d = log2(STAR CPM + 1) - log2(rMATS CPM + 1)
# is taken over samples where rMATS reported the junction (the only samples
# where both sources are observed). The STAR fill diagnostics store the mean,
# SD and n of d per junction, from which a paired t-test is computed.
# A junction is "biased" when BH q < 0.05 within its cohort and
# |mean d| >= log2(1.5).
#
# Usage: Rscript star-source-bias-test.R <unscaled diag dir> <scaled diag dir> <out dir>

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
})

args <- commandArgs(trailingOnly = TRUE)
before_dir <- args[[1]]
after_dir <- args[[2]]
out_dir <- args[[3]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

min_paired <- 3L
fdr <- 0.05
min_effect <- log2(1.5)
sd_floor <- 0.05  # guards against near-zero SDs from identical small diffs

sets <- c("GTEx brain" = "gtex-brain",
          "Evo-devo postnatal" = "evodevo-merged-postnatal",
          "Evo-devo prenatal" = "evodevo-merged-prenatal-week-binned",
          "Pediatric brain" = "normal-pedbrain",
          "Brain cell type" = "normal-brain-celltype")

test_set <- function(diag_dir, prefix) {
  f <- file.path(diag_dir, paste0(prefix, "-star-fill-junction-summary.parquet"))
  if (!file.exists(f)) return(NULL)
  jc <- as.data.table(read_parquet(f))
  jc <- jc[!is.na(n_paired) & n_paired >= min_paired]
  # junctions neither source detects in any paired sample carry no information
  jc <- jc[n_rmats_pos + n_star_pos > 0]
  jc[, sd_eff := pmax(fcoalesce(sd_diff, 0), sd_floor)]
  jc[, t := mean_diff / (sd_eff / sqrt(n_paired))]
  jc[, p := 2 * pt(-abs(t), df = n_paired - 1)]
  jc[, q := p.adjust(p, "BH")]
  jc[, biased := q < fdr & abs(mean_diff) >= min_effect]
  jc[, direction := fifelse(!biased, NA_character_,
                            fifelse(mean_diff > 0, "STAR higher", "rMATS higher"))]
  jc[, intron_class := fifelse(is.na(star_annotated), "absent from STAR",
                               fifelse(star_annotated == 1L, "annotated", "novel"))]
  jc[, expr_bin := cut(mean_log2_rmats, c(-Inf, 0.1, 1, 2, 4, Inf),
                       labels = c("<0.1", "0.1-1", "1-2", "2-4", ">4"), right = FALSE)]
  jc
}

res <- rbindlist(lapply(names(sets), function(s) {
  before <- test_set(before_dir, sets[[s]])
  after <- test_set(after_dir, sets[[s]])
  if (is.null(before) || is.null(after)) {
    message("Skipping ", s, ": diagnostics missing")
    return(NULL)
  }
  rbind(before[, `:=`(set = s, scaling = "unscaled")],
        after[, `:=`(set = s, scaling = "per-sample scaled")],
        fill = TRUE)
}), fill = TRUE)
res[, set := factor(set, levels = names(sets))]
res[, scaling := factor(scaling, levels = c("unscaled", "per-sample scaled"))]

overall <- res[, .(tested = .N,
                   median_mean_diff = median(mean_diff),
                   n_biased = sum(biased),
                   pct_biased = 100 * mean(biased),
                   n_star_higher = sum(direction == "STAR higher", na.rm = TRUE),
                   n_rmats_higher = sum(direction == "rMATS higher", na.rm = TRUE)),
               keyby = .(set, scaling)]

by_expr <- res[, .(tested = .N,
                   median_mean_diff = median(mean_diff),
                   n_biased = sum(biased),
                   pct_biased = 100 * mean(biased)),
               keyby = .(set, scaling, expr_bin)]

by_class <- res[, .(tested = .N,
                    median_mean_diff = median(mean_diff),
                    n_biased = sum(biased),
                    pct_biased = 100 * mean(biased),
                    n_star_higher = sum(direction == "STAR higher", na.rm = TRUE),
                    n_rmats_higher = sum(direction == "rMATS higher", na.rm = TRUE)),
                keyby = .(set, scaling, intron_class)]

biased <- res[scaling == "per-sample scaled" & biased == TRUE,
              .(set, junction, intron_class, direction, n_paired, mean_log2_rmats,
                mean_log2_star_paired, mean_diff, sd_diff, n_rmats_pos, n_star_pos,
                n_rmats0_star_pos, n_rmats_pos_star0, n_filled, n_filled_pos, p, q)]
setorder(biased, set, q)

# junctions biased in more than one cohort after scaling
recurrent <- biased[, .(n_sets = uniqueN(set),
                        sets = paste(sort(unique(as.character(set))), collapse = "; "),
                        directions = paste(sort(unique(direction)), collapse = "; ")),
                    by = junction][n_sets > 1][order(-n_sets)]

fwrite(overall, file.path(out_dir, "source-bias-overall.tsv"), sep = "\t")
fwrite(by_expr, file.path(out_dir, "source-bias-by-expression.tsv"), sep = "\t")
fwrite(by_class, file.path(out_dir, "source-bias-by-intron-class.tsv"), sep = "\t")
fwrite(biased, file.path(out_dir, "source-bias-biased-junctions-scaled.tsv.gz"), sep = "\t")
fwrite(recurrent, file.path(out_dir, "source-bias-recurrent-junctions-scaled.tsv"), sep = "\t")

options(width = 200)
print(overall, digits = 3)
print(by_class, digits = 3)
print(by_expr, digits = 3)
cat("Junctions biased in >1 cohort after scaling:", nrow(recurrent), "\n")
