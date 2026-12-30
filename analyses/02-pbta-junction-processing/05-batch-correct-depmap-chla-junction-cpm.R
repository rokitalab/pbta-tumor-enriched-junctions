## Batch-correct DepMap and CHLA cell line junction CPMs to PBTA
##
## Ryan Corbett
##
## Dec 2026

# Each source is corrected separately with ComBat, using the ComBat-corrected
# PBTA matrix from script 03 as the reference batch. The reference is not
# changed, so PBTA values stay as script 03 wrote them. Separate runs let a
# junction be corrected in one source when it is too sparse in the other.
#
# is_cell_line is a covariate, estimated from the PBTA cell lines, so that cell
# line vs. tumor differences are not removed as batch effects.
#
# A source with fewer than min_samples_for_scale samples (the two CHLA lines) gets
# ComBat's mean-only adjustment, because its variance cannot be estimated well.
#
# Junctions that cannot be modeled keep their uncorrected log2(CPM + 1), as in
# script 03. The status table records which these are.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(readr)
  library(sva)
})

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
results_dir <- file.path(root_dir, "analyses", "02-pbta-junction-processing", "results")

## Same thresholds as script 03
min_non_na_values <- 10L
min_non_na_per_batch <- 2L
min_samples_for_scale <- 3L

## ComBat estimates its priors within each chunk, so chunk size and seed affect
## results slightly; the number of workers does not.
random_seed <- 1L
chunk_size <- 25000L
n_workers <- as.integer(Sys.getenv("COMBAT_WORKERS", unset = "6"))

## Load data
sample_meta <- read_tsv(file.path(results_dir, "depmap-chla-sample-metadata.tsv"),
                        show_col_types = FALSE)
cpm_mat <- as.data.table(arrow::read_parquet(
  file.path(results_dir, "depmap-chla-splice-junction-cpm.parquet")
))
junctions <- cpm_mat$junction
new_log2 <- log2(as.matrix(cpm_mat[, sample_meta$Bioassay_ID, with = FALSE]) + 1)
rownames(new_log2) <- junctions
rm(cpm_mat)

row_vars <- function(x) {
  n <- rowSums(!is.na(x))
  (rowSums(x^2, na.rm = TRUE) - rowSums(x, na.rm = TRUE)^2 / n) / (n - 1)
}
row_varies <- function(x) {
  n <- rowSums(!is.na(x))
  v <- row_vars(x)
  n >= 2L & is.finite(v) & v > 1e-12
}

sources <- split(sample_meta$Bioassay_ID, sample_meta$source)
candidates <- lapply(sources, function(ids) {
  x <- new_log2[, ids, drop = FALSE]
  junctions[rowSums(!is.na(x)) >= min_non_na_per_batch & row_varies(x)]
})

## Read only the PBTA rows that may be used
load_pbta <- function(file) {
  keep <- unique(unlist(candidates, use.names = FALSE))
  dt <- arrow::open_dataset(file.path(results_dir, file)) %>%
    dplyr::filter(junction %in% keep) %>%
    dplyr::collect() %>%
    as.data.table()
  ids <- setdiff(names(dt), "junction")
  mat <- as.matrix(dt[, ..ids])
  rownames(mat) <- dt$junction
  mat
}
message("Loading ComBat-corrected PBTA matrix...")
pbta_log2 <- load_pbta("all-pbta-splice-junction-log2-cpm-combat-corrected.parquet")

## Script 03 leaves sparse junctions uncorrected for RNA library. Record them,
## because the reference for those junctions still contains library effects.
message("Identifying junctions corrected in PBTA...")
pbta_raw <- load_pbta("all-pbta-splice-junction-cpm.parquet")
pbta_raw <- pbta_raw[rownames(pbta_log2), colnames(pbta_log2)]
pbta_corrected <- rowSums(abs(log2(pbta_raw + 1) - pbta_log2) > 2e-5, na.rm = TRUE) > 0
rm(pbta_raw)
invisible(gc())

pbta_meta <- read_tsv(
  file.path(root_dir, "analyses", "00-create-cohort-histologies", "results",
            "cohort-histologies.tsv"),
  show_col_types = FALSE
) %>%
  dplyr::distinct(Kids_First_Biospecimen_ID, .keep_all = TRUE) %>%
  dplyr::transmute(sample_id = Kids_First_Biospecimen_ID, source = "PBTA",
                   broad_group,
                   is_cell_line = composition == "Derived Cell Line")
pbta_meta <- pbta_meta[match(colnames(pbta_log2), pbta_meta$sample_id), ]
if (anyNA(pbta_meta)) stop("PBTA metadata are missing for at least one sample.")

corrected_log2 <- new_log2
status <- data.table(junction = junctions,
                     pbta_combat_corrected = unname(pbta_corrected[junctions]))

for (src in names(sources)) {

  ids <- sources[[src]]
  meta <- bind_rows(
    pbta_meta,
    sample_meta %>%
      dplyr::filter(source == src) %>%
      dplyr::transmute(sample_id = Bioassay_ID, source, broad_group,
                       is_cell_line = TRUE)
  )
  meta <- meta[match(c(colnames(pbta_log2), ids), meta$sample_id), ]
  if (!all(meta$broad_group %in% pbta_meta$broad_group)) {
    stop("A ", src, " broad_group is not a PBTA broad_group.")
  }
  batch <- factor(meta$source, levels = c("PBTA", src))
  mod <- model.matrix(~ broad_group + is_cell_line, data = meta)
  design <- cbind(mod, batch = as.numeric(batch == src))
  if (qr(design)$rank < ncol(design)) stop("The ", src, " design is not full rank.")

  ## A row with NAs is estimable if its observed samples still give a full-rank
  ## design. Rank depends only on which distinct design rows are observed, so
  ## test each distinct combination once.
  design_key <- apply(design, 1, paste, collapse = "")
  design_rows <- design[!duplicated(design_key), , drop = FALSE]
  design_group <- match(design_key, unique(design_key))

  src_junctions <- intersect(candidates[[src]], rownames(pbta_log2))
  set.seed(random_seed)
  src_junctions <- sample(src_junctions)
  chunks <- split(src_junctions,
                  ceiling(seq_along(src_junctions) / chunk_size))
  mean_only <- length(ids) < min_samples_for_scale
  message("Correcting ", src, if (mean_only) " (mean only)", ": ", length(src_junctions),
          " candidate junctions in ", length(chunks), " chunk(s)...")

  chunk_results <- parallel::mclapply(chunks, function(jc) {
    pbta_chunk <- pbta_log2[jc, , drop = FALSE]
    dat <- cbind(pbta_chunk, new_log2[jc, ids, drop = FALSE])
    observed <- !is.na(dat)

    observed_groups <- vapply(
      seq_len(nrow(design_rows)),
      function(g) rowSums(observed[, design_group == g, drop = FALSE]) > 0,
      logical(nrow(dat))
    )
    pattern <- apply(observed_groups + 0L, 1, paste, collapse = "")
    first <- which(!duplicated(pattern))
    full_rank <- vapply(first, function(i) {
      qr(design_rows[observed_groups[i, ], , drop = FALSE])$rank == ncol(design)
    }, logical(1))

    eligible <- rowSums(observed[, batch == "PBTA"]) >= min_non_na_values &
      row_varies(pbta_chunk) &
      full_rank[match(pattern, pattern[first])]
    if (sum(eligible) < 2L) return(list(NULL))

    fit <- suppressMessages(sva::ComBat(dat[eligible, ], batch = batch, mod = mod,
                                        ref.batch = "PBTA",
                                        mean.only = mean_only))
    list(round(fit[, ids, drop = FALSE], 5))
  }, mc.cores = n_workers, mc.preschedule = FALSE)

  failed <- vapply(chunk_results, inherits, logical(1), what = "try-error")
  if (any(failed)) stop("ComBat failed for ", src, ": ", chunk_results[[which(failed)[1]]])
  ## a killed worker returns NULL; without this check its junctions would be
  ## reported as uncorrected
  killed <- vapply(chunk_results, is.null, logical(1))
  if (any(killed)) {
    stop("ComBat failed for ", src, ": ", sum(killed), " worker(s) were killed ",
         "(out of memory? try a lower COMBAT_WORKERS)")
  }
  chunk_results <- lapply(chunk_results, `[[`, 1L)

  ## ComBat can return NaN where a prior fit fails; never save these as corrected
  fit <- do.call(rbind, unname(chunk_results))
  lost <- rowSums(is.na(fit) != is.na(new_log2[rownames(fit), ids])) > 0
  if (any(lost)) {
    message("Leaving ", sum(lost), " junctions uncorrected: non-finite ComBat output.")
    fit <- fit[!lost, , drop = FALSE]
  }
  corrected_log2[rownames(fit), ids] <- fit

  status[, (src) := fcase(
    junction %chin% rownames(fit), "corrected",
    rowSums(!is.na(new_log2[, ids])) == 0, "no_record",
    default = "uncorrected"
  )]
  print(table(status[[src]]))
}

arrow::write_parquet(
  data.table(junction = junctions, corrected_log2),
  file.path(results_dir, "depmap-chla-splice-junction-log2-cpm-combat-corrected.parquet"),
  compression = "zstd"
)
arrow::write_parquet(
  status,
  file.path(results_dir, "depmap-chla-combat-status.parquet"),
  compression = "zstd"
)

sessionInfo()
