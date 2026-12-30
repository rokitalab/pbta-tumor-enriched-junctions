################################################################################
# 03-batch-correct-all-pbta-junction-cpm.R
# Batch correction using ComBat for RNA library prep effects
#
# Author: Ryan Corbett
# usage: Rscript --vanilla 03-batch-correct-all-pbta-junction-cpm.R
################################################################################

## Load packages
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(readr)
  library(rprojroot)
  library(sva)
})

## Set up paths
root_dir <- find_root(has_dir(".git"))
analysis_dir <- file.path(root_dir, "analyses", "02-pbta-junction-processing")
results_dir <- file.path(analysis_dir, "results")

## Batch-correct only junctions observed sufficiently often for a stable model.
## Ineligible junctions remain in the output as uncorrected log2(CPM + 1).
min_non_na_values <- 10L
min_non_na_per_batch <- 2L

## Use a fixed seed so the randomized junction order is reproducible.
random_seed <- 1L

## Input and output files
cohort_hist_file <- file.path(
  root_dir,
  "analyses",
  "00-create-cohort-histologies",
  "results",
  "cohort-histologies.tsv"
)
input_file <- file.path(results_dir, "all-pbta-splice-junction-cpm.parquet")
pbta_merged_file <- file.path(
  results_dir,
  "pbta-merged-norm-junction-cts.parquet"
)
output_file <- file.path(
  results_dir,
  "all-pbta-splice-junction-log2-cpm-combat-corrected.parquet"
)
batch_corrected_pbta_file <- file.path(
  results_dir,
  "pbta-merged-norm-batch-corrected-junction-cts.parquet"
)

## Process 50,000 junctions in each chunk to limit peak memory use.
chunk_size <- 50000L
## Chunks are independent and are corrected in parallel. 6 workers ran out of
## memory on a 123 GB machine, on top of the full CPM matrix.
n_workers <- as.integer(Sys.getenv("COMBAT_WORKERS", unset = "3"))

## Load the junction CPM matrix and cohort annotations
message("Loading all-PBTA junction CPM matrix...")
junction_cpm <- as.data.table(arrow::read_parquet(input_file))

if (!"junction" %in% names(junction_cpm)) {
  stop("The input matrix must contain a 'junction' column.")
}

sample_ids <- setdiff(names(junction_cpm), "junction")
if (!length(sample_ids)) {
  stop("The input matrix contains no sample columns.")
}

## Randomize row indices without copying the full CPM matrix so each ComBat
## chunk is broadly representative.
set.seed(random_seed)
junction_indices <- sample.int(nrow(junction_cpm))

cohort_hist <- readr::read_tsv(cohort_hist_file, show_col_types = FALSE)
required_columns <- c(
  "Kids_First_Biospecimen_ID", "RNA_library", "broad_group"
)
if (!all(required_columns %in% names(cohort_hist))) {
  stop(
    "The cohort-histologies file must contain: ",
    paste(required_columns, collapse = ", "),
    "."
  )
}

## Prepare sample metadata in the exact order of matrix columns.
sample_metadata <- cohort_hist %>%
  dplyr::select(Kids_First_Biospecimen_ID, RNA_library, broad_group) %>%
  dplyr::distinct(Kids_First_Biospecimen_ID, .keep_all = TRUE)

sample_metadata <- sample_metadata[
  match(sample_ids, sample_metadata$Kids_First_Biospecimen_ID),
]

batch <- sample_metadata$RNA_library
names(batch) <- sample_ids

if (anyNA(batch)) {
  missing_samples <- names(batch)[is.na(batch)]
  stop(
    "RNA library type is missing for ",
    length(missing_samples),
    " matrix sample(s): ",
    paste(missing_samples, collapse = ", "),
    "."
  )
}

if (anyNA(sample_metadata$broad_group)) {
  missing_samples <- sample_metadata$Kids_First_Biospecimen_ID[
    is.na(sample_metadata$broad_group)
  ]
  stop(
    "Broad histology group is missing for ",
    length(missing_samples), " matrix sample(s): ",
    paste(missing_samples, collapse = ", "),
    "."
  )
}

batch <- as.factor(batch)
batches <- lapply(levels(batch), function(level) which(batch == level))

combat_mod <- stats::model.matrix(~ broad_group, data = sample_metadata)

## Reproduce ComBat's design matrix so sparse junctions can be screened for
## identifiability before ComBat reaches its row-wise NA-aware model fit.
## ComBat removes all-one columns (the intercept in combat_mod) after binding
## the batch indicators and covariates.
combat_design <- cbind(stats::model.matrix(~ -1 + batch), combat_mod)
combat_design <- combat_design[, !apply(
  combat_design,
  2L,
  function(x) all(x == 1)
), drop = FALSE]
combat_design_rank <- qr(combat_design)$rank

if (combat_design_rank < ncol(combat_design)) {
  stop(
    "The batch and broad_group covariates are confounded; ComBat's design ",
    "matrix is not full rank."
  )
}

## ComBat cannot estimate a scale adjustment for a junction with zero
## within-batch variance. It also cannot fit a batch-plus-histology model for
## a sparse junction when the samples with observed values do not yield a
## full-rank design. Those rows are retained in the output but left as
## uncorrected log2(CPM + 1).
combat_eligible_rows <- function(log2_cpm_mat, batches, combat_design) {
  eligible <- rep(TRUE, nrow(log2_cpm_mat))
  
  for (sample_indices in batches) {
    batch_variance <- apply(
      log2_cpm_mat[, sample_indices, drop = FALSE],
      1L,
      stats::var,
      na.rm = TRUE
    )
    eligible <- eligible & is.finite(batch_variance) & batch_variance > 0
  }
  
  ## ComBat uses a separate least-squares fit for rows containing NAs. Check
  ## the exact design available for each such row to prevent solve() from
  ## receiving a singular cross-product matrix.
  missing_cpm <- is.na(log2_cpm_mat)
  rows_requiring_rank_check <- which(eligible & rowSums(missing_cpm) > 0L)
  
  if (length(rows_requiring_rank_check)) {
    eligible[rows_requiring_rank_check] <- vapply(
      rows_requiring_rank_check,
      function(row_index) {
        observed_samples <- !missing_cpm[row_index, ]
        qr(combat_design[observed_samples, , drop = FALSE])$rank ==
          ncol(combat_design)
      },
      logical(1L)
    )
  }
  
  eligible
}

## Identify rows eligible for batch correction, one sample column at a time to
## avoid allocating a full logical matrix. Ineligible rows are retained in the
## final matrix without batch correction.
message(
  "Identifying junctions with at least ", min_non_na_values,
  " non-NA CPM values and at least ", min_non_na_per_batch,
  " non-NA values in every RNA-library batch for ComBat..."
)
total_non_na <- integer(nrow(junction_cpm))
enough_per_batch <- rep(TRUE, nrow(junction_cpm))
for (sample_indices in batches) {
  batch_non_na <- integer(nrow(junction_cpm))
  for (sample_id in sample_ids[sample_indices]) {
    batch_non_na <- batch_non_na + !is.na(junction_cpm[[sample_id]])
  }
  total_non_na <- total_non_na + batch_non_na
  enough_per_batch <- enough_per_batch & batch_non_na >= min_non_na_per_batch
}
keep_rows <- (total_non_na >= min_non_na_values & enough_per_batch)[junction_indices]

n_ineligible <- sum(!keep_rows)
combat_junction_indices <- junction_indices[keep_rows]
rm(keep_rows, total_non_na, enough_per_batch, batch_non_na)
gc()

message(
  "ComBat will correct ", length(combat_junction_indices),
  " junctions; ", n_ineligible,
  " ineligible junctions will remain uncorrected."
)

## Convert the input matrix to the output scale one column at a time. This
## establishes the correct uncorrected value for every junction without
## allocating a second full junction-by-sample matrix.
message("Converting all junction CPMs to log2(CPM + 1)...")
for (sample_id in sample_ids) {
  data.table::set(junction_cpm, j = sample_id,
                  value = log2(junction_cpm[[sample_id]] + 1))
}
invisible(gc())

## Run ComBat separately for eligible junction chunks. Corrected values are
## written back into junction_cpm immediately, so neither a second complete
## matrix nor a list of all ComBat chunks is retained in memory. Corrected rows
## are recorded, to update the long-form table from the matrix later.
## Randomizing combat_junction_indices makes each chunk broadly representative.
n_junctions <- length(combat_junction_indices)
chunk_starts <- if (n_junctions) {
  seq.int(1L, n_junctions, by = chunk_size)
} else {
  integer()
}
is_corrected <- logical(nrow(junction_cpm))

message(
  "Batch-correcting ", n_junctions, " junctions in ",
  length(chunk_starts), " chunk(s) of up to ", chunk_size, " rows..."
)

## Correct one chunk; returns the corrected values of its eligible rows.
correct_chunk <- function(i) {
  start <- chunk_starts[[i]]
  end <- min(start + chunk_size - 1L, n_junctions)
  row_indices <- combat_junction_indices[start:end]

  log2_cpm_chunk <- as.matrix(junction_cpm[row_indices, ..sample_ids])
  storage.mode(log2_cpm_chunk) <- "double"
  eligible_rows <- combat_eligible_rows(
    log2_cpm_chunk,
    batches,
    combat_design
  )

  corrected <- NULL
  if (any(eligible_rows)) {
    corrected <- round(sva::ComBat(
      dat = log2_cpm_chunk[eligible_rows, , drop = FALSE],
      batch = batch,
      mod = combat_mod,
      par.prior = TRUE
    ), 5)
  }

  list(row_indices = row_indices[eligible_rows],
       corrected = corrected,
       n_uncorrected = sum(!eligible_rows))
}

## Chunks are run in groups of n_workers, so at most that many corrected chunks
## are held in memory. Only this process changes junction_cpm.
chunk_groups <- split(seq_along(chunk_starts),
                      (seq_along(chunk_starts) - 1L) %/% n_workers)

for (chunk_group in chunk_groups) {
  message(
    "Processing chunk(s) ", paste(range(chunk_group), collapse = "-"), "/",
    length(chunk_starts), "..."
  )
  group_results <- parallel::mclapply(chunk_group, correct_chunk,
                                      mc.cores = n_workers,
                                      mc.preschedule = FALSE)

  for (k in seq_along(chunk_group)) {
    i <- chunk_group[[k]]
    result <- group_results[[k]]
    ## a worker that fails returns an error, one that is killed returns NULL
    if (!is.list(result)) {
      stop("ComBat failed for chunk ", i, ": ",
           if (is.null(result)) "the worker was killed (out of memory?)" else result)
    }

    if (!is.null(result$corrected)) {
      for (column in seq_along(sample_ids)) {
        data.table::set(junction_cpm, i = result$row_indices,
                        j = sample_ids[[column]],
                        value = result$corrected[, column])
      }
      is_corrected[result$row_indices] <- TRUE
    }
    if (result$n_uncorrected > 0L) {
      message(
        "Chunk ", i, ": leaving ", result$n_uncorrected, " junctions uncorrected ",
        "because at least one library batch has zero within-batch variance or ",
        "the observed samples do not provide a full-rank ComBat design."
      )
    }
  }

  rm(group_results, result)
  gc()
}

message("Saving ComBat-corrected log2 CPM matrix...")
arrow::write_parquet(junction_cpm, output_file, compression = "zstd")
gc()

## Replace the long-form PBTA junction CPM values with their ComBat-corrected
## counterparts. ComBat operates on log2(CPM + 1), so transform its output
## back to CPM here. Bound small negative values introduced by the adjustment
## at zero, as CPMs cannot be negative.
message("Loading long-form PBTA junction CPM table for replacement...")
pbta_merged <- as.data.table(arrow::read_parquet(pbta_merged_file))
required_pbta_columns <- c("junction", "sample_id", "junction_cpm")
if (!all(required_pbta_columns %in% names(pbta_merged))) {
  stop(
    "The PBTA merged junction table must contain: ",
    paste(required_pbta_columns, collapse = ", "),
    "."
  )
}

## Sort by junction and sample. Integer codes of the sorted IDs give the same
## order as the IDs and are much faster to sort.
junction_levels <- sort(unique(pbta_merged$junction), method = "radix")
sample_levels <- sort(unique(pbta_merged$sample_id), method = "radix")
pbta_merged[, `:=`(junction_code = data.table::chmatch(junction, junction_levels),
                   sample_code = data.table::chmatch(sample_id, sample_levels))]
data.table::setkey(pbta_merged, sample_code)

## The original long-form table already contains the correct values for every
## uncorrected row. Replace only corrected junctions, one sample at a time, by
## looking up each record's row in the corrected matrix.
message("Replacing corrected PBTA junction CPMs...")
matrix_row <- data.table::chmatch(junction_levels, junction_cpm$junction)
matrix_row[!is_corrected[matrix_row]] <- NA_integer_
sample_rows <- pbta_merged[, .(start = .I[1L], n = .N), by = sample_code]
for (i in seq_len(nrow(sample_rows))) {
  sample_id <- sample_levels[[sample_rows$sample_code[[i]]]]
  if (!sample_id %in% sample_ids) next
  rows <- seq.int(sample_rows$start[[i]], length.out = sample_rows$n[[i]])
  corrected_log2 <- junction_cpm[[sample_id]][matrix_row[pbta_merged$junction_code[rows]]]
  has_value <- !is.na(corrected_log2)
  data.table::set(pbta_merged, i = rows[has_value], j = "junction_cpm",
                  value = round(pmax(2^corrected_log2[has_value] - 1, 0), 5))
}
rm(junction_cpm)
invisible(gc())

data.table::setkey(pbta_merged, junction_code, sample_code)
pbta_merged[, c("junction_code", "sample_code") := NULL]
## the codes were in ID order, so the table is sorted by its IDs
data.table::setattr(pbta_merged, "sorted", c("junction", "sample_id"))

message("Saving PBTA junction table with batch-corrected CPMs...")
arrow::write_parquet(pbta_merged, batch_corrected_pbta_file, compression = "zstd")

sessionInfo()
