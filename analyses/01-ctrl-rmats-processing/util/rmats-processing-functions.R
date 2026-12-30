## Functions for processing control rMATS data
#
## Author: Ryan Corbett
#
## January 2026

# Performance notes:
# - data.table only uses its optimized grouped aggregation ("GForce") when
#   `mean`, `median`, `sd`, `max`, etc. are called by name inside `[...]`.
#   Calling them through a variable (e.g. `aggregation_fun(x)`) falls back to
#   evaluating an R function once per group, which is ~100x slower for large
#   tables. Summary functions are therefore selected by name ("mean"/"median").
# - Junction and splice event IDs are built once per unique event rather than
#   once per sample row.

# start coordinate columns converted from 0- to 1-based, by event type
rmats_start_coord_cols <- list(
  "SE" = c("exonStart_0base", "upstreamES", "downstreamES"),
  "RI" = c("upstreamES", "downstreamES"),
  "A3SS" = c("flankingES", "longExonStart_0base", "shortES"),
  "A5SS" = c("flankingES", "longExonStart_0base", "shortES")
)

# splice event coordinate columns, by event type (used for junction and PSI IDs)
rmats_event_coord_cols <- list(
  "SE" = c("exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
           "downstreamES", "downstreamEE"),
  "RI" = c("riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE",
           "downstreamES", "downstreamEE"),
  "A3SS" = c("longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE"),
  "A5SS" = c("longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE")
)

# junction count columns used downstream, by event type
rmats_count_cols <- list(
  "SE" = c("upstream_to_target_count", "target_to_downstream_count",
           "upstream_to_downstream_count"),
  "RI" = c("upstream_to_intron_count", "intron_to_downstream_count",
           "upstream_to_downstream_count"),
  "A3SS" = c("long_to_flanking_count", "short_to_flanking_count"),
  "A5SS" = c("long_to_flanking_count", "short_to_flanking_count")
)

# Apply FUN to independent chunks in parallel forked processes, which share the
# input tables instead of copying them. Results keep the order of X. Set
# CTRL_WORKERS to change the number of processes (1 = one chunk at a time; use
# fewer if memory runs out). Stops if any chunk fails or its process is killed.
chunk_lapply <- function(X, FUN, n_workers = as.integer(Sys.getenv("CTRL_WORKERS", unset = "8"))){

  if (is.na(n_workers) || n_workers < 1L) stop("CTRL_WORKERS must be 1 or more.")
  if (n_workers == 1L || length(X) < 2L) return(lapply(X, FUN))

  # each result is wrapped in a list so a killed process (NULL) can be told
  # apart from a chunk that returns NULL
  res <- suppressWarnings(
    parallel::mclapply(X, function(x) list(FUN(x)), mc.cores = n_workers,
                       mc.preschedule = FALSE)
  )
  failed <- which(!vapply(res, is.list, logical(1)))
  if (length(failed) > 0) {
    msg <- res[[failed[1]]]
    stop("Chunk ", failed[1], " of ", length(X), " failed: ",
         if (is.null(msg)) "its process was killed (out of memory? try a lower CTRL_WORKERS)" else msg)
  }
  lapply(res, `[[`, 1L)

}

# Load a merged rMATS file, strip the sample ID suffix, filter for the
# requested samples, and convert start coordinates to one-based.
# Columns not used for PSI or junction processing are not read, so the sample
# filter and later steps copy less data.
# The suffix is stripped on unique sample IDs only, and samples are filtered
# before coordinates are converted (in place), to avoid full-table copies.
# If `cache_file` is given, the sample-filtered table (suffix-free sample IDs,
# original 0-based start coordinates) is also written there as parquet, for
# downstream modules (05-summarize-TEJs) to read instead of the full rMATS file.
# With `cache_in_background = TRUE` a forked process writes it while the script
# goes on; call `wait_for_cache_files()` before relying on the file.
load_rmats <- function(file, event_type, sample_ids, keep_used_cols_only = TRUE,
                       cache_file = NULL, cache_in_background = FALSE){
  
  read_cols <- names(arrow::open_dataset(file)$schema)

  if (keep_used_cols_only) {
    keep_cols <- c("sample_id", "geneSymbol", "chr", "strand", "IncLevel1",
                   rmats_event_coord_cols[[event_type]],
                   rmats_count_cols[[event_type]])
    # keeps the file's column order
    read_cols <- intersect(read_cols, keep_cols)
  }

  df <- arrow::read_parquet(file, col_select = all_of(read_cols))
  setDT(df)

  if (is.factor(df$sample_id)) {
    df[, sample_id := as.character(sample_id)]
  }

  raw_ids <- unique(df$sample_id)
  short_ids <- sub("_.*", "", raw_ids)
  df[, sample_id := short_ids[chmatch(sample_id, raw_ids)]]

  df <- df[sample_id %chin% sample_ids]

  # save cohort-filtered table before start coordinates are converted
  if (!is.null(cache_file)) {
    write_cache <- function() {
      arrow::write_parquet(df, cache_file, compression = "zstd")
      TRUE
    }
    if (cache_in_background) {
      cache_jobs[[cache_file]] <- parallel::mcparallel(write_cache())
    } else {
      write_cache()
    }
  }

  # `1L` (not `1`) keeps the column integer: adding a double literal would
  # promote it, and converting a double to character can produce scientific
  # notation for round values (e.g. 185000000 -> "1.85e+08"), corrupting any
  # junction or splice ID pasted from it. as.integer() also guards against a
  # source column that was read as double. Coordinates are far below the
  # integer limit (2.1e9 vs. a ~249 Mb maximum chromosome).
  for (col in rmats_start_coord_cols[[event_type]]) {
    set(df, j = col, value = as.integer(df[[col]]) + 1L)
  }

  return(df)

}

# background cache file writes started by `load_rmats()`, by file path
cache_jobs <- new.env()

# Wait for background cache file writes; stops if one failed or was killed.
wait_for_cache_files <- function(){

  for (cache_file in ls(cache_jobs)) {
    result <- parallel::mccollect(cache_jobs[[cache_file]])[[1]]
    rm(list = cache_file, envir = cache_jobs)
    if (!isTRUE(result)) stop("Could not write ", cache_file, ": ", result)
  }

}

# normalize a summary function argument to "mean" or "median"
match_summary_fun <- function(summary_fun){

  if (is.function(summary_fun)) {
    if (identical(summary_fun, mean)) return("mean")
    if (identical(summary_fun, median)) return("median")
    stop("summary function must be mean or median")
  }

  match.arg(summary_fun, c("mean", "median"))

}

# reformat rMATS data frames to include junction coordinate intervals, and filter for relevant columns
define_junctions_targets <- function(df, event_type){

  df <- as.data.table(df)

  # columns defining each splice event's junctions, and count columns to retain
  if (event_type == "SE") {
    key_cols <- c("chr", "upstreamES", "upstreamEE", "exonStart_0base",
                  "exonEnd", "downstreamES", "downstreamEE")
    count_cols <- c("upstream_to_target_count", "target_to_downstream_count",
                    "upstream_to_downstream_count")
    jc_cols <- c("up_incl_jc", "down_incl_jc", "skip_jc")
  } else if (event_type == "RI") {
    key_cols <- c("chr", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE")
    count_cols <- c("upstream_to_intron_count", "intron_to_downstream_count",
                    "upstream_to_downstream_count")
    jc_cols <- c("up_incl_jc", "down_incl_jc", "skip_jc")
  } else if (event_type %in% c("A3SS", "A5SS")) {
    key_cols <- c("chr", "strand", "flankingES", "flankingEE", "longExonStart_0base",
                  "longExonEnd", "shortES", "shortEE")
    count_cols <- c("long_to_flanking_count", "short_to_flanking_count")
    jc_cols <- c("long_incl_jc", "short_incl_jc")
  }

  # Build junction IDs once per unique event. Coordinates are cast to integer
  # before pasting: they are doubles after the 0- to 1-based `+ 1` conversion,
  # and converting doubles to character can produce scientific notation
  # (e.g. 100000 -> "1e+05"), which would not match the PBTA junction IDs.
  # Assign each row an integer event index with a single ordering pass, then
  # build junction IDs only on the unique events and index them back onto the
  # sample rows. This replaces a join on all key columns, whose sort
  # (data.table forderv/bmerge) dominated runtime.
  event_idx <- frankv(df, cols = key_cols, ties.method = "dense")
  first_row <- !duplicated(event_idx)
  events <- df[first_row, key_cols, with = FALSE]
  events_pos <- event_idx[first_row]
  int <- lapply(events[, setdiff(key_cols, c("chr", "strand")), with = FALSE], as.integer)

  if (event_type == "SE") {
    events[, `:=`(
      up_incl_jc = paste0(chr, ":", int$upstreamES, "-", int$upstreamEE, "_",
                          int$exonStart_0base, "-", int$exonEnd),
      down_incl_jc = paste0(chr, ":", int$exonStart_0base, "-", int$exonEnd, "_",
                            int$downstreamES, "-", int$downstreamEE),
      skip_jc = paste0(chr, ":", int$upstreamES, "-", int$upstreamEE, "_",
                       int$downstreamES, "-", int$downstreamEE)
    )]
  } else if (event_type == "RI") {
    events[, `:=`(
      up_incl_jc = paste0(chr, ":", int$upstreamES, "-", int$upstreamEE, "_",
                          int$upstreamEE, "-", int$downstreamES),
      down_incl_jc = paste0(chr, ":", int$upstreamEE, "-", int$downstreamES, "_",
                            int$downstreamES, "-", int$downstreamEE),
      skip_jc = paste0(chr, ":", int$upstreamES, "-", int$upstreamEE, "_",
                       int$downstreamES, "-", int$downstreamEE)
    )]
  } else {
    flank <- paste0(int$flankingES, "-", int$flankingEE)
    long <- paste0(int$longExonStart_0base, "-", int$longExonEnd)
    short <- paste0(int$shortES, "-", int$shortEE)

    # junction coordinates are ordered by genomic position, which depends on
    # strand and on whether the flanking exon is up- (A3SS) or downstream (A5SS)
    # of the alternative exon on the transcript
    flank_first <- if (event_type == "A3SS") events$strand == "+" else events$strand == "-"
    events[, `:=`(
      long_incl_jc = fcase(strand %chin% c("+", "-") & flank_first, paste0(chr, ":", flank, "_", long),
                           strand %chin% c("+", "-") & !flank_first, paste0(chr, ":", long, "_", flank)),
      short_incl_jc = fcase(strand %chin% c("+", "-") & flank_first, paste0(chr, ":", flank, "_", short),
                            strand %chin% c("+", "-") & !flank_first, paste0(chr, ":", short, "_", flank))
    )]
  }

  # index junction IDs back onto sample rows
  reformatted_df <- df[, c("sample_id", "geneSymbol", count_cols), with = FALSE]

  for (jc in jc_cols) {
    jc_map <- character(max(event_idx, 0L))
    jc_map[events_pos] <- events[[jc]]
    set(reformatted_df, j = jc, value = jc_map[event_idx])
  }

  setcolorder(reformatted_df, c("sample_id", "geneSymbol", jc_cols, count_cols))

  return(reformatted_df)

}

# create data frame of rmats-derived target counts by sample
create_target_df <- function(df){

  target_df <- df[
    # in rare cases that target coordinates are duplicated, calculate max
    , .(target_count = max(target_count, na.rm = TRUE)),
    by = .(sample_id, geneSymbol, target)
  ]

  return(target_df)

}

# Integer index of the unique splice event of each row (chr, strand and all
# event coordinates). Ordering the rows is slow for large tables, so calculate
# this once per event type and pass it as `event_idx` to `create_psi_df()`,
# `add_star_psi_fill()` and `extract_junctions_in_chunks()`.
rmats_event_index <- function(df, event_type){

  frankv(df, cols = c("chr", "strand", rmats_event_coord_cols[[event_type]]),
         ties.method = "dense")

}

# Extract per-sample junction counts (sample_id, junction, junction_ct) from a
# `load_rmats()` table. Junction IDs are built once per unique event with
# `define_junctions_targets()` and stored as a factor, so sample rows hold
# integers instead of strings. Rows are in the order of running
# `create_junction_df()` on `chunk_size` input rows at a time.
extract_junctions_in_chunks <- function(df, event_type, chunk_size = 1e7,
                                        event_idx = rmats_event_index(df, event_type)){

  n <- nrow(df)
  starts <- seq(1, n, by = chunk_size)

  print(glue::glue("Extracting {event_type} junctions in {length(starts)} chunk(s)..."))

  first_row <- which(!duplicated(event_idx))
  events <- define_junctions_targets(df[first_row], event_type = event_type)
  # junction ID columns, in the order of their count columns
  jc_cols <- grep("_jc$", names(events), value = TRUE)
  count_cols <- rmats_count_cols[[event_type]]
  junction_levels <- unique(na.omit(unlist(events[, jc_cols, with = FALSE],
                                           use.names = FALSE)))

  # junction code of each event index, for each junction column
  jc_codes <- lapply(jc_cols, function(jc) {
    codes <- integer(max(event_idx, 0L))
    codes[event_idx[first_row]] <- chmatch(events[[jc]], junction_levels)
    codes
  })

  chunk_list <- lapply(starts, function(s) {
    idx <- s:min(s + chunk_size - 1, n)
    chunk_event_idx <- event_idx[idx]
    chunk_ids <- df$sample_id[idx]
    rbindlist(lapply(seq_along(jc_cols), function(k) {
      data.table(sample_id = chunk_ids,
                 junction = jc_codes[[k]][chunk_event_idx],
                 junction_ct = df[[count_cols[[k]]]][idx])
    }))
  })

  junction_df <- rbindlist(chunk_list)
  setattr(junction_df$junction, "levels", junction_levels)
  setattr(junction_df$junction, "class", "factor")
  junction_df

}

# create data frame of rmats-derived junction counts by sample
create_junction_df <- function(df, event_type){

  # processing will differ based on event_type
  if (event_type == "SE"){

    # create unique rows for each inclusion and skipping junction
    junction_df <- rbindlist(list(
      df[, .(sample_id, geneSymbol,
                junction = up_incl_jc,
                junction_ct = upstream_to_target_count)],
      df[, .(sample_id, geneSymbol,
                junction = down_incl_jc,
                junction_ct = target_to_downstream_count)],
      df[, .(sample_id, geneSymbol,
                junction = skip_jc,
                junction_ct = upstream_to_downstream_count)]
    ))

  } else if (event_type == "RI"){

    # create unique rows for each inclusion and skipping junction
    junction_df <- rbindlist(list(
      df[, .(sample_id, geneSymbol,
                junction = up_incl_jc,
                junction_ct = upstream_to_intron_count)],
      df[, .(sample_id, geneSymbol,
                junction = down_incl_jc,
                junction_ct = intron_to_downstream_count)],
      df[, .(sample_id, geneSymbol,
                junction = skip_jc,
                junction_ct = upstream_to_downstream_count)]
    ))

  } else if (event_type %in% c("A5SS", "A3SS")){

    # create unique rows for each long and short inclusion junction
    junction_df <- rbindlist(list(
      df[, .(sample_id, geneSymbol,
                  junction = long_incl_jc,
                  junction_ct = long_to_flanking_count)],
      df[, .(sample_id, geneSymbol,
                  junction = short_incl_jc,
                  junction_ct = short_to_flanking_count)]
    ))

  }

  return(junction_df)

}

# generate aggregated normalized target cpm matrices
generate_norm_target_mat <- function(target_df,
                                     read_cts,
                                     hist,
                                     group_col = "gtex_subgroup",
                                     id_col = "Kids_First_Biospecimen_ID",
                                     aggregation_fun = mean){

  # Merge histology info
  target_df <- merge(
    target_df,
    hist[, c(id_col, group_col), with = FALSE],
    by.x = "sample_id",
    by.y = id_col,
    all.x = TRUE
  )

  # Merge read count info
  target_df <- merge(
    target_df,
    read_cts,
    by.x = "sample_id",
    by.y = "sample_id",
    all.x = TRUE
  )

  # calculate cpm
  target_df[, target_cpm :=
              target_count / used_read_count * 1000000
  ]

  # Group and summarize values
  agg_target_df <- target_df[
    , .(summary_target_cpm = aggregation_fun(target_cpm, na.rm = TRUE)),
    by = c(group_col, "target")
  ]

  # Pivot wider
  norm_target_mat <- dcast(
    agg_target_df,
    as.formula(paste("target ~", group_col)),
    value.var = "summary_target_cpm"
  )

  # return mat
  return(norm_target_mat)

}

# Collapse duplicate junction records and calculate per-sample junction CPM.
# Junctions can be reported by more than one splice event (within or across
# SE/RI/A3SS/A5SS) and, rarely, under more than one gene symbol. Keep the
# maximum count per sample and junction so each sample contributes a single
# value per junction to the group summaries (matches PBTA processing).
# Compute this once and reuse it for every grouping of the same samples.
compute_junction_cpm <- function(junction_df, read_cts){

  junction_cpm_df <- as.data.table(junction_df)[
    , .(junction_count = max(junction_ct)),
    by = .(sample_id, junction)
  ]

  read_cts <- as.data.table(read_cts)[, .(sample_id, used_read_count)]
  junction_cpm_df[read_cts, used_read_count := i.used_read_count, on = "sample_id"]

  junction_cpm_df[, junction_cpm := junction_count / used_read_count * 1000000]

  return(junction_cpm_df)

}

# Summarize per-sample junction CPM (from `compute_junction_cpm()`) by group,
# returning a list of wide matrices: `ct` (mean or median CPM) and `sd` (SD of CPM).
summarize_junction_cpm <- function(junction_cpm_df,
                                   hist,
                                   group_col,
                                   id_col = "Kids_First_Biospecimen_ID",
                                   summary_fun = "mean"){

  summary_fun <- match_summary_fun(summary_fun)

  groups <- as.data.table(hist)[, c(id_col, group_col), with = FALSE]
  setnames(groups, c("sample_id", "summary_group"))

  junction_df <- junction_cpm_df[groups, on = "sample_id", nomatch = 0L,
                                 allow.cartesian = TRUE]

  # mean/median and sd are called by name so data.table uses GForce
  if (summary_fun == "median") {
    agg_df <- junction_df[, .(summary_junction_cpm = median(junction_cpm, na.rm = TRUE),
                              sd_junction_cpm = sd(junction_cpm, na.rm = TRUE)),
                          by = .(summary_group, junction)]
  } else {
    agg_df <- junction_df[, .(summary_junction_cpm = mean(junction_cpm, na.rm = TRUE),
                              sd_junction_cpm = sd(junction_cpm, na.rm = TRUE)),
                          by = .(summary_group, junction)]
  }

  list(
    ct = dcast(agg_df, junction ~ summary_group, value.var = "summary_junction_cpm"),
    sd = dcast(agg_df, junction ~ summary_group, value.var = "sd_junction_cpm")
  )

}

# Collapse junctions, calculate CPM, and summarize by group in one call.
# Returns list(ct = mean/median CPM matrix, sd = CPM SD matrix).
generate_junction_mats <- function(junction_df,
                                   read_cts,
                                   hist,
                                   group_col = "gtex_subgroup",
                                   id_col = "Kids_First_Biospecimen_ID",
                                   summary_fun = "mean"){

  summarize_junction_cpm(compute_junction_cpm(junction_df, read_cts),
                         hist, group_col, id_col, summary_fun)

}

# Generate mean/median and SD junction CPM matrices from a merged long-form
# junction table in chunks of junctions, to limit memory use. Every record for
# a given junction falls in the same chunk, so duplicate sample/junction
# records are still collapsed correctly. Returns list(ct, sd).
summarize_junctions_in_chunks <- function(junction_df,
                                          read_cts,
                                          hist,
                                          group_col,
                                          id_col = "Kids_First_Biospecimen_ID",
                                          summary_fun = "mean",
                                          junction_chunk_size = 1e5){

  junction_df <- as.data.table(junction_df)
  setkey(junction_df, junction)

  junction_ids <- unique(junction_df$junction)
  chunk_starts <- seq.int(1L, length(junction_ids), by = junction_chunk_size)
  ct_list <- sd_list <- vector("list", length(chunk_starts))

  for (i in seq_along(chunk_starts)) {

    end <- min(chunk_starts[[i]] + junction_chunk_size - 1L, length(junction_ids))
    chunk_ids <- junction_ids[chunk_starts[[i]]:end]

    mats <- generate_junction_mats(junction_df[.(chunk_ids), nomatch = 0L],
                                   read_cts, hist, group_col, id_col, summary_fun)
    ct_list[[i]] <- mats$ct
    sd_list[[i]] <- mats$sd

  }

  # groups with no data in a chunk are absent from that chunk's matrix, so
  # fill missing columns with NA and restore a consistent column order
  bind_chunks <- function(mat_list) {
    mat <- rbindlist(mat_list, use.names = TRUE, fill = TRUE)
    setcolorder(mat, c("junction", sort(setdiff(names(mat), "junction"), method = "radix")))
    mat
  }

  list(ct = bind_chunks(ct_list), sd = bind_chunks(sd_list))

}

# ---- STAR junction fill ----------------------------------------------------
#
# rMATS only reports a junction for a sample when it detects the splice event
# the junction belongs to, so per-sample junction counts are missing for many
# junction/sample pairs. These functions fill those gaps from STAR
# SJ.out.tab junction counts (`unique_reads`), normalized against the same
# rMATS input read counts and multiplied by a per-sample STAR-to-rMATS scale
# factor (see `estimate_star_scale_factors()`), so each sample in a STAR-filled
# set contributes a value to every junction's mean and SD. A junction absent from a sample's STAR
# output had no reads in that sample and is filled with 0.
#
# Only true splice junctions can be filled. Intron retention inclusion
# junctions (exon-intron, e.g. "chr:a-b_b-c") are not recorded by STAR and
# keep rMATS values only.

# Map junction IDs ("chr:a-b_c-d", 1-based exon coordinates) to STAR intron
# coordinates: the intron starts one base after the upstream exon end and ends
# one base before the downstream exon start. Non-splice junctions (intron
# shorter than 1 bp) get NA coordinates.
junction_to_intron <- function(junctions){

  up_end <- as.integer(sub("^[^:]+:[0-9]+-([0-9]+)_.*$", "\\1", junctions))
  down_start <- as.integer(sub("^.*_([0-9]+)-[0-9]+$", "\\1", junctions))
  is_splice <- !is.na(up_end) & !is.na(down_start) & down_start - up_end >= 2L

  data.table(chr = sub(":.*", "", junctions),
             intron_start = fifelse(is_splice, up_end + 1L, NA_integer_),
             intron_end = fifelse(is_splice, down_start - 1L, NA_integer_))

}

# Load STAR junction counts for the requested samples from the merged control
# SJ file (needs star-junction-functions.R).
# Stops if any requested sample is absent from the file.
load_star_junctions <- function(sj_file, sample_ids){

  star_df <- read_star_junctions(
    sj_file, sample_ids,
    columns = c("sample_id", "chr", "intron_start", "intron_end",
                "annotated", "unique_reads")
  )

  missing_ids <- setdiff(unique(sample_ids), unique(star_df$sample_id))
  if (length(missing_ids) > 0) {
    stop(glue::glue("{length(missing_ids)} sample(s) missing from the STAR ",
                    "junction file, e.g. {paste(head(missing_ids, 5), collapse = ', ')}"))
  }

  star_df

}

# Index STAR counts by the junctions in `junction_levels` (integer junction
# codes are positions in `junction_levels`). Introns are recoded as integers;
# each junction code maps to one intron code (NA for non-splice junctions),
# and STAR rows are keyed by intron code so each chunk looks up only its
# introns.
prepare_star_fill <- function(star_df, junction_levels){

  jc_coords <- junction_to_intron(junction_levels)

  intron_keys <- unique(jc_coords[!is.na(intron_start)])
  intron_keys[, intron_id := .I]

  jc_intron <- intron_keys[jc_coords, on = .(chr, intron_start, intron_end),
                           x.intron_id]

  star_idx <- star_df[intron_keys, on = .(chr, intron_start, intron_end),
                      nomatch = 0L,
                      .(intron_id = i.intron_id, sample_id,
                        star_count = unique_reads, annotated)]
  setkey(star_idx, intron_id, sample_id)

  # intron annotation status from STAR (1 = annotated in any sample)
  intron_annot <- star_idx[, .(annotated = max(annotated)), keyby = intron_id]

  list(jc_intron = jc_intron, star = star_idx, intron_annot = intron_annot)

}

# Collect per-sample log(rMATS / STAR) junction count ratios for one junction
# chunk, over splice junctions where both rMATS and STAR report at least
# `min_reads` reads for the sample (low counts are too discrete to give a
# stable ratio). Both CPMs share the rMATS input read count denominator, so the
# CPM ratio equals the read count ratio. Returns data.table(sample_id, log_ratio).
star_scale_chunk_ratios <- function(chunk_cpm, sample_ids, star_fill, min_reads = 5L){

  set_cpm <- chunk_cpm[sample_id %chin% sample_ids & junction_count >= min_reads,
                       .(junction, sample_id, junction_count)]
  set_cpm[, intron_id := star_fill$jc_intron[junction]]
  set_cpm <- set_cpm[!is.na(intron_id)]

  star_chunk <- star_fill$star[.(unique(set_cpm$intron_id)), nomatch = 0L]
  set_cpm[star_chunk, on = .(intron_id, sample_id), star_count := i.star_count]

  set_cpm[!is.na(star_count) & star_count >= min_reads,
          .(sample_id, log_ratio = log(junction_count / star_count))]

}

# Per-sample factors that put STAR junction CPMs on the rMATS scale: the
# median rMATS / STAR count ratio over junctions both sources detect (with at
# least `min_reads` reads each) in that sample, as in DESeq2 median-of-ratios.
# STAR and rMATS count reads differently (e.g. rMATS read-length and
# soft-clipping filters), and the size of that difference varies by cohort and
# sample, so STAR-filled values are multiplied by these factors.
# Samples with fewer than `min_junctions` such junctions take the median factor
# of the samples that have enough (`star_scale_source` = "set median").
# Returns data.table(sample_id, star_scale, n_scale_junctions, star_scale_source).
estimate_star_scale_factors <- function(ratio_list, sample_ids, min_junctions = 1000L){

  ratios <- rbindlist(ratio_list)
  scale_df <- ratios[, .(star_scale = exp(median(log_ratio)),
                         n_scale_junctions = .N),
                     keyby = sample_id]
  scale_df <- scale_df[data.table(sample_id = sample_ids), on = "sample_id"]
  scale_df[is.na(n_scale_junctions), n_scale_junctions := 0L]
  scale_df[, star_scale_source := fifelse(n_scale_junctions >= min_junctions,
                                          "sample", "set median")]

  # samples too shallow for a stable estimate take the median factor of the
  # samples that have one
  if (all(scale_df$star_scale_source == "set median")) {
    stop(glue::glue("No sample has {min_junctions} or more junctions to estimate a ",
                    "STAR scale factor."))
  }
  low_ids <- scale_df[star_scale_source == "set median", sample_id]
  if (length(low_ids) > 0) {
    set_median <- median(scale_df[star_scale_source == "sample", star_scale])
    scale_df[star_scale_source == "set median", star_scale := set_median]
    warning(glue::glue("{length(low_ids)} sample(s) have fewer than {min_junctions} ",
                       "junctions to estimate a STAR scale factor and use the median ",
                       "factor ({signif(set_median, 3)}): ",
                       "{paste(low_ids, collapse = ', ')}"), call. = FALSE)
  }

  setkey(scale_df, sample_id)
  scale_df

}

# Fill one junction chunk's per-sample CPMs for one sample set. Splice
# junctions with at least one rMATS record among the set's samples are
# expanded to every set sample. Each value comes from rMATS when rMATS reported
# the junction for that sample (including a reported 0), otherwise from STAR
# unique reads scaled by the sample's STAR scale factor (`star_scale`, from
# `estimate_star_scale_factors()`), otherwise 0. Non-splice junctions keep
# their rMATS records.
# Returns list(cpm = filled per-sample CPM table with `cpm_source`,
#              grid = splice junction x sample table with both sources, for
#                     diagnostics).
fill_junction_cpm_from_star <- function(chunk_cpm, sample_ids, star_fill, read_cts,
                                        star_scale){

  set_cpm <- chunk_cpm[sample_id %chin% sample_ids]
  set_jcs <- unique(set_cpm$junction)
  splice_jcs <- set_jcs[!is.na(star_fill$jc_intron[set_jcs])]

  grid <- CJ(junction = splice_jcs, sample_id = sample_ids)
  grid[, intron_id := star_fill$jc_intron[junction]]
  grid[set_cpm, on = .(junction, sample_id), rmats_cpm := i.junction_cpm]

  star_chunk <- star_fill$star[.(unique(grid$intron_id)), nomatch = 0L]
  grid[star_chunk, on = .(intron_id, sample_id), star_count := i.star_count]
  grid[read_cts, on = "sample_id", used_read_count := i.used_read_count]
  grid[star_scale, on = "sample_id", star_scale := i.star_scale]
  grid[, star_cpm := fcoalesce(star_count, 0L) / used_read_count * 1000000 * star_scale]
  grid[, cpm_source := fifelse(!is.na(rmats_cpm), "rmats",
                               fifelse(!is.na(star_count) & star_count > 0L,
                                       "star", "star_zero"))]
  grid[, junction_cpm := fcoalesce(rmats_cpm, star_cpm)]

  nonsplice_cpm <- set_cpm[!junction %in% splice_jcs,
                           .(junction, sample_id, junction_cpm,
                             cpm_source = "rmats")]

  list(cpm = rbind(grid[, .(junction, sample_id, junction_cpm, cpm_source)],
                   nonsplice_cpm),
       grid = grid)

}

# Diagnostics comparing STAR and rMATS for one filled chunk (see
# `summarize_star_fill_diagnostics()` for the combined outputs):
# - junction: per junction, paired log2(CPM + 1) STAR - rMATS differences over
#   samples with an rMATS value, and STAR CPMs used to fill the other samples
# - sample: per sample, sums of the paired differences (combined across chunks)
# - source: cell counts by summary group and value source
star_fill_chunk_diagnostics <- function(grid, filled_cpm, groups){

  grid[, `:=`(has_rmats = !is.na(rmats_cpm),
              log2_rmats = log2(rmats_cpm + 1),
              log2_star = log2(star_cpm + 1))]
  grid[, `:=`(diff = log2_star - log2_rmats,
              rmats_pos = as.integer(rmats_cpm > 0),
              star_pos = as.integer(star_cpm > 0))]

  paired <- grid[has_rmats == TRUE]
  paired[, `:=`(rmats0_star_pos = as.integer(rmats_pos == 0L & star_pos == 1L),
                rmats_pos_star0 = as.integer(rmats_pos == 1L & star_pos == 0L),
                both_pos = as.integer(rmats_pos == 1L & star_pos == 1L),
                diff2 = diff^2)]
  # CPMs where both sources detect the junction, for a per-sample scale ratio
  paired[, `:=`(rmats_cpm_both = rmats_cpm * both_pos,
                star_cpm_both = star_cpm * both_pos)]

  jc_paired <- paired[, .(n_paired = .N,
                          n_rmats_pos = sum(rmats_pos),
                          n_star_pos = sum(star_pos),
                          n_rmats0_star_pos = sum(rmats0_star_pos),
                          n_rmats_pos_star0 = sum(rmats_pos_star0),
                          mean_log2_rmats = mean(log2_rmats),
                          mean_log2_star_paired = mean(log2_star),
                          mean_diff = mean(diff),
                          sd_diff = sd(diff)),
                      by = .(junction, intron_id)]

  filled <- grid[has_rmats == FALSE]
  jc_filled <- filled[, .(n_filled = .N,
                          n_filled_pos = sum(star_pos),
                          mean_log2_star_filled = mean(log2_star)),
                      by = junction]

  jc_diag <- merge(jc_paired, jc_filled, by = "junction", all = TRUE)

  sample_diag <- paired[, .(n_paired = .N,
                            sum_diff = sum(diff),
                            sum_diff2 = sum(diff2),
                            n_rmats0_star_pos = sum(rmats0_star_pos),
                            n_rmats_pos_star0 = sum(rmats_pos_star0),
                            n_both_pos = sum(both_pos),
                            sum_rmats_cpm_both = sum(rmats_cpm_both),
                            sum_star_cpm_both = sum(star_cpm_both)),
                        by = sample_id]

  source_diag <- filled_cpm[groups, on = "sample_id", nomatch = 0L,
                            allow.cartesian = TRUE][
                              , .N, by = .(summary_group, cpm_source)]

  grid[, c("has_rmats", "log2_rmats", "log2_star", "diff",
           "rmats_pos", "star_pos") := NULL]

  list(junction = jc_diag, sample = sample_diag, source = source_diag)

}

# Combine per-chunk STAR fill diagnostics into final tables.
summarize_star_fill_diagnostics <- function(diag_list, junction_levels, star_fill,
                                            star_scale = NULL){

  jc_diag <- rbindlist(lapply(diag_list, `[[`, "junction"), use.names = TRUE)
  # junctions with no paired samples have no intron_id from the paired table
  jc_diag[is.na(intron_id), intron_id := star_fill$jc_intron[junction]]
  jc_diag[star_fill$intron_annot, on = "intron_id", star_annotated := i.annotated]
  jc_diag[, junction := junction_levels[junction]]
  jc_diag[, intron_id := NULL]
  setcolorder(jc_diag, c("junction", "star_annotated"))

  sample_diag <- rbindlist(lapply(diag_list, `[[`, "sample"))[
    , lapply(.SD, sum), by = sample_id]
  sample_diag[, `:=`(mean_diff = sum_diff / n_paired,
                     sd_diff = sqrt((sum_diff2 - sum_diff^2 / n_paired) / (n_paired - 1)))]
  # scaled STAR / rMATS total CPM over junctions both sources detect in the sample
  sample_diag[, star_rmats_ratio_both := sum_star_cpm_both / sum_rmats_cpm_both]
  sample_diag[, c("sum_diff", "sum_diff2", "sum_rmats_cpm_both", "sum_star_cpm_both") := NULL]
  if (!is.null(star_scale)) {
    sample_diag[star_scale, on = "sample_id",
                `:=`(star_scale = i.star_scale, n_scale_junctions = i.n_scale_junctions,
                     star_scale_source = i.star_scale_source)]
  }

  source_diag <- rbindlist(lapply(diag_list, `[[`, "source"))[
    , .(n_cells = sum(N)), by = .(summary_group, cpm_source)]
  source_diag[, fraction := n_cells / sum(n_cells), by = summary_group]
  setorder(source_diag, summary_group, cpm_source)

  list(junction = jc_diag, sample = sample_diag, source = source_diag)

}

# Write STAR fill diagnostics for one sample set to
# `{out_dir}/{prefix}-star-fill-{junction,sample,source}-summary.*`
write_star_fill_diagnostics <- function(diag, prefix, out_dir){

  # nothing to write when the STAR CPM fill is off (CTRL_CPM_STAR_FILL=FALSE)
  if (is.null(diag)) return(invisible(NULL))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  arrow::write_parquet(diag$junction,
                       file.path(out_dir, glue::glue("{prefix}-star-fill-junction-summary.parquet")),
                       compression = "zstd")
  fwrite(diag$sample,
         file.path(out_dir, glue::glue("{prefix}-star-fill-sample-summary.tsv")),
         sep = "\t")
  fwrite(diag$source,
         file.path(out_dir, glue::glue("{prefix}-star-fill-source-summary.tsv")),
         sep = "\t")

}

# Generate junction CPM matrices for several sample sets from one merged
# long-form junction table containing all sets' samples. Junctions are
# processed in chunks to limit memory; within each chunk, duplicate records are
# collapsed and per-sample CPM is calculated once for all samples, then
# summarized separately for each sample set (each set's histology selects its
# samples). Every record for a given junction falls in the same chunk, so
# duplicate sample/junction records are still collapsed correctly.
# `sample_sets` is a named list; each element is a list with `hist`,
# `group_col`, and optionally `summary_fun` (default "mean") and `star_fill`
# (default FALSE). For sets with `star_fill = TRUE`, missing rMATS junction
# values are filled from `star_df` (see `fill_junction_cpm_from_star()`),
# after a first pass over all junctions estimates per-sample STAR scale factors,
# and STAR fill diagnostics are returned.
# Returns a named list (by sample set) of list(ct, sd, diag); `diag` is NULL
# for sets that are not STAR-filled.
summarize_junction_sets_in_chunks <- function(junction_df,
                                              read_cts,
                                              sample_sets,
                                              id_col = "Kids_First_Biospecimen_ID",
                                              junction_chunk_size = 1e5,
                                              star_df = NULL){

  junction_df <- as.data.table(junction_df)
  read_cts <- as.data.table(read_cts)[, .(sample_id, used_read_count)]

  # Recode junction strings as integers for sorting, grouping and joining:
  # radix-sorting and grouping millions of integers is far cheaper than doing
  # the same on character vectors. Levels are sorted lexicographically so the
  # integer order matches the string order, preserving output row order.
  if (is.factor(junction_df$junction)) {
    factor_levels <- levels(junction_df$junction)
    used <- tabulate(junction_df$junction, length(factor_levels)) > 0L
    junction_levels <- sort(factor_levels[used], method = "radix")
    level_codes <- chmatch(factor_levels, junction_levels)
    junction_df[, junction := level_codes[as.integer(junction)]]
  } else {
    junction_levels <- sort(unique(junction_df$junction), method = "radix")
    junction_df[, junction := chmatch(junction, junction_levels)]
  }
  setkey(junction_df, junction)

  is_star_set <- vapply(sample_sets, function(x) isTRUE(x$star_fill), logical(1))
  star_fill <- NULL
  set_sample_ids <- list()
  set_groups <- list()

  if (any(is_star_set)) {
    if (is.null(star_df)) stop("`star_df` is required for sample sets with `star_fill = TRUE`.")
    print("Indexing STAR junction counts...")
    star_fill <- prepare_star_fill(star_df, junction_levels)
    for (set in names(sample_sets)[is_star_set]) {
      groups <- as.data.table(sample_sets[[set]]$hist)[, c(id_col, sample_sets[[set]]$group_col), with = FALSE]
      setnames(groups, c("sample_id", "summary_group"))
      set_groups[[set]] <- groups
      set_sample_ids[[set]] <- unique(groups$sample_id)
      missing_reads <- setdiff(set_sample_ids[[set]], read_cts$sample_id)
      if (length(missing_reads) > 0) {
        stop(glue::glue("{length(missing_reads)} '{set}' sample(s) have no rMATS input read count."))
      }
    }
  }

  junction_ids <- seq_along(junction_levels)
  chunk_starts <- seq.int(1L, length(junction_ids), by = junction_chunk_size)
  chunk_junction_ids <- function(i) {
    junction_ids[chunk_starts[[i]]:min(chunk_starts[[i]] + junction_chunk_size - 1L,
                                       length(junction_ids))]
  }

  # First pass: per-sample STAR scale factors from all junctions, so every
  # chunk is filled with the same factors
  star_scale <- NULL
  if (any(is_star_set)) {
    print("Estimating per-sample STAR scale factors...")
    star_ids <- unique(unlist(set_sample_ids))
    ratio_list <- chunk_lapply(seq_along(chunk_starts), function(i) {
      chunk_df <- junction_df[.(chunk_junction_ids(i)), nomatch = 0L][sample_id %chin% star_ids]
      star_scale_chunk_ratios(compute_junction_cpm(chunk_df, read_cts),
                              sample_ids = star_ids, star_fill = star_fill)
    })
    star_scale <- estimate_star_scale_factors(ratio_list, star_ids)
    rm(ratio_list)
  }

  # Second pass: one list(ct, sd, diag) per chunk and sample set
  chunk_mats <- chunk_lapply(seq_along(chunk_starts), function(i) {

    chunk_cpm <- compute_junction_cpm(junction_df[.(chunk_junction_ids(i)), nomatch = 0L],
                                      read_cts)

    lapply(setNames(names(sample_sets), names(sample_sets)), function(set) {

      set_cpm <- chunk_cpm
      diag <- NULL
      if (is_star_set[[set]]) {
        filled <- fill_junction_cpm_from_star(chunk_cpm,
                                              sample_ids = set_sample_ids[[set]],
                                              star_fill = star_fill,
                                              read_cts = read_cts,
                                              star_scale = star_scale)
        set_cpm <- filled$cpm
        diag <- star_fill_chunk_diagnostics(filled$grid, filled$cpm, set_groups[[set]])
        rm(filled)
      }

      mats <- summarize_junction_cpm(set_cpm,
                                     hist = sample_sets[[set]]$hist,
                                     group_col = sample_sets[[set]]$group_col,
                                     id_col = id_col,
                                     summary_fun = if (is.null(sample_sets[[set]]$summary_fun)) "mean" else sample_sets[[set]]$summary_fun)
      list(ct = mats$ct, sd = mats$sd, diag = diag)

    })

  })

  # groups with no data in a chunk are absent from that chunk's matrix, so
  # fill missing columns with NA and restore a consistent column order
  bind_chunks <- function(mat_list) {
    mat <- rbindlist(mat_list, use.names = TRUE, fill = TRUE)
    # map integer junction codes back to their original strings
    mat[, junction := junction_levels[junction]]
    setcolorder(mat, c("junction", sort(setdiff(names(mat), "junction"), method = "radix")))
    mat
  }

  lapply(setNames(names(sample_sets), names(sample_sets)), function(set) {
    x <- lapply(chunk_mats, `[[`, set)
    list(ct = bind_chunks(lapply(x, `[[`, "ct")),
         sd = bind_chunks(lapply(x, `[[`, "sd")),
         diag = if (is_star_set[[set]]) summarize_star_fill_diagnostics(lapply(x, `[[`, "diag"), junction_levels,
                                                                        star_fill, star_scale) else NULL)
  })

}

# generate aggregated normalized junction cpm matrices
# (wrapper retained for compatibility; prefer `generate_junction_mats()`)
generate_norm_junction_mat <- function(junction_df,
                                       read_cts,
                                       hist,
                                       group_col = "gtex_subgroup",
                                       id_col = "Kids_First_Biospecimen_ID",
                                       aggregation_fun = mean){

  generate_junction_mats(junction_df, read_cts, hist, group_col, id_col,
                         summary_fun = aggregation_fun)$ct

}

# generate junction cpm SD matrices
# (wrapper retained for compatibility; prefer `generate_junction_mats()`)
generate_junction_sd_mat <- function(junction_df,
                                     read_cts,
                                     hist,
                                     group_col = "gtex_subgroup",
                                     id_col = "Kids_First_Biospecimen_ID"){

  generate_junction_mats(junction_df, read_cts, hist, group_col, id_col)$sd

}

# Splice event IDs from a table of unique events (event coordinate columns
# already integer): "chr:<alt exon>_<exon>_<exon>_strand".
make_splice_ids <- function(events, event_type){

  with(events, switch(
    event_type,
    "SE" = paste0(chr, ":", exonStart_0base, "-", exonEnd, "_",
                  upstreamES, "-", upstreamEE, "_",
                  downstreamES, "-", downstreamEE, "_", strand),
    "RI" = paste0(chr, ":", riExonStart_0base, "-", riExonEnd, "_",
                  upstreamES, "-", upstreamEE, "_",
                  downstreamES, "-", downstreamEE, "_", strand),
    "A3SS" = ,
    "A5SS" = paste0(chr, ":", longExonStart_0base, "-", longExonEnd, "_",
                    shortES, "-", shortEE, "_",
                    flankingES, "-", flankingEE, "_", strand)
  ))

}

# Build a long-form PSI table (sample_id, splice_id, psi) from rMATS results.
# splice_id strings are built once per unique event and joined back onto the
# sample rows, rather than pasted for every sample x event row.
# Build once per event type and reuse for every grouping via `summarize_psi()`.
create_psi_df <- function(df, event_type, event_idx = rmats_event_index(df, event_type)){
  
  df <- as.data.table(df)
  
  key_cols <- c("chr", "strand", rmats_event_coord_cols[[event_type]])
  
  # Build splice IDs only on the unique events and index them back onto the
  # sample rows (avoids a costly join on all key columns).
  first_row <- !duplicated(event_idx)
  events <- df[first_row, key_cols, with = FALSE]
  events_pos <- event_idx[first_row]

  # cast coordinates to integer before pasting, so splice IDs can never pick up
  # scientific notation (see the note in load_rmats)
  coord_cols <- setdiff(key_cols, c("chr", "strand"))
  events[, (coord_cols) := lapply(.SD, as.integer), .SDcols = coord_cols]
  
  events[, splice_id := make_splice_ids(events, event_type)]
  
  # index splice IDs back onto sample rows
  splice_id_map <- character(max(event_idx, 0L))
  splice_id_map[events_pos] <- events$splice_id

  psi_df <- data.table(sample_id = df$sample_id,
                       splice_id = splice_id_map[event_idx],
                       psi = df$IncLevel1)
  
  return(psi_df)
  
}

# Summarize a long-form PSI table (from `create_psi_df()`) by group into a
# wide matrix of mean/median PSI (or number of non-missing PSI values)
summarize_psi <- function(psi_df,
                          hist,
                          id_col,
                          group_col,
                          summary_fun = "mean",
                          return_n_nonmissing = FALSE){

  summary_fun <- match_summary_fun(summary_fun)

  groups <- as.data.table(hist)[, c(id_col, group_col), with = FALSE]
  setnames(groups, c("sample_id", "summary_group"))

  psi_df <- psi_df[groups, on = "sample_id", nomatch = 0L, allow.cartesian = TRUE]

  # summary functions are called by name so data.table uses GForce
  if (return_n_nonmissing) {
    psi_df[, nonmissing := !is.na(psi)]
    agg_psi_df <- psi_df[, .(value = sum(nonmissing)), by = .(summary_group, splice_id)]
  } else if (summary_fun == "median") {
    agg_psi_df <- psi_df[, .(value = median(psi, na.rm = TRUE)), by = .(summary_group, splice_id)]
  } else {
    agg_psi_df <- psi_df[, .(value = mean(psi, na.rm = TRUE)), by = .(summary_group, splice_id)]
  }

  dcast(agg_psi_df, splice_id ~ summary_group, value.var = "value")

}

# create PSI matrix (splice event ids x groups)
# (wrapper retained for compatibility)
create_psi_matrix <- function(df,
                              event_type,
                              hist,
                              id_col,
                              group_col,
                              aggregation_fun = mean,
                              return_n_nonmissing = FALSE){

  summarize_psi(create_psi_df(df, event_type), hist, id_col, group_col,
                summary_fun = aggregation_fun,
                return_n_nonmissing = return_n_nonmissing)

}

# ---- STAR PSI fill ---------------------------------------------------------
#
# rMATS reports an event's PSI (IncLevel1) for a sample only when it reports
# the event for that sample and the event has reads, so control PSI matrices
# are summaries over a variable subset of each group's samples. These
# functions calculate PSI from STAR SJ.out.tab unique junction reads for
# sample x event cells without an rMATS PSI, as a junction-count PSI in which
# every junction has the same effective length:
#   SE:        PSI = ((inc1 + inc2) / 2) / ((inc1 + inc2) / 2 + skip)
#   A3SS/A5SS: PSI = long / (long + short)
# rMATS IncFormLen/SkipFormLen are not used: for A3SS/A5SS, rMATS IJC also
# counts unspliced reads across the short exon's splice site, which STAR
# junction files do not contain. A STAR PSI is used only when the event's
# junctions have at least `min_reads` STAR reads (inclusion + skipping) in
# the sample. Both kinds of missing cell are filled: samples with no rMATS
# record for the event, and samples where rMATS reported the event without a
# PSI (no reads counted). The two are kept apart in the diagnostics
# ("star" and "star (rMATS record, no PSI)").
# Retained-intron events are not filled (their inclusion reads are exon-intron
# boundary reads, absent from STAR junction files).

star_psi_event_types <- c("SE", "A3SS", "A5SS")

# Unique events (with at least one record among `sample_ids`) and per-sample
# rMATS values of a `load_rmats()` table (1-based starts). Returns
# list(events = data.table(event, splice_id, inc1_jc, inc2_jc, skip_jc,
#                          alt_len, n_inc_jc),
#      rows = data.table(event, sample_id, psi, inc_ct, skip_ct)),
# with junction IDs in the "chr:a-b_c-d" form used by the junction matrices
# (upstream exon first by genomic position).
star_psi_inputs <- function(df, event_type, sample_ids,
                            event_idx = rmats_event_index(df, event_type)){

  if (!event_type %in% star_psi_event_types) {
    stop("STAR PSI is only calculated for SE, A3SS and A5SS events.")
  }
  df <- as.data.table(df)
  key_cols <- c("chr", "strand", rmats_event_coord_cols[[event_type]])
  coord_cols <- rmats_event_coord_cols[[event_type]]
  count_cols <- rmats_count_cols[[event_type]]

  in_set <- df$sample_id %chin% sample_ids
  keep <- unique(event_idx[in_set])
  first_row <- !duplicated(event_idx) & event_idx %in% keep
  events <- df[first_row, key_cols, with = FALSE]
  events[, (coord_cols) := lapply(.SD, as.integer), .SDcols = coord_cols]
  events[, event := event_idx[first_row]]
  events[, splice_id := make_splice_ids(events, event_type)]

  if (event_type == "SE") {
    events[, `:=`(
      inc1_jc = paste0(chr, ":", upstreamES, "-", upstreamEE, "_", exonStart_0base, "-", exonEnd),
      inc2_jc = paste0(chr, ":", exonStart_0base, "-", exonEnd, "_", downstreamES, "-", downstreamEE),
      skip_jc = paste0(chr, ":", upstreamES, "-", upstreamEE, "_", downstreamES, "-", downstreamEE),
      alt_len = exonEnd - exonStart_0base + 1L,
      n_inc_jc = 2L
    )]
  } else {
    flank <- paste0(events$flankingES, "-", events$flankingEE)
    long <- paste0(events$longExonStart_0base, "-", events$longExonEnd)
    short <- paste0(events$shortES, "-", events$shortEE)
    flank_first <- events$flankingEE < events$longExonStart_0base
    events[, `:=`(
      inc1_jc = fifelse(flank_first, paste0(chr, ":", flank, "_", long),
                        paste0(chr, ":", long, "_", flank)),
      inc2_jc = NA_character_,
      skip_jc = fifelse(flank_first, paste0(chr, ":", flank, "_", short),
                        paste0(chr, ":", short, "_", flank)),
      alt_len = (longExonEnd - longExonStart_0base) - (shortEE - shortES),
      n_inc_jc = 1L
    )]
  }
  events <- events[, .(event, splice_id, inc1_jc, inc2_jc, skip_jc, alt_len, n_inc_jc)]
  setkey(events, event)

  inc_ct <- df[[count_cols[1]]][in_set]
  if (event_type == "SE") inc_ct <- inc_ct + df[[count_cols[2]]][in_set]
  rows <- data.table(event = event_idx[in_set],
                     sample_id = df$sample_id[in_set],
                     psi = as.numeric(df$IncLevel1[in_set]),
                     inc_ct = inc_ct,
                     skip_ct = df[[count_cols[length(count_cols)]]][in_set])
  setkey(rows, event)

  list(events = events, rows = rows)

}

# Event x sample table for a subset of events (`event_ids`, codes from
# `star_psi_inputs()`) and every sample in `sample_ids`, with rMATS PSI
# (mean IncLevel1 over the sample's records; NA when rMATS has no record or
# no PSI), rMATS per-junction counts, STAR junction reads and STAR PSI.
# `star_fill` is `prepare_star_fill(star_df, junction_levels)`, where
# `junction_levels` holds every junction ID in `inputs$events`.
star_psi_grid <- function(inputs, event_ids, sample_ids, star_fill, junction_levels){

  ev <- inputs$events[.(event_ids)]
  grid <- CJ(event = ev$event, sample_id = sample_ids)

  r <- inputs$rows[.(event_ids), nomatch = 0L][
    , .(rmats_psi = mean(psi, na.rm = TRUE), rm_inc = max(inc_ct),
        rm_skip = max(skip_ct)), by = .(event, sample_id)]
  r[is.nan(rmats_psi), rmats_psi := NA_real_]
  grid[r, on = .(event, sample_id),
       `:=`(has_record = TRUE, rmats_psi = i.rmats_psi, rm_inc = i.rm_inc, rm_skip = i.rm_skip)]
  grid[is.na(has_record), has_record := FALSE]

  # intron codes of the event's junctions (NA for a junction that is not a
  # splice junction or an absent second inclusion junction)
  intron_of <- function(jc) star_fill$jc_intron[chmatch(jc, junction_levels)]
  ev[, `:=`(i1 = intron_of(inc1_jc), i2 = intron_of(inc2_jc), isk = intron_of(skip_jc))]
  grid[ev, on = "event", `:=`(splice_id = i.splice_id, alt_len = i.alt_len,
                              n_inc_jc = i.n_inc_jc, i1 = i.i1, i2 = i.i2, isk = i.isk)]

  star_chunk <- star_fill$star[.(unique(c(ev$i1, ev$i2, ev$isk))), nomatch = 0L]
  for (x in c("i1", "i2", "isk")) {
    col <- paste0("star_", x)
    set(grid, j = col, value = 0L)
    grid[star_chunk, on = setNames(c("intron_id", "sample_id"), c(x, "sample_id")),
         (col) := i.star_count]
  }
  # STAR PSI needs every junction of the event to be a splice junction
  ok <- grid[, !is.na(i1) & !is.na(isk) & (n_inc_jc == 1L | !is.na(i2))]
  grid[, star_inc := star_i1 + star_i2]
  grid[, star_reads := fifelse(ok, star_inc + star_isk, NA_integer_)]
  grid[, star_psi := fifelse(ok & star_reads > 0L,
                             (star_inc / n_inc_jc) / (star_inc / n_inc_jc + star_isk),
                             NA_real_)]
  grid[, c("i1", "i2", "isk", "star_i1", "star_i2") := NULL]
  setnames(grid, "star_isk", "star_skip")
  grid

}

# STAR PSI fill rows and diagnostics for one event type of one cohort. For
# each event with an rMATS record among `sample_ids`, every sample without an
# rMATS PSI (no record, or a record without reads) whose STAR reads for the
# event are >= `min_reads` gets a STAR PSI.
# Returns list(fill = data.table(sample_id, splice_id, psi) to append to the
#              `create_psi_df()` table before `summarize_psi()`,
#              event = per-event diagnostics, sample = per-sample cell sources).
fill_psi_from_star <- function(df, event_type, sample_ids, star_df, min_reads = 8L,
                               event_chunk_size = 5e4L,
                               event_idx = rmats_event_index(df, event_type)){

  inputs <- star_psi_inputs(df, event_type, sample_ids, event_idx)
  junction_levels <- unique(na.omit(c(inputs$events$inc1_jc, inputs$events$inc2_jc,
                                      inputs$events$skip_jc)))
  star_fill <- prepare_star_fill(star_df[sample_id %chin% sample_ids], junction_levels)

  event_ids <- inputs$events$event
  starts <- seq.int(1L, length(event_ids), by = event_chunk_size)
  out <- chunk_lapply(starts, function(s) {
    g <- star_psi_grid(inputs, event_ids[s:min(s + event_chunk_size - 1L, length(event_ids))],
                       sample_ids, star_fill, junction_levels)
    star_ok <- g[, !is.na(star_reads) & star_reads >= min_reads]
    g[, source := fcase(!is.na(rmats_psi), "rmats",
                        has_record & star_ok, "star (rMATS record, no PSI)",
                        has_record, "missing (rMATS record, no PSI)",
                        star_ok, "star",
                        default = "missing (no rMATS record)")]
    g[, star_filled := source %chin% c("star", "star (rMATS record, no PSI)")]
    g[, paired := !is.na(rmats_psi) & !is.na(star_reads) & star_reads >= min_reads]
    g[, d := star_psi - rmats_psi]
    list(fill = g[star_filled == TRUE, .(sample_id, splice_id, psi = star_psi)],
         event = g[, .(n_rmats_psi = sum(!is.na(rmats_psi)),
                       n_rmats_record_na = sum(has_record & is.na(rmats_psi)),
                       n_no_record = sum(!has_record),
                       n_star_filled = sum(star_filled),
                       n_star_filled_record_na = sum(source == "star (rMATS record, no PSI)"),
                       n_paired = sum(paired),
                       mean_rmats_psi = mean(rmats_psi, na.rm = TRUE),
                       mean_diff = mean(d[paired]),
                       sd_diff = sd(d[paired]),
                       median_star_reads_filled = as.numeric(median(star_reads[star_filled]))),
                   by = .(splice_id, alt_len)],
         sample = g[, .N, by = .(sample_id, source)])
  })

  event_diag <- rbindlist(lapply(out, `[[`, "event"))
  event_diag[is.nan(mean_rmats_psi), mean_rmats_psi := NA_real_]
  event_diag[is.nan(mean_diff), mean_diff := NA_real_]
  event_diag[, event_type := event_type]
  setcolorder(event_diag, c("splice_id", "event_type"))

  list(fill = rbindlist(lapply(out, `[[`, "fill")),
       event = event_diag,
       sample = rbindlist(lapply(out, `[[`, "sample"))[
         , .(n_cells = sum(N)), by = .(sample_id, source)][, event_type := event_type][])

}

# Write STAR PSI fill diagnostics (lists of per-event-type `fill_psi_from_star()`
# results) to `{out_dir}/{prefix}-star-psi-fill-{event,sample}-summary.*`
write_star_psi_fill_diagnostics <- function(fill_list, prefix, out_dir){

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  arrow::write_parquet(rbindlist(lapply(fill_list, `[[`, "event")),
                       file.path(out_dir, glue::glue("{prefix}-star-psi-fill-event-summary.parquet")),
                       compression = "zstd")
  fwrite(rbindlist(lapply(fill_list, `[[`, "sample")),
         file.path(out_dir, glue::glue("{prefix}-star-psi-fill-sample-summary.tsv")),
         sep = "\t")

}

# STAR PSI fill settings, from environment variables:
#   CTRL_PSI_STAR_FILL=FALSE       turns off the fill of PSI cells without an
#                                  rMATS PSI (default TRUE)
#   CTRL_PSI_STAR_MIN_READS=<int>  minimum STAR event reads for a filled PSI (default 8)
psi_star_fill_settings <- function(results_dir){

  list(on = isTRUE(as.logical(Sys.getenv("CTRL_PSI_STAR_FILL", unset = "TRUE"))),
       min_reads = as.integer(Sys.getenv("CTRL_PSI_STAR_MIN_READS", unset = "8")),
       diag_dir = file.path(results_dir, "star-psi-fill-diagnostics"))

}

# Append STAR-filled PSIs for `sample_ids` to a `create_psi_df()` table.
# Returns list(psi_df, diag); RI events (and a disabled fill) return the table
# unchanged with diag = NULL.
add_star_psi_fill <- function(psi_df, rmats_df, event_type, sample_ids, star_df, settings,
                              event_idx = rmats_event_index(rmats_df, event_type)){

  if (!settings$on || !event_type %in% star_psi_event_types) {
    return(list(psi_df = psi_df, diag = NULL))
  }
  print(glue::glue("Filling {event_type} PSI from STAR (>= {settings$min_reads} reads)..."))
  res <- fill_psi_from_star(rmats_df, event_type, sample_ids, star_df,
                            min_reads = settings$min_reads, event_idx = event_idx)
  print(glue::glue("  {nrow(res$fill)} sample x event PSIs filled from STAR"))
  list(psi_df = rbind(psi_df, res$fill), diag = res[c("event", "sample")])

}

# ---- Switches (defaults give the standard run) -----------------------------
#
# STAR fill of missing control junction CPMs (in the sample sets that request
# it): CTRL_CPM_STAR_FILL=FALSE turns it off (default TRUE).
cpm_star_fill_on <- function(){
  isTRUE(as.logical(Sys.getenv("CTRL_CPM_STAR_FILL", unset = "TRUE")))
}

# Junction-only A3SS/A5SS PSI (default; CTRL_PSI_JUNCTION_ONLY=FALSE turns it
# off): replaces rMATS IncLevel1 of A3SS/A5SS records with long / (long + short) from the rMATS
# junction counts (NA when both are 0), so that control PSIs use the same
# definition as the STAR PSI fill. rMATS IJC also counts unspliced reads
# across the short exon's splice site, which this definition leaves out.
# Applied to a `load_rmats()` table after its cache file is written; SE and
# RI records are returned unchanged.
psi_junction_only_on <- function(){
  isTRUE(as.logical(Sys.getenv("CTRL_PSI_JUNCTION_ONLY", unset = "TRUE")))
}

apply_psi_definition <- function(df, event_type){
  if (!psi_junction_only_on() || !event_type %in% c("A3SS", "A5SS")) return(df)
  print(glue::glue("Using junction-only {event_type} PSI (long / (long + short))..."))
  tot <- df$long_to_flanking_count + df$short_to_flanking_count
  df[, IncLevel1 := fifelse(tot > 0, long_to_flanking_count / tot, NA_real_)]
  df
}
