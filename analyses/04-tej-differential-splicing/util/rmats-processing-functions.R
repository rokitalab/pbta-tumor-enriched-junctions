# Functions for extracting TEJ-associated splice events from PBTA rMATS tables
#
# Strategy (for speed and memory):
# 1. Build a key of unique splice event coordinates (much smaller than the
#    per-sample rMATS table) and define splice IDs and junction strings on it
# 2. Reshape the key to one row per event-junction, and keep only junctions
#    present in the TEJ table
# 3. Join the per-sample rMATS rows to that reduced key on the raw integer
#    coordinates, then inner-join to the sample-junction TEJ pairs

# rMATS coordinate columns that uniquely define a splice event, by event type
event_coord_cols <- list(
  SE = c("chr", "exonStart_0base", "exonEnd",
         "upstreamES", "upstreamEE", "downstreamES", "downstreamEE", "strand"),
  RI = c("chr", "riExonStart_0base", "riExonEnd",
         "upstreamES", "upstreamEE", "downstreamES", "downstreamEE", "strand"),
  A3SS = c("chr", "longExonStart_0base", "longExonEnd",
           "shortES", "shortEE", "flankingES", "flankingEE", "strand"),
  A5SS = c("chr", "longExonStart_0base", "longExonEnd",
           "shortES", "shortEE", "flankingES", "flankingEE", "strand")
)

# coordinate column used to order events (rather than by sample ID)
event_order_col <- c(SE = "upstreamES", RI = "upstreamES",
                     A3SS = "flankingES", A5SS = "flankingES")


# Define splice IDs and junction coordinates for unique splice events
#
# event_key: data.table of unique rMATS event coordinates (0-based starts, as in rMATS output)
# event_type: one of "SE", "RI", "A3SS", "A5SS"
#
# returns a long data.table with one row per event-junction, containing the
# coordinate columns plus splice_id, junction, type, and slot (the junction's
# position within the event, used to order output rows)
define_event_junctions <- function(event_key, event_type) {

  ek <- copy(event_key)

  # junction definitions; each element is list(type, junction vector)
  if (event_type == "SE") {

    # convert starts to one-based
    # as.integer()/1L keep these integer: a double coordinate can render in
    # scientific notation when pasted (e.g. 185000000 -> "1.85e+08")
    ek[, `:=`(es = as.integer(exonStart_0base) + 1L,
              ues = as.integer(upstreamES) + 1L,
              des = as.integer(downstreamES) + 1L)]

    ek[, splice_id := paste0(chr, ":", es, "-", exonEnd, "_",
                             ues, "-", upstreamEE, "_",
                             des, "-", downstreamEE, "_", strand)]

    slots <- list(
      list(type = "exon inclusion",
           junction = ek[, paste0(chr, ":", ues, "-", upstreamEE, "_", es, "-", exonEnd)]),
      list(type = "exon inclusion",
           junction = ek[, paste0(chr, ":", es, "-", exonEnd, "_", des, "-", downstreamEE)]),
      list(type = "exon skipping",
           junction = ek[, paste0(chr, ":", ues, "-", upstreamEE, "_", des, "-", downstreamEE)])
    )

  } else if (event_type == "RI") {

    # convert flanking exon starts to one-based
    # as.integer()/1L keep these integer: a double coordinate can render in
    # scientific notation when pasted (e.g. 185000000 -> "1.85e+08")
    ek[, `:=`(ues = as.integer(upstreamES) + 1L,
              des = as.integer(downstreamES) + 1L)]

    ek[, splice_id := paste0(chr, ":", riExonStart_0base, "-", riExonEnd, "_",
                             ues, "-", upstreamEE, "_",
                             des, "-", downstreamEE, "_", strand)]

    slots <- list(
      list(type = "intron retention",
           junction = ek[, paste0(chr, ":", ues, "-", upstreamEE, "_", upstreamEE, "-", des)]),
      list(type = "intron retention",
           junction = ek[, paste0(chr, ":", upstreamEE, "-", des, "_", des, "-", downstreamEE)]),
      list(type = "intron exclusion",
           junction = ek[, paste0(chr, ":", ues, "-", upstreamEE, "_", des, "-", downstreamEE)])
    )

  } else if (event_type %in% c("A3SS", "A5SS")) {

    # convert starts to one-based
    # as.integer()/1L keep these integer: a double coordinate can render in
    # scientific notation when pasted (e.g. 185000000 -> "1.85e+08")
    ek[, `:=`(les = as.integer(longExonStart_0base) + 1L,
              ses = as.integer(shortES) + 1L,
              fes = as.integer(flankingES) + 1L)]

    ek[, splice_id := paste0(chr, ":", les, "-", longExonEnd, "_",
                             ses, "-", shortEE, "_",
                             fes, "-", flankingEE, "_", strand)]

    # flanking exon is downstream of the long/short exon for A3SS on "-" and
    # A5SS on "+", and upstream otherwise
    flank_last <- if (event_type == "A3SS") "-" else "+"
    flank_first <- if (event_type == "A3SS") "+" else "-"

    slots <- list(
      list(type = paste0(event_type, "+"),
           junction = ek[, fcase(strand == flank_last,
                                 paste0(chr, ":", les, "-", longExonEnd, "_", fes, "-", flankingEE),
                                 strand == flank_first,
                                 paste0(chr, ":", fes, "-", flankingEE, "_", les, "-", longExonEnd))]),
      list(type = paste0(event_type, "-"),
           junction = ek[, fcase(strand == flank_last,
                                 paste0(chr, ":", ses, "-", shortEE, "_", fes, "-", flankingEE),
                                 strand == flank_first,
                                 paste0(chr, ":", fes, "-", flankingEE, "_", ses, "-", shortEE))])
    )

  } else {
    stop(glue::glue("Unsupported event type: {event_type}"))
  }

  coord_cols <- event_coord_cols[[event_type]]

  # one row per event-junction
  rbindlist(lapply(seq_along(slots), function(i) {
    ek[, c(.SD, list(splice_id = splice_id,
                     junction = slots[[i]]$junction,
                     type = slots[[i]]$type,
                     slot = i)),
       .SDcols = coord_cols]
  }))

}


# Extract splice events that use a TEJ in the same sample
#
# rmats: data.table of merged per-sample rMATS output for one event type, with
#   sample IDs already stripped of their suffix (cohort-filtered parquet files
#   from 02-pbta-junction-processing)
# event_type: one of "SE", "RI", "A3SS", "A5SS"
# tej_df: data.table with sample_id, junction, and gene_symbol columns
# chunk_size: rows per block used to order output (matches the row order
#   produced by the previous chunked implementation)
#
# returns data.table with sample_id, strand, junction, type, splice_id, psi,
# splicing_case
get_tej_splice_events <- function(rmats, event_type, tej_df, chunk_size = 1e7) {

  coord_cols <- event_coord_cols[[event_type]]
  order_col <- event_order_col[[event_type]]

  # filter for genes in TEJ df, rm events with NA PSI, and keep needed columns
  rm_dt <- rmats[geneSymbol %in% tej_df$gene_symbol & !is.na(IncLevel1),
                 c("sample_id", coord_cols, "IncLevel1"), with = FALSE]

  # order events by coordinates rather than sample IDs (stable sort), and
  # record row position and block for output ordering
  setorderv(rm_dt, order_col, na.last = TRUE)
  rm_dt[, `:=`(row_idx = .I,
               chunk = (.I - 1L) %/% as.integer(chunk_size))]

  # define junctions for unique events and keep only those that are TEJs
  event_jc <- define_event_junctions(unique(rm_dt[, ..coord_cols]),
                                     event_type)
  event_jc <- event_jc[junction %chin% unique(tej_df$junction)]

  # join sample-level rMATS rows to TEJ-associated events
  event_df <- rm_dt[event_jc, on = coord_cols, nomatch = NULL,
                    allow.cartesian = TRUE,
                    list(sample_id, strand = x.strand,
                         junction = i.junction, type = i.type,
                         splice_id = i.splice_id, psi = IncLevel1,
                         chunk, slot = i.slot, row_idx)]

  # retain events for which the TEJ was identified in the same sample
  tej_keys <- unique(tej_df[, .(sample_id, junction)])
  event_df <- event_df[tej_keys, on = c("sample_id", "junction"),
                       nomatch = NULL]

  # order rows and remove helper columns
  setorder(event_df, chunk, slot, row_idx)
  event_df[, c("chunk", "slot", "row_idx") := NULL]
  event_df[, splicing_case := event_type]

  return(event_df[])

}
