#!/bin/bash

set -euo pipefail

# set results dir
# TEJ_RESULTS_DIR redirects inputs and outputs (e.g. for a test run)
output_dir="${TEJ_RESULTS_DIR:-results}"

# GENCODE annotation used to define protein-coding CDS
gtf_file="../../data/reference/gencode.v50.primary_assembly.annotation.gtf.gz"

# set file names
# input: 6-column BED of junction spans, one row per junction (chr, start,
# end, junction, junction_preference, strand). [start, end) runs from the last
# upstream exon base to the first downstream exon base; retained-intron (RI)
# junctions are the single exon base at the retained-intron boundary.
input_filename="$output_dir/tumor-enriched-oncofetal-splice-junctions.bed"

# output files
output_cds_filename="$output_dir/tumor-enriched-oncofetal-splice-junctions-cds.bed"
output_cds_ec_filename="$output_dir/tumor-enriched-oncofetal-splice-junctions.unipLocExtra.bed"
output_cds_tmem_filename="$output_dir/tumor-enriched-oncofetal-splice-junctions.unipLocTransMemb.bed"
output_cds_cyto_filename="$output_dir/tumor-enriched-oncofetal-splice-junctions.unipLocCytopl.bed"
output_target_list_filename="$output_dir/tumor-enriched-oncofetal-splice-junctions-domain-anno.uniq.tsv"

tmp_dir=$(mktemp -d)
trap 'rm -rf "$tmp_dir"' EXIT

## Restrict junctions to coding regions
# Stranded BED of CDS features from protein-coding transcripts. Match the
# feature type column exactly so that genes named CDS* are not picked up.
zcat "$gtf_file" | awk -F'\t' 'BEGIN { OFS = "\t" }
  $3 == "CDS" && $9 ~ /transcript_type "protein_coding"/ { print $1, $4 - 1, $5, ".", ".", $7 }' \
  > "$tmp_dir/cds.bed"

# The splice-site exon bases of each junction: the last base of the upstream
# exon [start, start + 1) and the first base of the downstream exon
# [end - 1, end). For an RI junction both are the same base.
awk 'BEGIN { OFS = "\t" } {
  print $1, $2, $2 + 1, $4, $5, $6
  print $1, $3 - 1, $3, $4, $5, $6
}' "$input_filename" > "$tmp_dir/splice-site-bases.bed"

# A junction is in a coding region when either splice-site exon base lies in
# CDS on the same strand.
bedtools intersect -u -s -a "$tmp_dir/splice-site-bases.bed" -b "$tmp_dir/cds.bed" |
  cut -f 4 | sort -u > "$tmp_dir/cds-junctions.txt"

awk 'BEGIN { FS = OFS = "\t" } NR == FNR { keep[$1] = 1; next } ($4 in keep)' \
  "$tmp_dir/cds-junctions.txt" "$input_filename" | sort -u > "$output_cds_filename"

## Run bedtools intersect against extracellular, transmembrane, and
## intracellular/cytosolic domains to get domain coordinates.
# Normal junctions are queried with their intron [start + 1, end - 1); RI
# junctions with their single boundary exon base.
awk 'BEGIN { OFS = "\t" } $3 - $2 > 2 { print $1, $2 + 1, $3 - 1, $4, $5, $6 }' \
  "$output_cds_filename" > "$tmp_dir/cds-introns.bed"
awk '$3 - $2 == 1' "$output_cds_filename" > "$tmp_dir/cds-ri-bases.bed"

# With -wa -wb, columns 1-6 are the query and columns 7-9 the domain
# (chr, start, end). The overlap start/end are appended. With drop_within=1,
# domains lying completely within the query (the intron) are dropped.
append_overlap() {
  awk -v drop_within="$1" 'BEGIN { OFS = "\t" } {
    a_start = $2; a_end = $3; b_start = $8; b_end = $9
    if (drop_within && b_start >= a_start && b_end <= a_end) next
    overlap_start = (a_start > b_start) ? a_start : b_start
    overlap_end = (a_end < b_end) ? a_end : b_end
    print $0, overlap_start, overlap_end
  }'
}

annotate_domains() {
  {
    # Normal junctions: domains crossing an intron boundary or spanning it.
    bedtools intersect -a "$tmp_dir/cds-introns.bed" -b "$1" -wa -wb |
      append_overlap 1
    # RI junctions: any domain covering the boundary exon base.
    bedtools intersect -a "$tmp_dir/cds-ri-bases.bed" -b "$1" -wa -wb |
      append_overlap 0
  } > "$2"
}

annotate_domains ../../data/reference/unipLocExtra.hg38.col.txt "$output_cds_ec_filename"
annotate_domains ../../data/reference/unipLocTransMemb.hg38.col.txt "$output_cds_tmem_filename"
annotate_domains ../../data/reference/unipLocCytopl.hg38.col.txt "$output_cds_cyto_filename"

## Extract overlapping junctions for each domain type
printf "junction\tjunction_preference\tdomain_type\tdomain_start\tdomain_end\toverlap_start\toverlap_end\n" > "$output_target_list_filename"
for pair in "$output_cds_ec_filename:EC" "$output_cds_tmem_filename:TM" "$output_cds_cyto_filename:IC"; do
  awk -v type="${pair##*:}" 'BEGIN { OFS = "\t" } { print $4, $5, type, $8, $9, $10, $11 }' "${pair%:*}" |
    sort -u >> "$output_target_list_filename"
done
