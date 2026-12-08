#!/bin/bash

set -euo pipefail

# set results dir
output_dir="results"

# GENCODE annotation used to define protein-coding CDS
gtf_file="../../data/gencode.v50.primary_assembly.annotation.gtf.gz"

# set file names
# input: 6-column BED of junction introns (chr, 0-based intron start,
# intron end, junction, junction_preference, strand)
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

# The two splice-site exon bases of each junction: the last base of the
# upstream exon [start - 1, start) and the first base of the downstream exon
# [end, end + 1).
awk 'BEGIN { OFS = "\t" } {
  print $1, $2 - 1, $2, $4, $5, $6
  print $1, $3, $3 + 1, $4, $5, $6
}' "$input_filename" > "$tmp_dir/splice-site-bases.bed"

# A junction is in a coding region when either splice-site exon base lies in
# CDS on the same strand.
bedtools intersect -u -s -a "$tmp_dir/splice-site-bases.bed" -b "$tmp_dir/cds.bed" |
  cut -f 4 | sort -u > "$tmp_dir/cds-junctions.txt"

awk 'BEGIN { FS = OFS = "\t" } NR == FNR { keep[$1] = 1; next } ($4 in keep)' \
  "$tmp_dir/cds-junctions.txt" "$input_filename" | sort -u > "$output_cds_filename"

## Run bedtools intersect against extracellular, transmembrane, and
## intracellular/cytosolic domains to get domain coordinates.
# With -wa -wb, columns 1-6 are the junction and columns 7-9 the domain
# (chr, start, end). Overlaps where the domain lies completely within the
# junction intron are dropped, and the overlap start/end are appended.
annotate_domains() {
  bedtools intersect -a "$output_cds_filename" -b "$1" -wa -wb |
  awk 'BEGIN { OFS = "\t" } {
    a_start = $2; a_end = $3; b_start = $8; b_end = $9
    if (b_start >= a_start && b_end <= a_end) next
    overlap_start = (a_start > b_start) ? a_start : b_start
    overlap_end = (a_end < b_end) ? a_end : b_end
    print $0, overlap_start, overlap_end
  }' > "$2"
}

annotate_domains ../../data/unipLocExtra.hg38.col.txt "$output_cds_ec_filename"
annotate_domains ../../data/unipLocTransMemb.hg38.col.txt "$output_cds_tmem_filename"
annotate_domains ../../data/unipLocCytopl.hg38.col.txt "$output_cds_cyto_filename"

## Extract overlapping junctions for each domain type
printf "junction\tjunction_preference\tdomain_type\tdomain_start\tdomain_end\toverlap_start\toverlap_end\n" > "$output_target_list_filename"
for pair in "$output_cds_ec_filename:EC" "$output_cds_tmem_filename:TM" "$output_cds_cyto_filename:IC"; do
  awk -v type="${pair##*:}" 'BEGIN { OFS = "\t" } { print $4, $5, type, $8, $9, $10, $11 }' "${pair%:*}" |
    sort -u >> "$output_target_list_filename"
done
