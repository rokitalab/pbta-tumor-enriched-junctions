#!/bin/bash
# Publish the data releases of this repository in their own bucket folder:
#   splicing-neoepitopes/v13 -> pbta-tumor-enriched-junctions/v1
#   splicing-neoepitopes/v14 -> pbta-tumor-enriched-junctions/v2
#   data/v3 (local)          -> pbta-tumor-enriched-junctions/v3
#   data/reference (local)   -> pbta-tumor-enriched-junctions/reference
#     (only the UniProt files; GENCODE is in the OpenPedCan reference folder)
#
# Usage: bash scripts/transfer-releases-to-s3.sh [--run] [v1] [v2] [v3] [reference]
#   Without --run nothing is written: it only lists what would be copied.
#   Without names, all four are transferred.
#   The AWS profile is cnh, unless AWS_PROFILE is set.
#
# - files are copied; nothing in splicing-neoepitopes/ is changed or deleted,
#   because other repositories still download from there
# - only files listed in a release's md5sum.txt are copied, without the
#   AlphaFold results, which are also taken out of the new md5sum.txt
# - md5sum.txt is uploaded last, after the size of every file was checked, so
#   a release that has one is complete. The script can be run again if it stops.

set -euo pipefail

export AWS_PROFILE=${AWS_PROFILE:-cnh}

BUCKET=s3://bti-openaccess-us-east-1-prd-rokita-lab
OLD=$BUCKET/splicing-neoepitopes
NEW=$BUCKET/pbta-tumor-enriched-junctions
LOCAL="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/data"

run=false
releases=()
for arg in "$@"
do
  case $arg in
    --run) run=true ;;
    v1|v2|v3|reference) releases+=("$arg") ;;
    *) echo "Unknown argument: $arg" >&2; exit 1 ;;
  esac
done
if [ ${#releases[@]} -eq 0 ]; then releases=(v1 v2 v3 reference); fi

tmp_dir=$(mktemp -d)
trap 'rm -rf "$tmp_dir"' EXIT

# list_sizes <s3 or local folder>: "<file name> <size>" for each file
list_sizes() {
  if [[ $1 == s3://* ]]
  then
    aws s3 ls "$1/" | awk 'NF == 4 && $3 > 0 { print $4, $3 }' | sort
  else
    find "$1" -maxdepth 1 -type f -printf '%f %s\n' | sort
  fi
}

# transfer <source folder> <release>
transfer() {
  local src=$1 release=$2 dest=$NEW/$2 manifest=$tmp_dir/$2.md5sum.txt
  echo "== $src -> $dest"

  if [[ $src == s3://* ]]
  then
    aws s3 cp --only-show-errors "$src/md5sum.txt" "$tmp_dir/source_manifest"
  else
    cp "$src/md5sum.txt" "$tmp_dir/source_manifest"
  fi
  grep -v 'AlphaFold' "$tmp_dir/source_manifest" > "$manifest"

  # files to copy, and their sizes in the source
  awk '{ print $2 }' "$manifest" | sort > "$tmp_dir/files"
  list_sizes "$src" > "$tmp_dir/source_sizes"
  join "$tmp_dir/files" "$tmp_dir/source_sizes" > "$tmp_dir/expected"
  if [ "$(wc -l < "$tmp_dir/files")" -ne "$(wc -l < "$tmp_dir/expected")" ]
  then
    echo "Listed in md5sum.txt but not in $src:" >&2
    join -v 1 "$tmp_dir/files" "$tmp_dir/source_sizes" >&2
    exit 1
  fi

  local filters=(--exclude '*') file
  while read -r file; do filters+=(--include "$file"); done < "$tmp_dir/files"
  local options=(--no-progress)
  # keep the content type, but do not need permission to read object tags
  if [[ $src == s3://* ]]; then options+=(--copy-props metadata-directive); fi
  if ! $run; then options+=(--dryrun); fi
  aws s3 sync "$src" "$dest" "${filters[@]}" "${options[@]}"

  echo "$(wc -l < "$tmp_dir/files") files, $(awk '{ s += $2 } END { printf "%.1f GB", s / 1e9 }' "$tmp_dir/expected")"
  if ! $run; then return 0; fi

  list_sizes "$dest" > "$tmp_dir/dest_sizes"
  comm -23 "$tmp_dir/expected" "$tmp_dir/dest_sizes" > "$tmp_dir/wrong"
  if [ -s "$tmp_dir/wrong" ]
  then
    echo "Missing or different size in $dest:" >&2
    cat "$tmp_dir/wrong" >&2
    exit 1
  fi
  aws s3 cp --no-progress "$manifest" "$dest/md5sum.txt"
  echo "$release is complete."
}

for release in "${releases[@]}"
do
  case $release in
    v1) transfer "$OLD/v13" v1 ;;
    v2) transfer "$OLD/v14" v2 ;;
    v3|reference)
      echo "Checking the md5s of $LOCAL/$release..."
      (cd "$LOCAL/$release" && xargs -P 8 -d '\n' -n 1 sh -c 'echo "$1" | md5sum -c --quiet -' _ < md5sum.txt)
      transfer "$LOCAL/$release" $release
      ;;
  esac
done

if ! $run; then echo "Nothing was copied. Add --run to transfer."; fi
