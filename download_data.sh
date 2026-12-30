# Download the data release and reference files
#
# Usage: bash download_data.sh [--rmats]
#   --rmats  also download the merged rMATS files, which are most of the
#            release. Only modules 01-ctrl-rmats-processing and
#            02-pbta-junction-processing need them.

set -e
set -o pipefail

RMATS=false
for arg in "$@"
do
  case $arg in
    --rmats) RMATS=true ;;
    *) echo "Unknown argument: $arg" >&2; exit 1 ;;
  esac
done

# Use the lab bucket as the default.
URL=${SPLICE_URL:-https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-rokita-lab/pbta-tumor-enriched-junctions}
RELEASE=${SPLICE_RELEASE:-v3}

# Remove old symlinks in data
find data -type l -delete

# The md5sum file provides our single point of truth for which files are in a release.
curl -f -k --create-dirs $URL/$RELEASE/md5sum.txt -o data/$RELEASE/md5sum.txt -z data/$RELEASE/md5sum.txt

# Consider the filenames in the md5sum file and the release notes
FILES=(`tr -s ' ' < data/$RELEASE/md5sum.txt | cut -d ' ' -f 2` release-notes.md)

# Without --rmats, leave out the merged rMATS files that were not downloaded before
if [ $RMATS = false ]
then
  SELECTED=()
  for file in "${FILES[@]}"
  do
    if [[ $file != *rmats_merged_raw* || -e data/$RELEASE/$file ]]
    then
      SELECTED+=($file)
    fi
  done
  if [ ${#SELECTED[@]} -lt ${#FILES[@]} ]
  then
    echo "Skipping the merged rMATS files; use --rmats to download them for modules 01 and 02."
  fi
  FILES=("${SELECTED[@]}")
fi


# Download the items in FILES if not already present
for file in "${FILES[@]}"
do
  if [ ! -e "data/$RELEASE/$file" ]
  then
    echo "Downloading $file"
    # -f: stop on a missing file instead of saving the error page under its name
    curl -f -k $URL/$RELEASE/$file -o data/$RELEASE/$file
  fi
done


# Reference files, the same for every release, go to data/reference/ and are
# checked against the md5sum.txt of the bucket folder they come from.
# fetch_reference <bucket folder url> <file name> [fallback url]
fetch_reference() {
  local url=$1 file=$2 fallback=$3 md5
  if [ ! -e data/reference/$file ]
  then
    echo "Downloading $file"
    # download to a temporary name, so an interrupted download is not kept
    if ! curl -f --retry 3 --create-dirs $url/$file -o data/reference/$file.part
    then
      if [ -z "$fallback" ]; then return 1; fi
      echo "$file is not in $url, downloading it from $fallback"
      curl -f --retry 5 --retry-delay 5 --retry-connrefused $fallback -o data/reference/$file.part
    fi
    mv data/reference/$file.part data/reference/$file
  fi
  md5=$(curl -f -sS --retry 3 $url/md5sum.txt | grep " $file$")
  (cd data/reference && echo "$md5" | md5sum -c -)
}

# UniProt extracellular, transmembrane and cytoplasmic domain coordinates
for file in unipLocExtra.hg38.col.txt unipLocTransMemb.hg38.col.txt unipLocCytopl.hg38.col.txt
do
  fetch_reference $URL/reference $file
done

# GENCODE v50 is the current annotation. v39 is also kept: TEJ gene symbols
# come from v39-based rMATS output and are translated to v50 names through it.
# They come from the OpenPedCan reference folder, or from EBI if not there.
OPC_REFERENCE_URL=${OPENPEDCAN_REFERENCE_URL:-https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-opc/reference}
EBI_GENCODE=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human
for version in 50 39
do
  gtf=gencode.v${version}.primary_assembly.annotation.gtf.gz
  fetch_reference $OPC_REFERENCE_URL $gtf $EBI_GENCODE/release_$version/$gtf
done

# Check the md5s for everything we downloaded except CHANGELOG.md
cd data/$RELEASE
echo "Checking MD5 hashes..."
for file in "${FILES[@]}"
do
  grep " $file$" md5sum.txt || true
done | sort -u | md5sum -c -
cd ../../


# Make symlinks in data/ to the files in the just downloaded release folder.
for file in "${FILES[@]}"
do
  ln -sfn $RELEASE/$file data/$file
done
