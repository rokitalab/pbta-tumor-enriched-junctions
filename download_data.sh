set -e
set -o pipefail

# Use the OpenPBTA bucket as the default.
URL=${SPLICE_URL:-https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-rokita-lab/splicing-neoepitopes}
RELEASE=${SPLICE_RELEASE:-v13}

# Remove old symlinks in data
find data -type l -delete

# The md5sum file provides our single point of truth for which files are in a release.
curl -k --create-dirs $URL/$RELEASE/md5sum.txt -o data/$RELEASE/md5sum.txt -z data/$RELEASE/md5sum.txt

# Consider the filenames in the md5sum file and the release notes
FILES=(`tr -s ' ' < data/$RELEASE/md5sum.txt | cut -d ' ' -f 2` release-notes.md)


# Download the items in FILES if not already present
for file in "${FILES[@]}"
do
  if [ ! -e "data/$RELEASE/$file" ]
  then
    echo "Downloading $file"
    curl -k $URL/$RELEASE/$file -o data/$RELEASE/$file
  fi
done


# GENCODE v50 is the current annotation. v39 is also kept: TEJ gene symbols
# come from v39-based rMATS output and are translated to v50 names through it.
GENCODE_GTFS=(
  "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.primary_assembly.annotation.gtf.gz"
  "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_39/gencode.v39.primary_assembly.annotation.gtf.gz"
)
cd data
for gtf in "${GENCODE_GTFS[@]}"
do
  if [ ! -e ${gtf##*/} ]
  then
    echo "Downloading ${gtf##*/}"
    curl -k -O $gtf
  fi
done

REFERENCE="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_27/GRCh38.primary_assembly.genome.fa.gz"
if [ ! -e ${REFERENCE##*/} ]
then
  echo "Downloading ${REFERENCE##*/}"
  curl -O $REFERENCE
fi

# Check the md5s for everything we downloaded except CHANGELOG.md
cd $RELEASE
echo "Checking MD5 hashes..."
md5sum -c md5sum.txt
cd ../../


# Make symlinks in data/ to the files in the just downloaded release folder.
for file in "${FILES[@]}"
do
  ln -sfn $RELEASE/$file data/$file
done
