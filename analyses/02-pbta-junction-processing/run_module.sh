#!/bin/sh

script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
root_dir=$(CDPATH= cd -- "$script_dir/../.." && pwd)
results_dir="$root_dir/analyses/02-pbta-junction-processing/results"

cd "$script_dir" || exit 1

# If normalized and unfiltered junction counts and cohort-filtered rMATS parquet
# files are not all available, generate them first. 01-get-junction-counts.R writes the normalized table last, so its
# presence marks a completed run.
if [ -f "$results_dir/pbta-merged-norm-junction-cts.parquet" ] && \
   ls "$results_dir"/pbta-unfiltered-junction-cts/*.parquet >/dev/null 2>&1 && \
   ls "$results_dir"/pbta-cohort-rmats/*.parquet >/dev/null 2>&1; then
    echo "Found normalized and unfiltered PBTA junction counts and cohort rMATS files. Proceeding..."
else
    echo "PBTA junction counts do not exist. Running 01-get-junction-counts.R..."
    Rscript --vanilla 01-get-junction-counts.R || exit 1
fi

# Create the all-PBTA junction CPM matrix.
Rscript --vanilla 02-create-all-pbta-junction-cpm-matrix.R

# Correct all-PBTA junction CPMs for RNA library-preparation batch effects.
Rscript --vanilla 03-batch-correct-all-pbta-junction-cpm.R
