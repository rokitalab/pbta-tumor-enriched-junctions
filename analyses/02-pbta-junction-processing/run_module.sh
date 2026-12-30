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
Rscript --vanilla 02-create-all-pbta-junction-cpm-matrix.R || exit 1

# Correct all-PBTA junction CPMs for RNA library-preparation batch effects.
# Chunks run in parallel (COMBAT_WORKERS, default 3), so keep each worker's
# linear algebra single-threaded.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript --vanilla 03-batch-correct-all-pbta-junction-cpm.R || exit 1

# Calculate CPMs for the DepMap and CHLA cell lines over the same junctions.
Rscript --vanilla 04-process-depmap-chla-junctions.R || exit 1

# Correct DepMap and CHLA junction CPMs, using corrected PBTA CPMs as reference.
# Chunks run in parallel, so keep each worker's linear algebra single-threaded.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript --vanilla 05-batch-correct-depmap-chla-junction-cpm.R

# Merge PBTA cohort histologies with DepMap and CHLA cell line metadata.
Rscript --vanilla 06-create-merged-histologies.R
