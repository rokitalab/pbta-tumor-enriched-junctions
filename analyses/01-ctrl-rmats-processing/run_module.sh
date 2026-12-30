#!/bin/sh

# The GTEx script takes the longest and does not depend on the others, so it
# runs next to them. Set PARALLEL=FALSE to run one script at a time (less memory).

# Generate GTEx matrices
Rscript --vanilla 01-create-gtex-matrices.R &
gtex_pid=$!
if [ "${PARALLEL:-TRUE}" = "FALSE" ]; then
    wait "$gtex_pid" || exit 1
    gtex_pid=
fi

status=0

# The scripts below are not faster with parallel chunks and use up to 4 times
# the memory, which the GTEx script needs

# Generate Evo-devo matrices
CTRL_WORKERS=1 Rscript --vanilla 02-create-evodevo-matrices.R || status=1

# Generate pediatric brain matrices
CTRL_WORKERS=1 Rscript --vanilla 03-create-pedbrain-matrices.R || status=1

# Generate pediatric brain cell type matrices
CTRL_WORKERS=1 Rscript --vanilla 04-create-brain-celltype-matrices.R || status=1

if [ -n "$gtex_pid" ]; then
    wait "$gtex_pid" || status=1
fi
exit $status
