#!/bin/sh

# Identify primary and recurrent TEJs in PBTA, test recurrent TEJs for RNA
# library (poly-A vs. total RNA) bias, and generate summary plots
R -e "rmarkdown::render('01-summary.Rmd')" || exit 1

# The CPM matrices (03 and 04) need only the results of 01, so they run next to
# the notebooks. Set PARALLEL=FALSE to run one script at a time (less memory).

# Create PBTA recurrent TEJ CPM matrices (raw and ComBat-corrected), then the
# control cohort recurrent TEJ CPM matrix
(
    status=0
    Rscript --vanilla 03-create-recurrent-tej-cpm-matrix.R || status=1
    Rscript --vanilla 04-create-control-tej-cpm-matrix.R || status=1
    exit $status
) &
cpm_pid=$!
if [ "${PARALLEL:-TRUE}" = "FALSE" ]; then
    wait "$cpm_pid" || exit 1
    cpm_pid=
fi

status=0

# Annotate TEJs to transcript isoforms, exons and introns, and plot TEJs by
# splice site (junction) status
R -e "rmarkdown::render('02-splice-site-annotation.Rmd')" || status=1

# Summarize TEJ functional consequences (Pfam and extracellular domains) and
# plot recurrent extracellular-domain TEJs by gene
R -e "rmarkdown::render('05-tej-functional-summary.Rmd')" || status=1

# Generate recurrent TEJ-associated splice event PSI matrix
R -e "rmarkdown::render('06-generate-tej-psi-matrix.Rmd')" || status=1

if [ -n "$cpm_pid" ]; then
    wait "$cpm_pid" || status=1
fi
exit $status
