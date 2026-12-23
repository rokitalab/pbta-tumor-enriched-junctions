#!/bin/sh

# Identify primary and recurrent TEJs in PBTA, test recurrent TEJs for RNA
# library (poly-A vs. total RNA) bias, and generate summary plots
R -e "rmarkdown::render('01-summary.Rmd')"

# Annotate TEJs to transcript isoforms, exons and introns, and plot TEJs by
# splice site (junction) status
R -e "rmarkdown::render('02-splice-site-annotation.Rmd')"

# Create PBTA recurrent TEJ CPM matrices (raw and ComBat-corrected)
Rscript --vanilla 03-create-recurrent-tej-cpm-matrix.R

# Create control cohort recurrent TEJ CPM matrix
Rscript --vanilla 04-create-control-tej-cpm-matrix.R

# Summarize TEJ functional consequences (Pfam and extracellular domains) and
# plot recurrent extracellular-domain TEJs by gene
R -e "rmarkdown::render('05-tej-functional-summary.Rmd')"

# Generate recurrent TEJ-associated splice event PSI matrix
R -e "rmarkdown::render('06-generate-tej-psi-matrix.Rmd')"
