#!/bin/sh

# get TESJ-associated splice events
Rscript --vanilla 01-get-junction-splice-events.R

# add STAR-based control PSIs for TESJ splice events missing from the control matrices
Rscript --vanilla 02-fill-ctrl-psi-gaps.R

# calculate TESJ-associated splice event differential splicing
Rscript --vanilla 03-get-junction-diff-splicing.R