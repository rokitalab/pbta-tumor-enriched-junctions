# PBTA junction processing

Module authors: Ryan Corbett (@rjcorb)

This module extracts and normalizes PBTA rMATS junction counts, creates an all-PBTA splice-junction CPM matrix, and corrects junction CPMs for RNA library-preparation batch effects.

## Usage
### script to run analysis

```
bash run_module.sh
```

## Folder content
* `run_module.sh` shell script to run analysis
* `01-get-junction-counts.R` extract junction counts for PBTA cohort samples from the rMATS files (read once per event type), save cohort-filtered rMATS tables as parquet for modules 04 and 05, save the unfiltered junction counts for script 02, and normalize junctions with >= 3 reads by sample input-read count. Set `JUNCTION_WORKERS` to change the number of processes that write the unfiltered counts (default 6).
* `02-create-all-pbta-junction-cpm-matrix.R` create an all-PBTA junction CPM matrix from the unfiltered cohort junction counts written by script 01, restricted to junctions in the normalized PBTA junction table and excluding junctions expressed above the CPM cutoff in normal control cohorts.
* `03-batch-correct-all-pbta-junction-cpm.R` correct all-PBTA junction CPMs for RNA library-preparation batch effects using ComBat.
* `04-process-depmap-chla-junctions.R` build metadata for the DepMap and CHLA ATRT cell lines (the two solid tumors in the input files are excluded), save their rMATS tables in the PBTA format, and calculate CPMs for junctions in the all-PBTA matrix.
* `05-batch-correct-depmap-chla-junction-cpm.R` correct those CPMs with ComBat, one source at a time, using the ComBat-corrected PBTA matrix as the reference batch and `broad_group` and cell line status as covariates. The two CHLA lines get a mean-only adjustment. PBTA values and TEJ calls are not affected. Set `COMBAT_WORKERS` to change the number of parallel workers (default 6).
* `06-create-merged-histologies.R` add the DepMap and CHLA cell lines to the PBTA cohort histologies, in a separate file (`results/cohort-depmap-chla-histologies.tsv`). `cohort-histologies.tsv` is not changed.
* `util/rmats-processing-functions.R` functions for processing rMATS data and normalizing junction counts.
* `util/junction-cpm-matrix.functions.R` functions for constructing junction CPM matrices.

## Input files
* `data/pbta-rmats_merged_raw_{SE,RI,A3SS,A5SS}.parquet` PBTA rMATS splice-event data.
* `data/pbta_input_read_counts.tsv` PBTA input-read counts used to normalize junction counts.
* `analyses/00-create-cohort-histologies/input/pbta-rna-high-intron-samples.tsv` PBTA samples excluded because of high intronic read fraction.
* `analyses/00-create-cohort-histologies/results/cohort-histologies.tsv` PBTA cohort sample identifiers; only these samples are retained.
* `analyses/01-ctrl-rmats-processing/results/*-merged-norm-junction-ct-mat.parquet` normal control-cohort junction CPM matrices used to exclude expressed junctions.
* `data/depmap-chla-atrt-cell-lines-rmats_merged_raw_{SE,RI,A3SS,A5SS}.parquet` and `data/depmap-chla-atrt-cell-lines_input_read_counts.tsv` DepMap and CHLA rMATS data and input-read counts.
* `data/depmap-rna-metadata.tsv` DepMap sample metadata.
* `input/chla-rna-metadata.tsv` CHLA cell line library metadata.
* `input/depmap-chla-sample-annotation.tsv` manually assigned `broad_group` for each DepMap and CHLA cell line. The `depmap_*` columns (model ID, subtype, age category) are from `Model.csv` in the DepMap 24Q4 public release; they are informational and are `NA` for the CHLA lines.

## Directory structure
```
.
├── 01-get-junction-counts.R
├── 02-create-all-pbta-junction-cpm-matrix.R
├── 03-batch-correct-all-pbta-junction-cpm.R
├── 04-process-depmap-chla-junctions.R
├── 05-batch-correct-depmap-chla-junction-cpm.R
├── 06-create-merged-histologies.R
├── README.md
├── input
│   ├── chla-rna-metadata.tsv
│   └── depmap-chla-sample-annotation.tsv
├── results
│   ├── all-pbta-splice-junction-cpm.parquet
│   ├── all-pbta-splice-junction-log2-cpm-combat-corrected.parquet
│   ├── cohort-depmap-chla-histologies.tsv
│   ├── depmap-chla-combat-status.parquet   # per junction and source: corrected, uncorrected or no_record
│   ├── depmap-chla-rmats/   # rMATS tables in the pbta-cohort-rmats format
│   ├── depmap-chla-sample-metadata.tsv
│   ├── depmap-chla-splice-junction-cpm.parquet
│   ├── depmap-chla-splice-junction-log2-cpm-combat-corrected.parquet
│   ├── junction-annot.tsv.gz
│   ├── pbta-merged-norm-batch-corrected-junction-cts.parquet
│   ├── pbta-cohort-rmats/            # cohort-filtered rMATS tables (pbta-cohort-filtered-rmats_{SE,RI,A3SS,A5SS}.parquet; suffix-free sample IDs, 0-based starts) used by modules 04 and 05
│   ├── pbta-merged-norm-junction-cts.parquet
│   └── pbta-unfiltered-junction-cts/   # intermediate: unfiltered cohort junction counts ({event}-{chunk}.parquet) used by script 02
├── run_module.sh
└── util
    ├── junction-cpm-matrix.functions.R
    └── rmats-processing-functions.R
```
