# Generate normal brain splice event expression matrices

Module authors: Ryan Corbett (@rjcorb)

This module generates splice event junction counts per million (CPM) matrices in normal brain control cohorts to be used as references in PBTA tumor-enriched splicing analyses. GTEx non-brain tissue matrices (donors <40yo) are also generated as a separate reference. Samples included from each cohort are defined in `../00-create-cohort-histologies/results/control-cohort-histologies.tsv`, so `00-create-cohort-histologies` must be run first. 

## Usage
### script to run analysis

```
bash run_module.sh
```

## Folder content
* `run_module.sh` shell script to run analysis
* `01-create-gtex-matrices.R` generate splice event matrices from GTEx <40 samples: brain junction CPM/SD and PSI matrices by brain region (`gtex_subgroup`; `gtex-brain-*` outputs), and separate non-brain junction CPM/SD and PSI matrices by tissue (`gtex_group`, with "Cells" split into cultured fibroblasts and EBV-transformed lymphocytes by `gtex_subgroup`; `gtex-nonbrain-*` outputs)
* `02-create-evodevo-matrices.R` generates splice-event matrices from Evo-Devo forebrain and hindbrain samples, excluding middle-adult and elderly participants. Postnatal matrices use mean PSI/CPM values and come in two groupings, each with both a junction CPM and a PSI matrix: by brain region alone (`evodevo-merged-postnatal-norm-junction-*`, `evodevo-merged-postnatal-collapsed-psi-mat`) and by region and recorded stage (`evodevo-merged-postnatal-stage-*`); prenatal matrices are grouped by region and gestational-age bins (4–5, 6–7, 8–12, 13–16, and 17–19 post-conception weeks) and use median PSI/CPM values. The script also writes the derived prenatal-bin metadata.
* `03-create-pedbrain-matrices.R` generated splice event matrices from normal pediatric brain samples
* `04-create-brain-celltype-matrices.R` generated splice event matrices from normal pediatric brain cell types

Each script also saves its cohort-filtered rMATS tables (suffix-free sample IDs, original 0-based start coordinates, columns used for PSI and junction processing) to `results/ctrl-cohort-filtered-rmats/{gtex,evodevo,normal_ped_brain,brain_cell_type}-cohort-filtered-rmats_{SE,RI,A3SS,A5SS}.parquet`. `05-summarize-TEJs/04-create-control-tej-cpm-matrix.R` reads these files instead of the qs2 files. The GTEx files include both brain and non-brain samples.
* `util/rmats-processing-functions.R` scripts containing functions to process raw rMATS data, normal junction and target counts, calculate mean CPMs by subgroups, and generate matrices. Junction tables from all four event types (SE, RI, A3SS, A5SS) are merged per sample before summarizing; when a junction is reported by more than one splice event, the maximum read count per sample is retained, matching junction processing in `02-pbta-junction-processing`. GTEx rMATS rows are processed in chunks (`extract_junctions_in_chunks()`) and junction matrices are summarized in junction chunks (`summarize_junctions_in_chunks()`) to limit memory use.

## Input files
* `../00-create-cohort-histologies/results/control-cohort-histologies.tsv` control cohort samples to include in matrices
* `../00-create-cohort-histologies/results/gtex-non-brain-sample-metadata.tsv` GTEx non-brain samples to include in non-brain matrices
* `GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt` file to obtain participant age ranges (used by `../00-create-cohort-histologies/03-create-control-cohort-histologies.R`)
* `gtex-v10-removed-samples.tsv` low-quality samples removed from GTEx v10 (used by `../00-create-cohort-histologies/03-create-control-cohort-histologies.R`)

## Directory structure
```
.
├── 01-create-gtex-matrices.R
├── 02-create-evodevo-matrices.R
├── 03-create-pedbrain-matrices.R
├── 04-create-brain-celltype-matrices.R
├── README.md
├── input
│   ├── GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt
│   └── gtex-v10-removed-samples.tsv
├── results
│   ├── ctrl-cohort-filtered-rmats/   # cohort-filtered rMATS tables ({cohort}-cohort-filtered-rmats_{event}.parquet) used by 05-summarize-TEJs
│   ├── evodevo-brain-prenatal-week-binned-metadata.tsv
│   ├── evodevo-merged-postnatal-collapsed-psi-mat.parquet
│   ├── evodevo-merged-postnatal-norm-junction-ct-mat.parquet
│   ├── evodevo-merged-postnatal-norm-junction-sd-mat.parquet
│   ├── evodevo-merged-postnatal-stage-norm-junction-ct-mat.parquet
│   ├── evodevo-merged-postnatal-stage-norm-junction-sd-mat.parquet
│   ├── evodevo-merged-postnatal-stage-psi-mat.parquet
│   ├── evodevo-merged-prenatal-week-binned-norm-junction-ct-mat.parquet
│   ├── evodevo-merged-prenatal-week-binned-norm-junction-sd-mat.parquet
│   ├── evodevo-merged-prenatal-week-binned-psi-mat.parquet
│   ├── gtex-brain-merged-norm-junction-ct-mat.parquet
│   ├── gtex-brain-merged-norm-junction-sd-mat.parquet
│   ├── gtex-brain-merged-psi-mat.parquet
│   ├── gtex-nonbrain-merged-norm-junction-ct-mat.parquet
│   ├── gtex-nonbrain-merged-norm-junction-sd-mat.parquet
│   ├── gtex-nonbrain-merged-psi-mat.parquet
│   ├── normal-brain-celltype-merged-norm-junction-ct-mat.parquet
│   ├── normal-brain-celltype-merged-norm-junction-sd-mat.parquet
│   ├── normal-brain-celltype-merged-psi-mat.parquet
│   ├── normal-pedbrain-merged-norm-junction-ct-mat.parquet
│   ├── normal-pedbrain-merged-norm-junction-sd-mat.parquet
│   └── normal-pedbrain-merged-psi-mat.parquet
├── run_module.sh
└── util
    └── rmats-processing-functions.R
```
