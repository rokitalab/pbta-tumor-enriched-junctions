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

Each script also saves its cohort-filtered rMATS tables (suffix-free sample IDs, original 0-based start coordinates, columns used for PSI and junction processing) to `results/ctrl-cohort-filtered-rmats/{gtex,evodevo,normal_ped_brain,brain_cell_type}-cohort-filtered-rmats_{SE,RI,A3SS,A5SS}.parquet`. `05-summarize-TEJs/04-create-control-tej-cpm-matrix.R` reads these files instead of the full rMATS files. The GTEx files include both brain and non-brain samples.
* `util/star-junction-functions.R` function to read the control STAR junction parquet file, filtered by sample and intron. Also used by modules `03`, `04` and `05`.
* `util/rmats-processing-functions.R` scripts containing functions to process raw rMATS data, normal junction and target counts, calculate mean CPMs by subgroups, and generate matrices. Junction tables from all four event types (SE, RI, A3SS, A5SS) are merged per sample before summarizing; when a junction is reported by more than one splice event, the maximum read count per sample is retained, matching junction processing in `02-pbta-junction-processing`. GTEx rMATS rows are processed in chunks (`extract_junctions_in_chunks()`) and junction matrices are summarized in junction chunks (`summarize_junction_sets_in_chunks()`) to limit memory use. Junction chunks and STAR PSI fill chunks run in parallel; set `CTRL_WORKERS` to change the number of processes (default 8, 1 = one at a time; `run_module.sh` uses 1 for all scripts except GTEx).

### STAR fill of control CPMs and PSIs

rMATS reports a junction or event for a sample only when it finds it in that sample, so without a fill each control group mean would summarize a variable subset of the group's samples. Both fills use STAR unique junction reads (`SJ.merged.control-cohort.parquet`) of the GTEx brain, Evo-Devo, pediatric brain and brain cell type samples. GTEx non-brain samples are not in the control STAR file and keep rMATS-only values. Both fills are on by default.

**Junction CPMs.** Junction values that rMATS did not report for a sample are filled from STAR junction counts. They are normalized to the same rMATS input read count and scaled per sample to the rMATS scale; a sample with no STAR reads gets 0. Every sample therefore contributes to every junction's mean and SD. Per-sample scale factors and per-junction diagnostics are written to `results/star-fill-diagnostics/`; `03-classify-tejs/00-make-star-only-ctrl-matrices.R` reuses the scale factors. Set `CTRL_CPM_STAR_FILL=FALSE` to turn the fill off.

**PSIs.** SE, A3SS and A5SS PSIs of samples without an rMATS PSI for the event are filled with a PSI from STAR unique junction reads before the group summaries are taken (`fill_psi_from_star()`):

* SE: PSI = ((inc1 + inc2) / 2) / ((inc1 + inc2) / 2 + skip)
* A3SS/A5SS: PSI = long / (long + short)

Every junction has the same effective length. rMATS `IncFormLen`/`SkipFormLen` are not used, because rMATS A3SS/A5SS inclusion counts also include unspliced reads across the short exon's splice site, and STAR junction files do not contain those reads. A STAR PSI is used only when the event's junctions have at least `CTRL_PSI_STAR_MIN_READS` STAR reads in the sample (default 8). Both kinds of missing cell are filled: samples with no rMATS record for the event, and samples where rMATS reported the event without a PSI (no reads counted); the diagnostics label them `star` and `star (rMATS record, no PSI)`. RI events are not filled: their inclusion reads are exon-intron boundary reads, which are not in STAR junction files. Per-event and per-sample diagnostics are written to `results/star-psi-fill-diagnostics/`. Set `CTRL_PSI_STAR_FILL=FALSE` to turn the fill off.

Events that a cohort's rMATS output does not report in any sample have no row in that cohort's PSI matrix, so this fill cannot reach them; `04-tej-differential-splicing/02-fill-ctrl-psi-gaps.R` adds STAR-based rows for those events among the TEJ splice events.

### Junction-only A3SS/A5SS PSI

So that rMATS and STAR-filled PSIs share one definition, the A3SS/A5SS PSI of every rMATS record is recalculated from its junction counts as long / (long + short) (`apply_psi_definition()`), replacing rMATS `IncLevel1`; records with no junction reads get NA. SE and RI PSIs are rMATS `IncLevel1`. The cohort-filtered rMATS tables in `results/ctrl-cohort-filtered-rmats/` keep the original `IncLevel1`. Tumor A3SS/A5SS PSIs in `04-tej-differential-splicing` and `05-summarize-TEJs/06-generate-tej-psi-matrix.Rmd` use the same definition. Set `CTRL_PSI_JUNCTION_ONLY=FALSE` to use rMATS `IncLevel1`.

```
bash run_module.sh
Rscript --vanilla util/star-psi-fill-assessment.R results
```

`util/star-psi-fill-assessment.R` compares STAR and rMATS PSIs where both exist, tests for event-level bias, checks whether the cells rMATS left out behave like the ones it reported, and measures the fill's effect on group PSIs at several read thresholds. It writes its tables and plots to `<results dir>/star-psi-fill-assessment/`.

## Input files
* `../../data/{gtex,evodevo,normal_ped_brain,brain_cell_type}-rmats_merged_raw_{SE,RI,A3SS,A5SS}.parquet` merged rMATS output for each control cohort and event type
* `../../data/{gtex,evodevo,normal_ped_brain,brain_cell_type}_input_read_counts.tsv` rMATS input read counts per sample, used to normalize junction counts to CPM
* `../../data/SJ.merged.control-cohort.parquet` STAR junction counts (`unique_reads`) for the GTEx brain, Evo-Devo, pediatric brain and brain cell type samples, used to fill junction CPMs and PSIs that rMATS did not report
* `../../data/histologies.tsv`, `../../data/evodevo-histologies.tsv`, `../../data/ped-normal-brain-histologies.tsv`, `../../data/GSE73721-normal-histologies.tsv` sample metadata for GTEx, Evo-Devo, pediatric brain and brain cell type samples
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
│   ├── normal-pedbrain-merged-psi-mat.parquet
│   ├── star-fill-diagnostics/       # STAR junction CPM fill diagnostics ({prefix}-star-fill-{junction,sample,source}-summary.*); sample summaries hold the per-sample STAR scale factors used by 03-classify-tejs
│   └── star-psi-fill-diagnostics/   # STAR PSI fill diagnostics ({prefix}-star-psi-fill-{event,sample}-summary.*)
├── run_module.sh
└── util
    ├── rmats-processing-functions.R
    ├── star-fill-assessment.R        # assesses the STAR junction CPM fill
    ├── star-psi-fill-assessment.R    # assesses the STAR PSI fill (writes <results dir>/star-psi-fill-assessment/)
    ├── star-psi-source-test.R        # compares STAR and rMATS PSIs on a sample of events
    └── star-source-bias-test.R       # tests for junction-level STAR vs rMATS CPM bias
```
