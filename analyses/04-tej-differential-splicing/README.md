# TEJ differential splicing assessment

Module authors: Ryan Corbett (@rjcorb)

This module extracts splice events associated with identified TEJs in PBTA cohort, and filters TEJs for those associated with differential splicing events. 

## Usage
### script to run analysis

```
bash run_module.sh
```

## Differential splicing classification strategy

1. Identify rMATS splice events associated with tumor-enriched or oncofetal junctions (TEJs).

   - Events are evaluated only when the TEJ and splice event occur in the same PBTA sample.
   - The workflow considers skipped-exon, retained-intron, alternative 3′ splice-site, and alternative 5′ splice-site events.
   - SE and RI PSIs are rMATS `IncLevel1`. A3SS/A5SS PSIs are calculated from the rMATS junction counts as long / (long + short), the definition used for the control PSIs in `01-ctrl-rmats-processing` (rMATS `IncLevel1` also counts unspliced reads across the short exon's splice site). Set `TUMOR_PSI_JUNCTION_ONLY=FALSE` to use `IncLevel1`.

2. Compare the tumor event PSI with normal-brain reference PSI matrices from GTEx, postnatal Evo-Devo brain, and normal pediatric brain.

   - The control PSI matrices from `01-ctrl-rmats-processing` (with STAR-filled sample PSIs) only hold events that a cohort's rMATS output reports. `02-fill-ctrl-psi-gaps.R` adds a row for each SE/A3SS/A5SS TEJ splice event missing from a matrix, with group PSIs from STAR unique junction reads of the cohort's reference samples (SE: ((up + down) / 2) / ((up + down) / 2 + skip); A3SS/A5SS: long / (long + short); a sample's PSI is used only with at least 8 reads over the event's junctions, `CTRL_PSI_STAR_MIN_READS`). RI events are not filled. The filled matrices are written to `results/ctrl-psi-gap-filled/` and used by `03-get-junction-diff-splicing.R`.

   - Calculate a dPSI for each available normal reference group as `tumor PSI − control PSI`.
   - Use the mean dPSI across available control groups to determine whether the event supports the junction-associated splicing direction.
   - Call inclusion, intron retention, or positive alternative-splice-site events when mean dPSI is greater than 0.1; call exon skipping or negative alternative-splice-site events when mean dPSI is less than −0.1.
   - For events with near-constitutive control PSI, retain directionally supported events based on tumor PSI alone: tumor PSI greater than 0.1 when mean control PSI is below 0.025 for inclusion-like events, or tumor PSI below 0.9 when mean control PSI is above 0.975 for skipping-like events.

3. Resolve multiple differential-splicing events associated with the same sample–junction pair.

   - Retain the sole qualifying event when only one is present.
   - When multiple qualifying events have the same event type, retain the event with the greatest absolute mean dPSI.
   - When qualifying events have different types, retain the event with the greatest absolute mean dPSI.
   - Splice events with no control PSI in any control cohort (after the STAR gap fill) are not used. A sample–junction pair whose associated events all lack control PSI is dropped from that sample.

4. Assign a junction-level consensus event type.

   - Across resolved sample-level calls, select the most frequent event type for each junction.
   - Break ties using the largest absolute median dPSI.
   - Only TEJs with a resolved differential-splicing event are retained in the final differential-splicing output.
   - The original tumor-enrichment `criteria` annotation is retained in the differential-splicing event annotation.

## Folder content
* `run_module.sh` shell script to run analysis
* `01-get-junction-splice-events.R` extract PBTA splice events associated with TEJs from the cohort-filtered rMATS parquet files written by `02-pbta-junction-processing/01-get-junction-counts.R`. 
* `02-fill-ctrl-psi-gaps.R` add STAR-based control group PSIs for TEJ splice events missing from the control PSI matrices
* `03-get-junction-diff-splicing.R` calculate TESJ-associated splice event dPSIs, and filter for TEJs associated with differential splicing

## Directory structure
```
.
├── 01-get-junction-splice-events.R
├── 02-fill-ctrl-psi-gaps.R
├── 03-get-junction-diff-splicing.R
├── README.md
├── results
│   ├── ctrl-psi-gap-filled/                      # written by 02-fill-ctrl-psi-gaps.R, read by 03-get-junction-diff-splicing.R
│   │   ├── ctrl-psi-gap-fill-summary.tsv         # events missing from each control matrix and rows added
│   │   ├── evodevo-merged-postnatal-collapsed-psi-mat.parquet
│   │   ├── gtex-brain-merged-psi-mat.parquet
│   │   ├── normal-pedbrain-merged-psi-mat.parquet
│   │   └── star-ctrl-psi-gap-sample.parquet      # per-sample STAR PSIs for the missing events
│   ├── tumor-enriched-oncofetal-diff-splice-junctions.parquet
│   ├── tumor-enriched-oncofetal-junction-diff-splice-event-annotation.tsv.gz
│   └── tumor-enriched-oncofetal-junction-splice-events.parquet
├── run_module.sh
└── util
    └── rmats-processing-functions.R
```
