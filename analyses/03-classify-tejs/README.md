# Classify tumor-enriched splice junctions

Module authors: Ryan Corbett (@rjcorb)

This module classifies PBTA splice junctions as tumor-enriched and oncofetal, then annotates them with protein-domain and gene-expression information.

## Usage
### script to run analysis

```
bash run_module.sh
```

Scripts are run in numerical order; each uses results from the one before it. Results are written to `results/` (not tracked in git).

## Tumor-enriched junction classification strategy

### 0. STAR-derived control CPMs for junctions absent from the control matrices (`00-make-star-only-ctrl-matrices.R`)

The control junction CPM matrices from `01-ctrl-rmats-processing` only hold junctions that rMATS reported in at least one sample of the cohort. For each control matrix used below (GTEx brain, postnatal Evo-Devo collapsed and by stage, prenatal Evo-Devo week bins, pediatric brain), every PBTA junction missing from that matrix gets a row of group CPMs from STAR unique reads (`SJ.merged.control-cohort.parquet`) of the matrix's reference samples: `CPM = STAR unique reads / rMATS used_read_count * 1e6 * star_scale`, with the per-sample `star_scale` estimated by the STAR CPM fill in `01-ctrl-rmats-processing` (`results/star-fill-diagnostics/`). Samples without STAR reads count as 0, and group values are means (medians for the prenatal week bins), as in `01-ctrl-rmats-processing`. Retained-intron junctions have no STAR intron and get no rows. Output is written to `results/star-only-ctrl-matrices/`.

Steps 1 and 3 use these rows (set `STAR_ONLY_CTRL_DIR=` to an empty value to run with rMATS-only controls):
- cells of junctions missing from only some control matrices are filled with the STAR-derived values;
- every tumor-specific candidate (see step 2) is compared with its STAR-derived control CPMs like any other junction (CPM 0 where no reference sample has STAR reads); and
- STAR-derived Evo-Devo rows are added for tumor-enriched junctions missing from the Evo-Devo matrices.

Junction names have the form `chr:upstreamExonStart-upstreamExonEnd_downstreamExonStart-downstreamExonEnd`. The **boundary** of a junction is the intron it spans, `upstreamExonEnd_downstreamExonStart`; junctions in the same sample that share a boundary are evaluated together below.

### 1. Compare PBTA junctions with normal-brain references (`01-classify-tumor-enriched-junctions.R`)

Reference groups are GTEx brain, postnatal Evo-Devo brain (collapsed to forebrain and hindbrain groups), and normal pediatric brain.

- For each PBTA sample and junction, calculate:
  - fold change (`min_cpm_fc_all`) relative to the highest reference-group mean CPM (a pseudocount of 1e-5 is added to the denominator);
  - the minimum signal-to-noise ratio (`min_cpm_snr_all`) across reference groups, where SNR is `(tumor CPM − reference mean CPM) / reference CPM SD`. Reference groups with an undefined SD (e.g. a single sample) are skipped; if no SNR can be computed, the SNR is missing and the junction is not called. A group with SD 0 (e.g. no reads in any sample) gives an SNR of `Inf`.
- A junction is called **tumor-enriched** in a sample when its fold change is greater than 5, its minimum SNR is greater than 5, and its mean CPM is below 10 in every reference group.
- A call is retained only when no junction sharing the same boundary (intron) is classified as non-specific in the same sample. Every junction with reference values counts, including junctions with reference mean CPM >= 10 and junctions with no computable SNR, so a boundary is called only when every junction on it in that sample is enriched.

Sample-level calls from this comparison are labeled `criteria` = `enriched expr vs. ctrls`.

### 2. Junctions absent from the reference matrices

Tumor-specific candidates are junctions missing from every reference matrix that:

- are not zero-length retained-intron junctions (identical upstream and downstream boundary coordinates).

Candidates that share a boundary with a junction in the reference matrices are included, so they are evaluated and take part in the boundary check of step 1. There is no PBTA prevalence requirement. With the STAR-derived control CPMs from step 0 (the default), every candidate is evaluated with the step 1 criteria, so all calls carry `criteria` = `enriched expr vs. ctrls` and non-missing control metrics. A candidate with no STAR reads in any reference sample has reference mean and SD 0: its fold change is `tumor CPM / 1e-5` and its SNR is `Inf`.

Candidates are also cross-checked against the control STAR junction file (`SJ.merged.control-cohort.parquet`): a candidate matches when chromosome and intron coordinates match exactly and the matching STAR row is from a sample in one of the reference cohorts above (GTEx brain, postnatal Evo-Devo and normal pediatric brain, from `00-create-cohort-histologies/results/control-cohort-histologies.tsv`) with at least one unique read (`unique_reads > 0`). STAR rows supported only by multi-mapped reads, and rows from other samples (prenatal Evo-Devo, brain cell types, or samples not in the control cohort histologies), are ignored. The STAR intron start is the upstream exon boundary plus one, and the intron end is the downstream exon boundary minus one (see `util/other-functions.R`). The matched candidates are written to `results/control-sj-matched-junctions.tsv.gz`. With rMATS-only controls (`STAR_ONLY_CTRL_DIR=` empty), candidates sharing a boundary with a reference junction and matched candidates are excluded and the remaining candidates are kept as tumor-enriched without a control comparison (`criteria` = `No ctrl expr`, control metrics missing).

### 3. Classify tumor-enriched junctions as oncofetal (`02-classify-oncofetal-junctions.R`)

All tumor-enriched junctions from both routes above are compared using Evo-Devo expression, with prenatal groups (by brain region and prenatal week bin) compared against every postnatal group (by brain region and stage).

- Fold change is `prenatal CPM / postnatal CPM` (pseudocount of 1e-5), and SNR is `(prenatal CPM − postnatal CPM) / postnatal CPM SD`.
- For each prenatal group, take the minimum fold change and minimum SNR across all postnatal groups.
- A junction is **oncofetal** when at least one prenatal group has a minimum fold change greater than 2 and a minimum SNR greater than 2 relative to all postnatal groups.
- A junction is not eligible if it has no observed postnatal CPM in any group, or if its prenatal CPM is missing in a given group (missing values are never treated as evidence of prenatal expression). If no postnatal SD is available, SNR is missing and the criterion is not met.
- The prenatal group(s) meeting the criteria are recorded in `oncofetal_prenatal_group` (semicolon-separated). The best minimum fold change and SNR across prenatal groups are recorded in `max_prenatal_min_cpm_fc` and `max_prenatal_min_cpm_snr`.
- Tumor-enriched junctions that do not meet the oncofetal criteria keep the `Tumor-enriched` label (called "tumor-specific" in the TAPESTRY web app).

The oncofetal call is made per junction using Evo-Devo only, so every sample carrying a junction receives the same oncofetal/tumor-enriched label; the tumor-enriched call itself is made per sample.

### 4. Domain annotation and expression filtering

- `03-uniprot-domain-annotation.sh` restricts junctions to coding regions: a junction is retained when either of its splice-site exon bases (the last base of the upstream exon or the first base of the downstream exon) lies within a protein-coding-transcript CDS on the same strand (GENCODE v50). For a retained-intron (RI) junction, the two splice-site bases are the same base: the exon base at the retained-intron boundary. It then annotates coding junctions with UniProt extracellular, transmembrane and cytoplasmic topological domains: a normal junction by overlap of its intron, excluding domains lying completely within the intron; an RI junction by any domain covering its boundary exon base.
- The junction BED written by `02-classify-oncofetal-junctions.R` holds one row per junction, spanning the last upstream exon base to the first downstream exon base (0-based, half-open `[up_jc_end - 1, down_jc_start)`). RI junctions (`up_jc_end == down_jc_start`) are the single boundary exon base.
- `04-pfam-annotation.R` annotates junctions to Pfam domains (`annoFuseData`) by gene symbol (for junctions rMATS assigns to several comma-separated genes, the domains of every candidate gene are considered; `pfam_gene_symbol` records the gene a domain came from) and classifies the overlap as domain completely in junction interval, junction interval completely in domain, or partial overlap.
- `05-domain-expression-filtering.R` merges the annotations, adds `in_cds`, retains junctions in samples where the gene's TPM is >= 10 (`gene_tpm`; for junctions rMATS assigns to several comma-separated genes, the highest TPM among them, so the junction is kept when any of its genes passes), and defines `consequence` (`EC domain alteration`, `Other functional`, both, or `Unknown`) from the UniProt and Pfam annotations.

## Folder content
* `run_module.sh` shell script to run analysis
* `00-make-star-only-ctrl-matrices.R` build STAR-derived control CPM matrices for PBTA junctions absent from the control rMATS matrices.
* `01-classify-tumor-enriched-junctions.R` identify tumor-enriched junctions by comparing PBTA expression with normal control cohorts.
* `02-classify-oncofetal-junctions.R` classify tumor-enriched junctions as oncofetal using prenatal versus postnatal Evo-Devo expression, and merge with junction annotations.
* `03-uniprot-domain-annotation.sh` annotate junctions to UniProt topological domains.
* `04-pfam-annotation.R` annotate junctions to Pfam functional domains.
* `05-domain-expression-filtering.R` merge junction annotations and retain junctions in genes with TPM >= 10.
* `util/other-functions.R` helper functions, including the control STAR junction cross-check.
* `util/add-tpm-values.R` helper function to append gene TPM values.

## Input files
From other modules (`analyses/`):
* `02-pbta-junction-processing/results/pbta-merged-norm-batch-corrected-junction-cts.parquet` batch-corrected PBTA junction CPMs.
* `02-pbta-junction-processing/results/junction-annot.tsv.gz` PBTA splice-junction annotations.
* `00-create-cohort-histologies/results/control-cohort-histologies.tsv` control cohort samples; the reference cohort samples' STAR junctions are used for the control STAR junction cross-check.
* `01-ctrl-rmats-processing/results/star-fill-diagnostics/` per-sample STAR scale factors and `evodevo-brain-prenatal-week-binned-metadata.tsv` Evo-Devo groups, used by `00-make-star-only-ctrl-matrices.R`.
* `01-ctrl-rmats-processing/results/` mean and SD junction CPM matrices (`-ct-mat.parquet` / `-sd-mat.parquet`) for:
  * GTEx (`gtex-brain-merged-norm-junction-*`);
  * postnatal Evo-Devo collapsed to forebrain/hindbrain (`evodevo-merged-postnatal-norm-junction-*`);
  * normal pediatric brain (`normal-pedbrain-merged-norm-junction-*`);
  * postnatal Evo-Devo by region and stage (`evodevo-merged-postnatal-stage-norm-junction-*`); and
  * prenatal Evo-Devo by region and week bin, mean only (`evodevo-merged-prenatal-week-binned-norm-junction-ct-mat.parquet`).

From `data/` (see `download_data.sh`):
* `SJ.merged.control-cohort.parquet` normal brain STAR junction counts, used for STAR-derived control CPMs and the control STAR junction cross-check.
* `histologies.tsv`, `ped-normal-brain-histologies.tsv` and `{gtex,evodevo,normal_ped_brain}_input_read_counts.tsv` control groups and rMATS input read counts for the STAR-derived control CPMs.
* `../../data/reference/gencode.v50.primary_assembly.annotation.gtf.gz` GENCODE v50 annotation, used by `03-uniprot-domain-annotation.sh` to restrict junctions to protein-coding CDS.
* `../../data/reference/unipLocExtra.hg38.col.txt`, `../../data/reference/unipLocTransMemb.hg38.col.txt`, `../../data/reference/unipLocCytopl.hg38.col.txt` UniProt topological domain coordinates.
* `pbta_gene-expression-rsem-tpm-collapsed.parquet` PBTA gene expression (TPM).

## Output files
Columns of `tumor-enriched-oncofetal-splice-junctions.tsv.gz` include `junction`, `sample_id`, `junction_count`, `junction_cpm`, `boundary`, `criteria`, `junction_preference` (`Tumor-enriched` or `Oncofetal`), `min_cpm_fc_all`, `min_cpm_snr_all`, `max_mean_cpm_all` (missing only for `No ctrl expr` calls, which occur with rMATS-only controls), `max_prenatal_min_cpm_fc`, `max_prenatal_min_cpm_snr`, `oncofetal_prenatal_group`, and junction annotation columns (`strand`, `chr`, `up_jc_start`, `up_jc_end`, `down_jc_start`, `down_jc_end`, `geneSymbol`).

## Directory structure
```
.
├── 00-make-star-only-ctrl-matrices.R
├── 01-classify-tumor-enriched-junctions.R
├── 02-classify-oncofetal-junctions.R
├── 03-uniprot-domain-annotation.sh
├── 04-pfam-annotation.R
├── 05-domain-expression-filtering.R
├── README.md
├── results
│   ├── control-sj-matched-junctions.tsv.gz
│   ├── star-only-ctrl-matrices/
│   ├── tumor-enriched-junctions.parquet
│   ├── tumor-enriched-oncofetal-splice-junctions.bed
│   ├── tumor-enriched-oncofetal-splice-junctions-cds.bed
│   ├── tumor-enriched-oncofetal-splice-junctions.unipLocCytopl.bed
│   ├── tumor-enriched-oncofetal-splice-junctions.unipLocExtra.bed
│   ├── tumor-enriched-oncofetal-splice-junctions.unipLocTransMemb.bed
│   ├── tumor-enriched-oncofetal-splice-junctions-domain-anno.uniq.tsv
│   ├── tumor-enriched-oncofetal-splice-junctions-domain-expr-annotated.tsv.gz
│   ├── tumor-enriched-oncofetal-splice-junctions-pfam-annotated.tsv.gz
│   └── tumor-enriched-oncofetal-splice-junctions.tsv.gz
├── run_module.sh
└── util
    ├── add-tpm-values.R
    └── other-functions.R
```
