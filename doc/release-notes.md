# release notes

Releases are numbered for this repository from v1, in the `pbta-tumor-enriched-junctions` bucket folder. The first two were first published under the numbers of the private repository they came from:

| Release | First published as |
|---|---|
| v1 | `splicing-neoepitopes/v13` |
| v2 | `splicing-neoepitopes/v14` |

## current release (v3)
- Data release date: 2027-01-04
- OpenPedCan data release date: 2024-03-01 (v15)
- status: available

This release has only the files that the analysis modules in this repository read, and no qs2 or rds files.

Converted files (same rows and values as in v2):
* `{pbta,gtex,evodevo,normal_ped_brain,brain_cell_type}-rmats_merged_raw_{SE,RI,A3SS,A5SS}.parquet`; merged raw rMATS output. Replaces the `.qs2` files from v2. Only has the columns that the analysis modules read; the files with all columns are in v2.
* `pbta_gene-expression-rsem-tpm-collapsed.parquet`; PBTA gene-level RSEM TPM matrix. Replaces the `.rds` file from v2; gene symbols are now in a `gene_symbol` column instead of row names.
* `SJ.merged.control-cohort.parquet`; STAR junction counts for normal brain control cohort samples. Replaces the `.tsv.gz` file from v2.

Reduced files (same rows and values as in v2):
* `depmap-chla-atrt-cell-lines-rmats_merged_raw_{SE,RI,A3SS,A5SS}.parquet`; merged raw rMATS output for the DepMap and CHLA cell lines. Only has the columns that the analysis modules read; the files with all columns are in v2.

The merged rMATS files are only needed to rerun modules 01 and 02, so `download_data.sh` skips them unless it is run with `--rmats`.

Moved files:
* `unipLoc{Cytopl,Extra,TransMemb}.hg38.col.txt`; UniProt domain coordinates. Now in the `reference` bucket folder, which is the same for every release, and downloaded to `data/reference/`.

Removed files (not used by any analysis module; still available in v2):
* `consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_autosomes.tsv.gz`
* `consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_x_and_y.tsv.gz`
* `cptac-protein-imputed-phospho-expression-log2-ratio.tsv.gz`
* `cptac-protein-imputed-prot-expression-abundance.tsv.gz`
* `depmap-chla-atrt-cell-lines-fusion-annoFuse.parquet`
* `depmap-chla-atrt-cell-lines-fusion-arriba.parquet`
* `depmap-chla-atrt-cell-lines-fusion-starfusion.parquet`
* `depmap-chla-atrt-cell-lines-gene-counts-rsem-expected_count-collapsed.parquet`
* `depmap-chla-atrt-cell-lines-gene-expression-rsem-tpm-collapsed.parquet`
* `depmap-chla-atrt-cell-lines-rmats_merged_raw_MXE.parquet`
* `depmap-chla-atrt-cell-lines-rna-isoform-expression-rsem-tpm.parquet`
* `evodevo_gene-expression-rsem-tpm-collapsed.all.rds`
* `evodevo_rna-isoform-expression-rsem-tpm.rds`
* `gbm-protein-imputed-phospho-expression-abundance.tsv.gz`
* `gbm-protein-imputed-prot-expression-abundance.tsv.gz`
* `gtex-harmonized-gene-expression-rsem-tpm-collapsed.brain-under40.rds`
* `gtex-harmonized-isoform-expression-rsem-tpm.rds`
* `hope-protein-imputed-phospho-expression-abundance.tsv.gz`
* `hope-protein-imputed-prot-expression-abundance.tsv.gz`
* `independent-specimens.methyl.primary-plus.eachcohort.tsv`
* `independent-specimens.methyl.primary-plus.tsv`
* `independent-specimens.methyl.primary.eachcohort.tsv`
* `independent-specimens.methyl.primary.tsv`
* `independent-specimens.methyl.relapse.eachcohort.tsv`
* `independent-specimens.methyl.relapse.tsv`
* `independent-specimens.rnaseq.primary-pre-release.tsv`
* `independent-specimens.rnaseq.relapse-pre-release.tsv`
* `independent-specimens.rnaseqpanel.primary-plus.eachcohort.tsv`
* `independent-specimens.rnaseqpanel.primary-plus.tsv`
* `independent-specimens.rnaseqpanel.primary.eachcohort.tsv`
* `independent-specimens.rnaseqpanel.primary.tsv`
* `independent-specimens.rnaseqpanel.relapse.eachcohort.tsv`
* `independent-specimens.rnaseqpanel.relapse.tsv`
* `independent-specimens.wgs.primary-plus.eachcohort.tsv`
* `independent-specimens.wgs.primary-plus.tsv`
* `independent-specimens.wgs.primary.eachcohort.tsv`
* `independent-specimens.wgs.primary.tsv`
* `independent-specimens.wgs.relapse.eachcohort.tsv`
* `independent-specimens.wgs.relapse.tsv`
* `independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wgs.tsv`
* `independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wxs.tsv`
* `independent-specimens.wgswxspanel.primary-plus.prefer.wgs.tsv`
* `independent-specimens.wgswxspanel.primary-plus.prefer.wxs.tsv`
* `independent-specimens.wgswxspanel.primary.eachcohort.prefer.wgs.tsv`
* `independent-specimens.wgswxspanel.primary.eachcohort.prefer.wxs.tsv`
* `independent-specimens.wgswxspanel.primary.prefer.wgs.tsv`
* `independent-specimens.wgswxspanel.primary.prefer.wxs.tsv`
* `independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wgs.tsv`
* `independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wxs.tsv`
* `independent-specimens.wgswxspanel.relapse.prefer.wgs.tsv`
* `independent-specimens.wgswxspanel.relapse.prefer.wxs.tsv`
* `long-read-RNAseq.zip`
* `normal-brain-isoform-expression-rsem-tpm.rds`
* `normal-brain.gene-expression-rsem-tpm-collapsed.all.rds`
* `pbta-gene-expr-log2-tpm-combat-corrected.qs2`
* `pbta-isoform-expr-log2-tpm-combat-corrected.qs2`
* `rna-isoform-expression-rsem-tpm.rds`
* `snv-consensus-plus-hotspots.maf.tsv.gz`
* `snv-mutation-tmb-all.tsv`
* `snv-mutation-tmb-coding.tsv`
* `snv-mutect2-tumor-only-plus-hotspots.maf.tsv.gz`
* `tumor-enriched-oncofetal-diff-splice-junctions.qs2`
* `tumor-enriched-oncofetal-junction-diff-splice-event-annotation.tsv.gz`

```
v3
.
├── GSE73721-normal-histologies.tsv
├── SJ.merged.control-cohort.parquet
├── brain_cell_type-rmats_merged_raw_A3SS.parquet
├── brain_cell_type-rmats_merged_raw_A5SS.parquet
├── brain_cell_type-rmats_merged_raw_RI.parquet
├── brain_cell_type-rmats_merged_raw_SE.parquet
├── brain_cell_type_input_read_counts.tsv
├── depmap-chla-atrt-cell-lines-rmats_merged_raw_A3SS.parquet
├── depmap-chla-atrt-cell-lines-rmats_merged_raw_A5SS.parquet
├── depmap-chla-atrt-cell-lines-rmats_merged_raw_RI.parquet
├── depmap-chla-atrt-cell-lines-rmats_merged_raw_SE.parquet
├── depmap-chla-atrt-cell-lines_input_read_counts.tsv
├── depmap-rna-metadata.tsv
├── evodevo-histologies.tsv
├── evodevo-rmats_merged_raw_A3SS.parquet
├── evodevo-rmats_merged_raw_A5SS.parquet
├── evodevo-rmats_merged_raw_RI.parquet
├── evodevo-rmats_merged_raw_SE.parquet
├── evodevo_input_read_counts.tsv
├── gtex-rmats_merged_raw_A3SS.parquet
├── gtex-rmats_merged_raw_A5SS.parquet
├── gtex-rmats_merged_raw_RI.parquet
├── gtex-rmats_merged_raw_SE.parquet
├── gtex_input_read_counts.tsv
├── histologies.tsv
├── independent-specimens.rnaseq.primary-plus-pre-release.tsv
├── md5sum.txt
├── normal_ped_brain-rmats_merged_raw_A3SS.parquet
├── normal_ped_brain-rmats_merged_raw_A5SS.parquet
├── normal_ped_brain-rmats_merged_raw_RI.parquet
├── normal_ped_brain-rmats_merged_raw_SE.parquet
├── normal_ped_brain_input_read_counts.tsv
├── pbta-rmats_merged_raw_A3SS.parquet
├── pbta-rmats_merged_raw_A5SS.parquet
├── pbta-rmats_merged_raw_RI.parquet
├── pbta-rmats_merged_raw_SE.parquet
├── pbta_gene-expression-rsem-tpm-collapsed.parquet
├── pbta_input_read_counts.tsv
├── ped-normal-brain-histologies.tsv
└── release-notes.md
```


## archived release (v2)
- Data release date: 2026-12-22
- OpenPedCan data release date: 2024-03-01 (v15)
- status: available

New files: 
* `depmap-chla-atrt-cell-lines-rmats_merged_raw_{A3SS,A5SS,MXE,RI,SE}.parquet`; merged raw rMATS output, one file per splicing case. Replaces `depmap-splice-events-rmats.tsv.gz` from v1.
* `depmap-chla-atrt-cell-lines-gene-expression-rsem-tpm-collapsed.parquet`; gene-level RSEM TPM matrix. Replaces `depmap-gene-expression-rsem-tpm-collapsed.rds` from v1.
* `depmap-chla-atrt-cell-lines-gene-counts-rsem-expected_count-collapsed.parquet`; gene-level RSEM expected count matrix
* `depmap-chla-atrt-cell-lines-rna-isoform-expression-rsem-tpm.parquet`; isoform-level RSEM TPM matrix. Replaces `depmap-rna-isoform-expression-rsem-tpm.rds` from v1.
* `depmap-chla-atrt-cell-lines-fusion-{annoFuse,arriba,starfusion}.parquet`; annoFuse, Arriba, and STAR-Fusion fusion calls
* `depmap-chla-atrt-cell-lines_input_read_counts.tsv`; number of reads used per sample

Removed files: 
* `depmap-splice-events-rmats.tsv.gz`
* `depmap-gene-expression-rsem-tpm-collapsed.rds`
* `depmap-rna-isoform-expression-rsem-tpm.rds`

```
v2
.
├── GSE73721-normal-histologies.tsv
├── brain_cell_type-rmats_merged_raw_A3SS.qs2
├── brain_cell_type-rmats_merged_raw_A5SS.qs2
├── brain_cell_type-rmats_merged_raw_RI.qs2
├── brain_cell_type-rmats_merged_raw_SE.qs2
├── brain_cell_type_input_read_counts.tsv
├── consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_autosomes.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_x_and_y.tsv.gz
├── cptac-protein-imputed-phospho-expression-log2-ratio.tsv.gz
├── cptac-protein-imputed-prot-expression-abundance.tsv.gz
├── depmap-chla-atrt-cell-lines-fusion-annoFuse.parquet
├── depmap-chla-atrt-cell-lines-fusion-arriba.parquet
├── depmap-chla-atrt-cell-lines-fusion-starfusion.parquet
├── depmap-chla-atrt-cell-lines-gene-counts-rsem-expected_count-collapsed.parquet
├── depmap-chla-atrt-cell-lines-gene-expression-rsem-tpm-collapsed.parquet
├── depmap-chla-atrt-cell-lines_input_read_counts.tsv
├── depmap-chla-atrt-cell-lines-rmats_merged_raw_A3SS.parquet
├── depmap-chla-atrt-cell-lines-rmats_merged_raw_A5SS.parquet
├── depmap-chla-atrt-cell-lines-rmats_merged_raw_MXE.parquet
├── depmap-chla-atrt-cell-lines-rmats_merged_raw_RI.parquet
├── depmap-chla-atrt-cell-lines-rmats_merged_raw_SE.parquet
├── depmap-chla-atrt-cell-lines-rna-isoform-expression-rsem-tpm.parquet
├── depmap-rna-metadata.tsv
├── evodevo-histologies.tsv
├── evodevo-rmats_merged_raw_A3SS.qs2
├── evodevo-rmats_merged_raw_A5SS.qs2
├── evodevo-rmats_merged_raw_RI.qs2
├── evodevo-rmats_merged_raw_SE.qs2
├── evodevo_gene-expression-rsem-tpm-collapsed.all.rds
├── evodevo_input_read_counts.tsv
├── evodevo_rna-isoform-expression-rsem-tpm.rds
├── gbm-protein-imputed-phospho-expression-abundance.tsv.gz
├── gbm-protein-imputed-prot-expression-abundance.tsv.gz
├── gtex-harmonized-gene-expression-rsem-tpm-collapsed.brain-under40.rds
├── gtex-harmonized-isoform-expression-rsem-tpm.rds
├── gtex-rmats_merged_raw_A3SS.qs2
├── gtex-rmats_merged_raw_A5SS.qs2
├── gtex-rmats_merged_raw_RI.qs2
├── gtex-rmats_merged_raw_SE.qs2
├── gtex_input_read_counts.tsv
├── histologies.tsv
├── hope-protein-imputed-phospho-expression-abundance.tsv.gz
├── hope-protein-imputed-prot-expression-abundance.tsv.gz
├── independent-specimens.methyl.primary-plus.eachcohort.tsv
├── independent-specimens.methyl.primary-plus.tsv
├── independent-specimens.methyl.primary.eachcohort.tsv
├── independent-specimens.methyl.primary.tsv
├── independent-specimens.methyl.relapse.eachcohort.tsv
├── independent-specimens.methyl.relapse.tsv
├── independent-specimens.rnaseq.primary-plus-pre-release.tsv
├── independent-specimens.rnaseq.primary-pre-release.tsv
├── independent-specimens.rnaseq.relapse-pre-release.tsv
├── independent-specimens.rnaseqpanel.primary-plus.eachcohort.tsv
├── independent-specimens.rnaseqpanel.primary-plus.tsv
├── independent-specimens.rnaseqpanel.primary.eachcohort.tsv
├── independent-specimens.rnaseqpanel.primary.tsv
├── independent-specimens.rnaseqpanel.relapse.eachcohort.tsv
├── independent-specimens.rnaseqpanel.relapse.tsv
├── independent-specimens.wgs.primary-plus.eachcohort.tsv
├── independent-specimens.wgs.primary-plus.tsv
├── independent-specimens.wgs.primary.eachcohort.tsv
├── independent-specimens.wgs.primary.tsv
├── independent-specimens.wgs.relapse.eachcohort.tsv
├── independent-specimens.wgs.relapse.tsv
├── independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary-plus.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary-plus.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wxs.tsv
├── long-read-RNAseq.zip
├── md5sum.txt
├── normal-brain-isoform-expression-rsem-tpm.rds
├── normal-brain.gene-expression-rsem-tpm-collapsed.all.rds
├── normal_ped_brain-rmats_merged_raw_A3SS.qs2
├── normal_ped_brain-rmats_merged_raw_A5SS.qs2
├── normal_ped_brain-rmats_merged_raw_RI.qs2
├── normal_ped_brain-rmats_merged_raw_SE.qs2
├── normal_ped_brain_input_read_counts.tsv
├── pbta-gene-expr-log2-tpm-combat-corrected.qs2
├── pbta-isoform-expr-log2-tpm-combat-corrected.qs2
├── pbta-rmats_merged_raw_A3SS.qs2
├── pbta-rmats_merged_raw_A5SS.qs2
├── pbta-rmats_merged_raw_RI.qs2
├── pbta-rmats_merged_raw_SE.qs2
├── pbta_gene-expression-rsem-tpm-collapsed.rds
├── pbta_input_read_counts.tsv
├── ped-normal-brain-histologies.tsv
├── release-notes.md
├── rna-isoform-expression-rsem-tpm.rds
├── SJ.merged.control-cohort.tsv.gz
├── snv-consensus-plus-hotspots.maf.tsv.gz
├── snv-mutation-tmb-all.tsv
├── snv-mutation-tmb-coding.tsv
├── snv-mutect2-tumor-only-plus-hotspots.maf.tsv.gz
├── tumor-enriched-oncofetal-diff-splice-junctions.qs2
├── tumor-enriched-oncofetal-junction-diff-splice-event-annotation.tsv.gz
├── unipLocCytopl.hg38.col.txt
├── unipLocExtra.hg38.col.txt
└── unipLocTransMemb.hg38.col.txt
```


## archived release (v1)
- Data release date: 2026-09-04
- OpenPedCan data release date: 2024-03-01 (v15)
- status: available

New files: 
* `depmap-splice-events-rmats.tsv.gz`
* `depmap-gene-expression-rsem-tpm-collapsed.rds`
* `depmap-rna-isoform-expression-rsem-tpm.rds`
* `depmap-rna-metadata.tsv`; depmap RNA-seq sample metadata with Bioassay IDs
* `SJ.merged.control-cohort.tsv.gz`; STAR junction counts, filtered for normal brain control cohort samples

```
v1
.
├── GSE73721-normal-histologies.tsv
├── brain_cell_type-rmats_merged_raw_A3SS.qs2
├── brain_cell_type-rmats_merged_raw_A5SS.qs2
├── brain_cell_type-rmats_merged_raw_RI.qs2
├── brain_cell_type-rmats_merged_raw_SE.qs2
├── brain_cell_type_input_read_counts.tsv
├── consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_autosomes.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_x_and_y.tsv.gz
├── cptac-protein-imputed-phospho-expression-log2-ratio.tsv.gz
├── cptac-protein-imputed-prot-expression-abundance.tsv.gz
├── depmap-gene-expression-rsem-tpm-collapsed.rds
├── depmap-rna-isoform-expression-rsem-tpm.rds
├── depmap-rna-metadata.tsv
├── depmap-splice-events-rmats.tsv.gz
├── evodevo-histologies.tsv
├── evodevo-rmats_merged_raw_A3SS.qs2
├── evodevo-rmats_merged_raw_A5SS.qs2
├── evodevo-rmats_merged_raw_RI.qs2
├── evodevo-rmats_merged_raw_SE.qs2
├── evodevo_gene-expression-rsem-tpm-collapsed.all.rds
├── evodevo_input_read_counts.tsv
├── evodevo_rna-isoform-expression-rsem-tpm.rds
├── gbm-protein-imputed-phospho-expression-abundance.tsv.gz
├── gbm-protein-imputed-prot-expression-abundance.tsv.gz
├── gtex-harmonized-gene-expression-rsem-tpm-collapsed.brain-under40.rds
├── gtex-harmonized-isoform-expression-rsem-tpm.rds
├── gtex-rmats_merged_raw_A3SS.qs2
├── gtex-rmats_merged_raw_A5SS.qs2
├── gtex-rmats_merged_raw_RI.qs2
├── gtex-rmats_merged_raw_SE.qs2
├── gtex_input_read_counts.tsv
├── histologies.tsv
├── hope-protein-imputed-phospho-expression-abundance.tsv.gz
├── hope-protein-imputed-prot-expression-abundance.tsv.gz
├── independent-specimens.methyl.primary-plus.eachcohort.tsv
├── independent-specimens.methyl.primary-plus.tsv
├── independent-specimens.methyl.primary.eachcohort.tsv
├── independent-specimens.methyl.primary.tsv
├── independent-specimens.methyl.relapse.eachcohort.tsv
├── independent-specimens.methyl.relapse.tsv
├── independent-specimens.rnaseq.primary-plus-pre-release.tsv
├── independent-specimens.rnaseq.primary-pre-release.tsv
├── independent-specimens.rnaseq.relapse-pre-release.tsv
├── independent-specimens.rnaseqpanel.primary-plus.eachcohort.tsv
├── independent-specimens.rnaseqpanel.primary-plus.tsv
├── independent-specimens.rnaseqpanel.primary.eachcohort.tsv
├── independent-specimens.rnaseqpanel.primary.tsv
├── independent-specimens.rnaseqpanel.relapse.eachcohort.tsv
├── independent-specimens.rnaseqpanel.relapse.tsv
├── independent-specimens.wgs.primary-plus.eachcohort.tsv
├── independent-specimens.wgs.primary-plus.tsv
├── independent-specimens.wgs.primary.eachcohort.tsv
├── independent-specimens.wgs.primary.tsv
├── independent-specimens.wgs.relapse.eachcohort.tsv
├── independent-specimens.wgs.relapse.tsv
├── independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary-plus.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary-plus.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wxs.tsv
├── long-read-RNAseq.zip
├── md5sum.txt
├── normal-brain-isoform-expression-rsem-tpm.rds
├── normal-brain.gene-expression-rsem-tpm-collapsed.all.rds
├── normal_ped_brain-rmats_merged_raw_A3SS.qs2
├── normal_ped_brain-rmats_merged_raw_A5SS.qs2
├── normal_ped_brain-rmats_merged_raw_RI.qs2
├── normal_ped_brain-rmats_merged_raw_SE.qs2
├── normal_ped_brain_input_read_counts.tsv
├── pbta-gene-expr-log2-tpm-combat-corrected.qs2
├── pbta-isoform-expr-log2-tpm-combat-corrected.qs2
├── pbta-rmats_merged_raw_A3SS.qs2
├── pbta-rmats_merged_raw_A5SS.qs2
├── pbta-rmats_merged_raw_RI.qs2
├── pbta-rmats_merged_raw_SE.qs2
├── pbta_gene-expression-rsem-tpm-collapsed.rds
├── pbta_input_read_counts.tsv
├── ped-normal-brain-histologies.tsv
├── release-notes.md
├── rna-isoform-expression-rsem-tpm.rds
├── SJ.merged.control-cohort.tsv.gz
├── snv-consensus-plus-hotspots.maf.tsv.gz
├── snv-mutation-tmb-all.tsv
├── snv-mutation-tmb-coding.tsv
├── snv-mutect2-tumor-only-plus-hotspots.maf.tsv.gz
├── tumor-enriched-oncofetal-diff-splice-junctions.qs2
├── tumor-enriched-oncofetal-junction-diff-splice-event-annotation.tsv.gz
├── unipLocCytopl.hg38.col.txt
├── unipLocExtra.hg38.col.txt
└── unipLocTransMemb.hg38.col.txt
```
