# Tumor-enriched junction summary analyses

Module authors: Ryan Corbett (@rjcorb)

This analysis module performs the following:

* Generates tumor-enriched splice junction (TEJ) summary plots and identifies recurrent TEJs in primary tumors by histology.
* Annotates TEJs to transcript isoforms and exons. 
* Generates CPM expression matrices for recurrent primary TEJs in all PBTA and control cohort samples. 
* Performs broad functional characterization of TEJs

## Usage
### script to run analysis

```
bash run_module.sh
```

## Folder content
* `run_module.sh` shell script to run analysis
* `01-summary.Rmd`: Identify primary & recurrent TEJs in PBTA, and generate summary plots 
* `02-splice-site-annotation.Rmd`: Annotate all TEJs to transcript isoforms, exons, and introns when annotation exists. For TEJs rMATS assigns to several comma-separated genes, the annotation uses the gene with the highest mean TPM across the PBTA samples in which the TEJ is detected; the output `gene_symbol` is that gene and `gene_symbol_all` keeps the original rMATS symbols
* `03-create-recurrent-tej-cpm-matrix.R`: create PBTA TEJ CPM matrices (raw and ComBat-corrected), and `-with-depmap-chla` versions that add the DepMap and CHLA cell lines from `02-pbta-junction-processing`. `tej-depmap-chla-combat-status.tsv.gz` lists which TEJs were batch-corrected in each source
* `04-create-control-tej-cpm-matrix.R`: create control cohort TEJ CPM matrix, using control samples defined in `../00-create-cohort-histologies/results/control-cohort-histologies.tsv`. Reads the cohort-filtered control rMATS parquet files written by `01-ctrl-rmats-processing` (`results/ctrl-cohort-filtered-rmats/`), so module 01 must be run first. Values rMATS did not report are filled from STAR unique junction reads (`../../data/SJ.merged.control-cohort.parquet`), using module 01's fill function and per-sample scale factors (`results/star-fill-diagnostics/`); samples with no STAR reads get 0. Every recurrent TEJ has a row. Retained-intron TEJs cannot be filled from STAR and are `NA` where rMATS reported no value. Set `CTRL_CPM_STAR_FILL=FALSE` for an rMATS-only matrix
* `05-tej-functional-summary.Rmd`: assess number of TEJs associated with protein pfam and extracellular domains. 
* `06-generate-tej-psi-matrix.Rmd`: extract PSIs for all TEJ-associated splice events and save as matrix. A3SS/A5SS PSIs are long / (long + short) from the rMATS junction counts, as in `04-tej-differential-splicing`. Also saves a `-with-depmap-chla` version; PSIs are not batch-corrected. 


## Directory structure
```
.
├── 01-summary.Rmd
├── 01-summary.nb.html
├── 02-splice-site-annotation.Rmd
├── 02-splice-site-annotation.nb.html
├── 03-create-recurrent-tej-cpm-matrix.R
├── 04-create-control-tej-cpm-matrix.R
├── 05-tej-functional-summary.Rmd
├── 05-tej-functional-summary.nb.html
├── 06-generate-tej-psi-matrix.Rmd
├── 06-generate-tej-psi-matrix.html
├── README.md
├── input
│   └── uniprotkb_organism_id_9606_AND_reviewed_2025_06_18.txt
├── plots
│   ├── ATRT-recurrent-ec-tejs-by-gene.pdf
│   ├── CNSemb-recurrent-ec-tejs-by-gene.pdf
│   ├── CPT-recurrent-ec-tejs-by-gene.pdf
│   ├── CRANIO-recurrent-ec-tejs-by-gene.pdf
│   ├── DMG-recurrent-ec-tejs-by-gene.pdf
│   ├── EPN-recurrent-ec-tejs-by-gene.pdf
│   ├── GCT-recurrent-ec-tejs-by-gene.pdf
│   ├── GNT-recurrent-ec-tejs-by-gene.pdf
│   ├── HGG-recurrent-ec-tejs-by-gene.pdf
│   ├── LGG-recurrent-ec-tejs-by-gene.pdf
│   ├── MB-recurrent-ec-tejs-by-gene.pdf
│   ├── MES-recurrent-ec-tejs-by-gene.pdf
│   ├── MNG-recurrent-ec-tejs-by-gene.pdf
│   ├── NFP-recurrent-ec-tejs-by-gene.pdf
│   ├── NNT-recurrent-ec-tejs-by-gene.pdf
│   ├── OLIGO-recurrent-ec-tejs-by-gene.pdf
│   ├── PB-recurrent-ec-tejs-by-gene.pdf
│   ├── Rare-recurrent-ec-tejs-by-gene.pdf
│   ├── SWN-recurrent-ec-tejs-by-gene.pdf
│   ├── atrt-hgg-recurrent-ec-tejs-by-gene.pdf
│   ├── recurrent-tej-n-by-sample-hist.pdf
│   ├── recurrent-tej-rna-library-bias.pdf
│   ├── tej-by-specificity-hist-barplot.pdf
│   ├── tej-n-by-consequence.pdf
│   ├── tej-n-by-hist-barplot.pdf
│   ├── tejs-by-event-type-hist-barplot.pdf
│   ├── tejs-by-junction-status-hist-barplot.pdf
│   └── total-tej-n-by-sample-hist.pdf
├── results
│   ├── recurrent-primary-tej-associated-splice-events.tsv
│   ├── recurrent-primary-tumor-enriched-oncofetal-splice-event-psis-with-depmap-chla.parquet
│   ├── recurrent-primary-tumor-enriched-oncofetal-splice-event-psis.parquet
│   ├── recurrent-primary-tumor-enriched-oncofetal-splice-junctions-annotated-domain-updated.tsv.gz
│   ├── recurrent-primary-tumor-enriched-oncofetal-splice-junctions-annotated.tsv.gz
│   ├── recurrent-primary-tumor-enriched-oncofetal-splice-junctions.tsv.gz
│   ├── recurrent-tej-rna-library-bias.tsv.gz
│   ├── tej-depmap-chla-combat-status.tsv.gz
│   ├── tumor-enriched-oncofetal-splice-junction-cpm-combat-corrected-with-depmap-chla.parquet
│   ├── tumor-enriched-oncofetal-splice-junction-cpm-combat-corrected.parquet
│   ├── tumor-enriched-oncofetal-splice-junction-cpm-ctrls.parquet
│   ├── tumor-enriched-oncofetal-splice-junction-cpm-with-depmap-chla.parquet
│   ├── tumor-enriched-oncofetal-splice-junction-cpm.parquet
│   └── tumor-enriched-oncofetal-splice-junctions-cohort-filtered.tsv.gz
├── run_module.sh
└── util
    ├── annotation_functions.R
    └── rmats-processing-functions.R
```