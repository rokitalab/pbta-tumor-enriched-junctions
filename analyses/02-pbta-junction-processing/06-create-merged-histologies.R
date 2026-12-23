## Merge PBTA cohort histologies with DepMap and CHLA cell line metadata
##
## Ryan Corbett
##
## Dec 2026

# The merged file has the cohort-histologies.tsv columns, plus the depmap_*
# annotation columns, for every sample in the -with-depmap-chla matrices written
# by 05-summarize-TEJs. Cell line fields with no source are NA.
#
# cohort-histologies.tsv is not changed. Use the merged file only where the cell
# lines should be included; modules that call TEJs must use the PBTA-only file.

suppressPackageStartupMessages(library(tidyverse))

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
hist_dir <- file.path(root_dir, "analyses", "00-create-cohort-histologies")
results_dir <- file.path(root_dir, "analyses", "02-pbta-junction-processing", "results")

# read as text so PBTA values are written back unchanged
read_text <- function(file) read_tsv(file, col_types = cols(.default = "c"))

cohort_hist <- read_text(file.path(hist_dir, "results", "cohort-histologies.tsv"))
cell_line_meta <- read_text(file.path(results_dir, "depmap-chla-sample-metadata.tsv"))
plot_mapping <- read_text(file.path(hist_dir, "input", "plot-mapping.tsv")) %>%
  dplyr::select(broad_histology, cancer_group, plot_group, plot_group_hex)

# Assign PBTA histology terms. DepMap does not give astrocytoma grade; these
# lines are grouped with high-grade glioma.
cell_line_hist <- cell_line_meta %>%
  dplyr::mutate(
    cancer_group = case_when(
      depmap_subtype %in% c("Glioblastoma", "Astrocytoma") ~ "High-grade glioma",
      depmap_subtype %in% c("Gliosarcoma", "Oligodendroglioma") ~ depmap_subtype,
      broad_group != "Glioma" ~ broad_group
    ),
    broad_histology = if_else(broad_group == "Glioma",
                              "Diffuse astrocytic and oligodendroglial tumor",
                              "Embryonal tumor")
  ) %>%
  left_join(plot_mapping, by = c("broad_histology", "cancer_group")) %>%
  dplyr::transmute(
    Kids_First_Biospecimen_ID = Bioassay_ID,
    cohort = source,
    cohort_participant_id = sample_name,
    sample_id = sample_name,
    sample_type,
    composition,
    pathology_free_text_diagnosis = depmap_subtype,
    # PBTA histologies call stranded total RNA libraries "stranded"
    RNA_library = if_else(RNA_library == "total RNA stranded", "stranded", RNA_library),
    is_independent_primary = "No",
    broad_histology,
    cancer_group,
    plot_group,
    plot_group_hex,
    broad_group,
    depmap_model_id,
    depmap_subtype,
    depmap_age_category
  )

if (anyNA(cell_line_hist$plot_group) ||
    !all(cell_line_hist$RNA_library %in% cohort_hist$RNA_library) ||
    !all(cell_line_hist$broad_group %in% cohort_hist$broad_group)) {
  stop("At least one cell line has a histology or library term not used in PBTA.")
}

merged_hist <- bind_rows(cohort_hist, cell_line_hist)
if (anyDuplicated(merged_hist$Kids_First_Biospecimen_ID)) {
  stop("Biospecimen IDs are not unique in the merged histologies.")
}

write_tsv(merged_hist,
          file.path(results_dir, "cohort-depmap-chla-histologies.tsv"))

sessionInfo()
