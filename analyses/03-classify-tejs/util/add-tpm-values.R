suppressPackageStartupMessages({
  library(tidyverse)
})


# Add gene TPM values to a junction data frame from a gene x sample matrix.
#
# rMATS assigns a junction to every gene whose annotation overlaps it, so
# gene_symbol can hold several comma-separated symbols (e.g. "DISC1,TSNAX-DISC1").
# Each symbol is looked up separately and gene_tpm is the highest TPM among a
# row's genes in that sample, so a row passes a TPM cutoff when any of its
# genes does. gene_tpm is NA when none of the row's genes is in the matrix.
add_TPM_values <- function(df, matrix) {
  # Ensure gene_symbol and sample_id columns exist in df
  if (!("gene_symbol" %in% names(df)) | !("sample_id" %in% names(df))) {
    stop("DataFrame must contain 'gene_symbol' and 'sample_id' as columns")
  }

  # Ensure rownames and colnames are properly set in the matrix
  if (is.null(rownames(matrix)) | is.null(colnames(matrix))) {
    stop("Matrix must have rownames and colnames set for gene_symbol and Sample_id, respectively")
  }

  # One row per (gene_symbol string, individual gene)
  symbol_genes <- df %>%
    distinct(gene_symbol) %>%
    dplyr::filter(!is.na(gene_symbol)) %>%
    dplyr::mutate(gene = strsplit(gene_symbol, ",", fixed = TRUE)) %>%
    unnest(gene) %>%
    dplyr::mutate(gene = str_trim(gene)) %>%
    distinct()

  expr_df <- matrix %>%
    as.data.frame() %>%
    rownames_to_column("gene") %>%
    dplyr::filter(gene %in% symbol_genes$gene) %>%
    pivot_longer(-gene, names_to = "sample_id",
                 values_to = "gene_tpm") %>%
    dplyr::filter(!is.na(gene_tpm))

  # Highest TPM among each gene_symbol string's genes, per sample
  symbol_tpm_df <- symbol_genes %>%
    inner_join(expr_df, by = "gene", relationship = "many-to-many") %>%
    dplyr::group_by(gene_symbol, sample_id) %>%
    dplyr::summarise(gene_tpm = max(gene_tpm), .groups = "drop")

  df %>%
    left_join(symbol_tpm_df,
              by = c("sample_id", "gene_symbol"))
}
