# Convert MaxQuant LFQ columns to one row per protein group and sample.
reshape_maxquant <- function(proteins, samples) {
  stopifnot(
    all(c("Protein.IDs", "Gene.names") %in% names(proteins)),
    all(c("label", "condition", "replicate") %in% names(samples))
  )
  
  prefix <- "^LFQ[ .]intensity[ .]"
  lfq_cols <- grep(prefix, names(proteins), value = TRUE)
  sample_ids <- sub(prefix, "", lfq_cols)
  labels <- as.character(samples$label)
  
  if (!length(lfq_cols)) {
    stop("No LFQ intensity columns found.")
  }
  if (anyNA(labels) || any(!nzchar(trimws(labels))) ||
      anyDuplicated(labels) || anyDuplicated(sample_ids)) {
    stop("Each sample must have a unique, non-empty identifier.")
  }
  if (!setequal(sample_ids, labels)) {
    stop("LFQ sample names do not match the sample metadata.")
  }
  if (!all(vapply(proteins[lfq_cols], is.numeric, logical(1)))) {
    stop("LFQ intensity columns must contain numeric values.")
  }
  
  # Align metadata by sample ID even when the two files use different orders.
  metadata <- samples[match(sample_ids, labels), , drop = FALSE]
  n_proteins <- nrow(proteins)
  
  data.frame(
    protein_id = rep(proteins$Protein.IDs, times = length(lfq_cols)),
    gene_name  = rep(proteins$Gene.names, times = length(lfq_cols)),
    sample_id  = rep(sample_ids, each = n_proteins),
    condition  = rep(metadata$condition, each = n_proteins),
    replicate  = rep(metadata$replicate, each = n_proteins),
    intensity  = unlist(proteins[lfq_cols], use.names = FALSE)
  )
}