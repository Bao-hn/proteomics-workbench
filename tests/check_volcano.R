# Run from the project root with the original analysis_ready_table.csv as argument.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, file.exists(args[1]))
upload <- data.frame(name = basename(args[1]), datapath = normalizePath(args[1]))
app <- new.env()
for (path in list.files("R", pattern = "[.]R$", full.names = TRUE)) sys.source(path, app)
sys.source("app.R", app)

shiny::testServer(app$server, {
  session$setInputs(quant_format = "long", long_file = upload,
    long_col_protein_id = "Protein.Group", long_col_gene_name = "Genes",
    long_col_sample_id = "sample_name", long_col_condition = "condition",
    long_col_replicate = "replicate", long_col_intensity = "abundance_ppm",
    cell_scope = "RPE1", diff_source = "calculate", diff_scale = "raw",
    case_group = "Confluent", ref_group = "DMSO", contrast = "1")
  classes <- c("显著正向", "显著负向", "未达阈值")
  for (metric in c("padj", "p_value")) {
    session$setInputs(metric = metric)
    data <- volcano_data()
    csv <- read.csv(output$export_diff, fileEncoding = "UTF-8")
    counts <- as.integer(table(factor(csv$volcano_class, levels = classes)))
    expected <- if (metric == "padj") c(633L, 1475L, 6753L) else c(791L, 1745L, 6325L)
    stopifnot(nrow(csv) == 8861L, data$excluded == 0L,
              identical(csv$volcano_class, data$points$status),
              identical(counts, expected), all(csv$volcano_metric == metric))
    message(metric, " passed")
  }
})
