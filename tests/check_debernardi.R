# Run from the project root:
# Rscript tests/check_debernardi.R "/path/to/Debernardi_2020_S1.xlsx"
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, file.exists(args[1]))
upload <- data.frame(name = basename(args[1]), datapath = normalizePath(args[1]))
app <- new.env()
for (path in list.files("R", pattern = "[.]R$", full.names = TRUE)) sys.source(path, app)
sys.source("app.R", app)

shiny::testServer(app$server, {
  session$setInputs(quant_format = "rows", long_file = upload, long_file_sheet = "SAMPLES")
  diagnosis <- grep("^Diagnosis \\(", names(raw_long()), value = TRUE)
  stopifnot(length(diagnosis) == 1L)
  markers <- c("LYVE1", "REG1B", "TFF1")
  session$setInputs(row_sample = "Sample ID", row_condition = diagnosis,
                    row_markers = paste(markers, "ng/ml"), row_footer = 5,
                    use_group_labels = TRUE, gene = "LYVE1", input_scale = "raw",
                    plot_scale = "asis", measure = "")
  data <- long_data()
  samples <- unique(data[c("sample_id", "condition")])
  s1 <- data[data$sample_id == "S1", ]
  stopifnot(nrow(data) == 1770L, nrow(samples) == 590L,
            !anyDuplicated(data[c("sample_id", "protein_id")]),
            identical(as.integer(table(samples$condition)[c("Control", "Benign", "PDAC")]),
                      c(183L, 208L, 199L)),
            isTRUE(all.equal(s1$intensity[match(markers, s1$gene_name)],
                             c(0.8932192, 52.94884, 654.282174))),
            length(abundance_display()$y) == 590L,
            grepl("ng/ml", abundance_display()$axis, fixed = TRUE))
  counts <- as.integer(regmatches(output$import_summary, gregexpr("[0-9]+", output$import_summary))[[1]])
  stopifnot(identical(counts, c(590L, 3L, 1770L, sum(is.na(data$intensity)))))
  qc <- sample_qc()
  exported <- output$export_long
  session$setInputs(quant_format = "long",
                    long_file = data.frame(name = "export.csv", datapath = exported))
  for (field in names(data)) {
    do.call(session$setInputs, setNames(list(field), paste0("long_col_", field)))
  }
  stopifnot(isTRUE(all.equal(data, long_data(), check.attributes = FALSE)),
            isTRUE(all.equal(qc, sample_qc(), check.attributes = FALSE)))
})
message("PASS: Excel import, group labels, concentration units and CSV round trip")
