# Run from the project root.
# Source: Zhang et al. (2017), via the DEP example dataset.
revision <- "b425d8d0db67b15df4b8bcf87729ef0bf5800256"
data_url <- paste0("https://raw.githubusercontent.com/arnesmits/DEP/",
                   revision, "/data/")

read_example <- function(name) {
  path <- tempfile(fileext = ".rda")
  on.exit(unlink(path))
  download.file(paste0(data_url, name, ".rda"), path, mode = "wb")
  
  objects <- new.env()
  load(path, envir = objects)
  get(name, envir = objects, inherits = FALSE)
}

proteins <- read_example("UbiLength")
samples <- read_example("UbiLength_ExpDesign")

stopifnot(
  nrow(proteins) == 3006L,
  nrow(samples) == 12L,
  all(c("label", "condition", "replicate") %in% names(samples))
)

output_dir <- file.path("data", "example")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(proteins, file.path(output_dir, "protein_quantification.csv"),
          row.names = FALSE)
write.csv(samples, file.path(output_dir, "sample_metadata.csv"),
          row.names = FALSE)

message("Saved 3,006 protein groups and 12 samples to data/example/")