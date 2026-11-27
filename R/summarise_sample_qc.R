summarise_sample_qc <- function(long_data) {
  by_sample <- split(long_data, long_data$sample_id, drop = TRUE)
  
  rows <- lapply(by_sample, function(x) {
    intensity <- x$intensity
    n_zero <- sum(intensity == 0, na.rm = TRUE)
    
    data.frame(
      sample_id = x$sample_id[1],
      condition = x$condition[1],
      total = length(intensity),
      positive = sum(intensity > 0, na.rm = TRUE),
      zero = n_zero,
      negative = sum(intensity < 0, na.rm = TRUE),
      missing = sum(is.na(intensity)),
      zero_pct = round(100 * n_zero / length(intensity), 1)
    )
  })
  
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}