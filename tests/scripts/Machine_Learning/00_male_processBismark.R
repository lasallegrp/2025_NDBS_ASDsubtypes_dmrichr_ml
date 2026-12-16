library(DMRichR)
library(openxlsx)
library(dplyr)
library(digest)

# Load All Comparisons
DMRichR_dir <- "/Users/alexi/Documents/github/2025_NDBS_ASDsubtypes_dmrichr_ml/tests/results/DMRichR"

DMRichR_sub_dir <- list.dirs(path = DMRichR_dir, full.names = TRUE, recursive = TRUE)

matched_dirs <- DMRichR_sub_dir[grepl("_vs_", basename(DMRichR_sub_dir))]

for (num in seq_along(matched_dirs)) {
  #Load Cytosine Reports
  target_dir <- matched_dirs[num]
  setwd(target_dir)

  print(paste0("Processing comparison: ", basename(getwd())))
  print(paste0("Processing directory: ", getwd()))

  sample_info_files <- list.files(path = target_dir, pattern = "sample_info\\.xlsx$", full.names = TRUE)

  cpg_files <- list.files(path = target_dir, pattern = "*.CpG_report.txt.gz")
  #all_files <- list.files(full.names = TRUE)

  # Load metadata
  meta <- read.xlsx(sample_info_files[1], colNames = TRUE) %>%
    mutate_if(is.character, as.factor)

  files.idx <- pmatch(meta$Name, cpg_files)
  Bismark_files <- cpg_files[files.idx]
  # Run processBismark
  bs.filtered <- DMRichR::processBismark(
    files = Bismark_files,
    meta = meta,
    testCovariate = "Diagnosis",  # Your factor of interest
    adjustCovariate = NULL,
    matchCovariate = NULL,
    coverage = 2,  # Coverage similar to what was used during DMRichR analysis
    cores = 20,
    perGroup = 0.75,
    sexCheck = FALSE
  )

  # Save results
  save(bs.filtered, file = file.path(target_dir, "bs_filtered.rda"))
}
# write.csv(as.data.frame(bs.filtered), file = file.path(target_dir, "bs_filtered_table.csv"), row.names = FALSE)