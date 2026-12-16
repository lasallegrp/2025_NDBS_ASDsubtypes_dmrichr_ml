# Load required packages
library(bsseq)
library(BiocParallel)

DMRichR_dir <- "/Users/alexi/Documents/github/2025_NDBS_ASDsubtypes_dmrichr_ml/tests/results/DMRichR"

DMRichR_sub_dir <- list.dirs(path = DMRichR_dir, full.names = TRUE, recursive = TRUE)

Bsseq_files <- list.files(path = DMRichR_sub_dir, pattern = "bs_filtered.rda", full.names = TRUE)

#matched_dirs <- DMRichR_sub_dir[grepl("bs_filtered.rda", basename(DMRichR_sub_dir))]

for (num in seq_along(Bsseq_files)) {
  # Load the bsseq object
  message("Loading bsseq object for comparison: ", basename(dirname(Bsseq_files[num])), "\n")
  target_dir <- dirname(Bsseq_files[num])
  setwd(target_dir)
  print(paste0("Processing comparison: ", basename(Bsseq_files[num])))
  load("bs_filtered.rda")

  # Get list of chromosomes
  message("Extracting chromosome list for comparison: ", basename(dirname(Bsseq_files[num])), "\n")
  chromosomes <- unique(as.character(seqnames(bs.filtered)))
  message("Chromosomes to process: ", paste(chromosomes, collapse = ", "), "\n")
  
  # Determine number of cores from SLURM
  n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = 1))
  message("Using ", n_cores, " cores for parallel smoothing.\n")
  bp_outer <- BiocParallel::MulticoreParam(workers = n_cores)
  
  # Smooth chromosomes in parallel
  message("Starting smoothing for each chromosome for comparison: ", basename(dirname(Bsseq_files[num])), "\n")
  smoothed_list <- BiocParallel::bplapply(chromosomes, function(chr) {
      message("Smoothing: ", chr)
      bs_chr <- bs.filtered[seqnames(bs.filtered) == chr, ]
      BSmooth(bs_chr, verbose = TRUE, BPPARAM = BiocParallel::SerialParam())
  }, BPPARAM = bp_outer)
  
  # Assign names to the smoothed list
  message("Finished smoothing all chromosomes. Combining results for comparison: ", basename(dirname(Bsseq_files[num])), "\n")
  names(smoothed_list) <- chromosomes
  
  # Combine all smoothed results
  bs.filtered.smoothed <- do.call(rbind, smoothed_list)
  
  # Save the smoothed object
  message("Saving smoothed bsseq object for comparison: ", basename(dirname(Bsseq_files[num])), "\n")
  save(bs.filtered.smoothed, file = "bs_filtered_smoothed.rda")
}
# Load the bsseq object
message("Loading bsseq object...\n")
load("bs_filtered.rda")

# Get list of chromosomes
message("Extracting chromosome list...\n")
chromosomes <- unique(as.character(seqnames(bs.filtered)))
message("Chromosomes to process: ", paste(chromosomes, collapse = ", "), "\n")

# Determine number of cores from SLURM
#n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = 1))
n_cores <- 4  # Set a default value for local testing
message("Using ", n_cores, " cores for parallel smoothing.\n")
bp_outer <- BiocParallel::MulticoreParam(workers = n_cores)

# Smooth chromosomes in parallel
message("Starting smoothing for each chromosome...\n")
smoothed_list <- BiocParallel::bplapply(chromosomes, function(chr) {
    message("Smoothing: ", chr)
    bs_chr <- bs.filtered[seqnames(bs.filtered) == chr, ]
    BSmooth(bs_chr, verbose = TRUE, BPPARAM = BiocParallel::SerialParam())
}, BPPARAM = bp_outer)

# Assign names to the smoothed list
message("Finished smoothing all chromosomes. Combining results...\n")
names(smoothed_list) <- chromosomes

# Combine all smoothed results
bs.filtered.smoothed <- do.call(rbind, smoothed_list)

# Save the smoothed object
message("Saving smoothed bsseq object...\n")
save(bs.filtered.smoothed, file = "bs_filtered_smoothed.rda")
message("Done! Smoothed object saved to bs_filtered_smoothed.rda\n")