# ============================================================================
# Which DMR list best predicts ASD in an independent test set?
#   DMR lists (features): LPA Subtype1, LPA Subtype2, Total ASD vs Neurotypical
#   Training samples: ALL females (Total ASD vs Neurotypical BSseq) for every list,
#     so the only thing that changes between runs is the DMR list.
#   Test samples: CHDS females
#   Models: Random Forest and linear SVM (caret)
# Author: Giovani Pimentel-Solorio (simplified rewrite)
# ============================================================================
#
# HOW TO USE / TROUBLESHOOT
#   1. Edit the SETTINGS block below.
#   2. Run everything down to "MAIN LOOP" once (loads packages, defines the
#      step functions, loads the test BSseq object).
#   3. To debug ONE subtype by hand, do not run the loop. Instead run:
#        subtype_info <- subtype_table[1, ]
#      and then run the lines inside the loop one at a time. After each step,
#      run the suggested check (dim(), table(), head()) to see where it breaks.

# ---- Load libraries --------------------------------------------------------
suppressPackageStartupMessages({
  library(bsseq)          # BSseq objects, getMeth()
  library(GenomicRanges)  # GRanges objects for DMR coordinates
  library(openxlsx)       # read/write Excel files
  library(caret)          # model training + cross-validation
  library(pROC)
  library(randomForest)
  library(kernlab)           # ROC curves and AUC
})


# ==== SETTINGS YOU CAN MODIFY ===============================================
results_root   <- "/Users/alexi/Documents/github/2025_NDBS_ASDsubtypes_dmrichr_ml/tests/results"
comparison_dir <- file.path(results_root, "DMRichR/males/ASD_neurotypical_comparisons")

# Training samples: the same for every DMR list (all ASD + all Neurotypical).
# MODIFY if your Total BSseq lives somewhere else.
training_rda <- file.path(comparison_dir, "Total_ASD_vs_Neurotypical", "bs_filtered_smoothed.rda")

# One row per DMR list to compare. 'folder' is the DMRichR output folder
# holding DMRs/DMRs_annotated.xlsx for that list.
subtype_table <- data.frame(
  subtype = c("Subtype1", "Subtype2", "Subtype3", "Total"),
  folder  = c("Subtype1_ASD_vs_Neurotypical",
              "Subtype2_ASD_vs_Neurotypical",
              "Subtype3_ASD_vs_Neurotypical",
              "Total_ASD_vs_Neurotypical"),
  stringsAsFactors = FALSE
)
subtype_table$dmr_xlsx <- file.path(comparison_dir, subtype_table$folder, "DMRs", "DMRs_annotated.xlsx")

# Independent test set (CHDS males)
testing_rda <- file.path(results_root, "Machine_Learning/CHDS/Males/bs_filtered_smoothed.rda")

# Where results go (one sub-folder per subtype is created inside)
output_root <- file.path(results_root, "Machine_Learning/Models/males")

# Which rows of subtype_table to run (e.g. 1 for Subtype1 only, 1:3 for all)
subtypes_to_run <- 1:4

# Column in pData() that holds the diagnosis, and the two class names we use
label_column  <- "Diagnosis"
case_label    <- "ASD"       # positive class (what we want to detect)
control_label <- "Control"

cv_folds    <- 5     # folds for cross-validation inside the training set
rf_trees    <- 500   # number of trees in the random forest
random_seed <- 2025  # makes CV splits and RF reproducible
# ============================================================================


# ============================================================================
# STEP FUNCTIONS
# Each one does a single job and is reused for every subtype.
# ============================================================================

# ---- load_bsseq ------------------------------------------------------------
# Input : path to an .rda file that contains one BSseq object
# Output: the BSseq object
# load() returns the NAME of the object it created, not the object itself.
# We load into a private environment so it cannot overwrite variables here.
load_bsseq <- function(rda_path) {
  if (!file.exists(rda_path)) stop("File not found: ", rda_path)
  holder <- new.env()
  object_names <- load(rda_path, envir = holder)
  bs_object <- get(object_names[1], envir = holder)
  message("  Loaded ", basename(dirname(rda_path)), ": ",
          nrow(bs_object), " CpGs x ", ncol(bs_object), " samples")
  bs_object
}


# ---- read_dmr_regions ------------------------------------------------------
# Input : path to DMRs_annotated.xlsx from DMRichR
# Output: GRanges with one range per DMR
read_dmr_regions <- function(dmr_xlsx) {
  dmr_table <- read.xlsx(dmr_xlsx)
  names(dmr_table) <- tolower(names(dmr_table))

  # DMRichR files may call the chromosome column "seqnames" instead of "chr"
  if (!"chr" %in% names(dmr_table) && "seqnames" %in% names(dmr_table)) {
    dmr_table$chr <- dmr_table$seqnames
  }
  if (!all(c("chr", "start", "end") %in% names(dmr_table))) {
    stop("DMR file needs chr/start/end columns. Found: ",
         paste(names(dmr_table), collapse = ", "))
  }

  # Drop rows missing coordinates
  dmr_table <- dmr_table[!is.na(dmr_table$chr) & !is.na(dmr_table$start) & !is.na(dmr_table$end), ]

  dmr_regions <- GRanges(
    seqnames = dmr_table$chr,
    ranges   = IRanges(start = as.numeric(dmr_table$start),
                       end   = as.numeric(dmr_table$end))
  )
  message("  DMRs read: ", length(dmr_regions))
  dmr_regions
}


# ---- clean_labels ----------------------------------------------------------
# Input : a BSseq object
# Output: factor of labels (levels: Control, ASD); anything unrecognised -> NA
# Why: training files say e.g. "Idiopathic_ASD_subtype1" while the test file
# may say "ASD" or "TD". Both must become the same two class names.
clean_labels <- function(bs_object) {
  raw_labels <- as.character(pData(bs_object)[[label_column]])
  clean <- rep(NA_character_, length(raw_labels))
  clean[grepl("ASD", raw_labels, ignore.case = TRUE)] <- case_label
  clean[grepl("control|^TD$|typical", raw_labels, ignore.case = TRUE)] <- control_label

  # Show the mapping so you can confirm nothing was mislabelled
  print(table(raw = raw_labels, cleaned = clean, useNA = "ifany"))

  # levels order matters: Control first, ASD second (used by ROC below)
  factor(clean, levels = c(control_label, case_label))
}


# ---- dmr_methylation_table -------------------------------------------------
# Input : BSseq object + DMR GRanges
# Output: data.frame, rows = samples, columns = DMRs (mean smoothed methylation)
# getMeth(..., what = "perRegion") averages the smoothed CpG methylation
# inside each DMR, giving a regions x samples matrix; t() flips it so each
# sample is one row, which is what caret expects.
dmr_methylation_table <- function(bs_object, dmr_regions) {
  region_meth <- getMeth(bs_object, regions = dmr_regions,
                         type = "smooth", what = "perRegion")
  sample_by_dmr <- as.data.frame(t(region_meth))
  # Name columns by coordinates so train and test columns always match
  colnames(sample_by_dmr) <- make.names(paste(seqnames(dmr_regions),
                                              start(dmr_regions),
                                              end(dmr_regions), sep = "_"))
  sample_by_dmr
}


# ---- write_confusion_sheet -------------------------------------------------
# Input : workbook, sheet name, caret confusionMatrix object
# Output: adds one sheet (confusion table + all metrics) to the workbook
write_confusion_sheet <- function(workbook, sheet_name, confusion) {
  addWorksheet(workbook, sheet_name)
  confusion_table <- as.data.frame.matrix(confusion$table)  # rows = predicted, cols = true
  writeData(workbook, sheet_name, "Rows = predicted, columns = true diagnosis", startRow = 1)
  writeData(workbook, sheet_name, confusion_table, startRow = 2, rowNames = TRUE)

  metric_table <- data.frame(
    Metric = c(names(confusion$overall), names(confusion$byClass)),
    Value  = c(unname(confusion$overall), unname(confusion$byClass))
  )
  writeData(workbook, sheet_name, metric_table, startRow = nrow(confusion_table) + 5)
}


# ============================================================================
# LOAD TRAINING AND TEST SETS ONCE (the same samples for every DMR list)
# ============================================================================
message("Loading training BSseq (all samples)...")
bs_train     <- load_bsseq(training_rda)
train_labels <- clean_labels(bs_train)
# Check: all ASD (every subtype) should now be "ASD", neurotypicals "Control"
print(table(train_labels, useNA = "ifany"))

message("Loading test BSseq...")
bs_test     <- load_bsseq(testing_rda)
test_labels <- clean_labels(bs_test)
# Check: you should see both Control and ASD counts, ideally no NA
print(table(test_labels, useNA = "ifany"))

all_subtype_metrics <- list()   # collects one summary table per DMR list
all_test_rocs       <- list()   # collects test-set ROC curves for the comparison


# ============================================================================
# MAIN LOOP — one pass per DMR list
# ============================================================================
for (row_index in subtypes_to_run) {
  subtype_info <- subtype_table[row_index, ]
  message("\n==================== ", subtype_info$subtype, " ====================")

  output_dir <- file.path(output_root, subtype_info$subtype)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # ---- Step 1: Load this DMR list ------------------------------------------
  # Input : DMR .xlsx (training/test samples were loaded above, once)
  # Output: dmr_regions
  dmr_regions <- read_dmr_regions(subtype_info$dmr_xlsx)

  # Check: how many DMRs touch CpGs in the test object? If 0, the chromosome
  # names differ (e.g. "chr1" vs "1") between the DMR file and the BSseq.
  message("  DMRs overlapping test CpGs: ",
          sum(overlapsAny(dmr_regions, granges(bs_test))), " / ", length(dmr_regions))

  # ---- Step 2: Methylation per DMR for every sample ------------------------
  # Input : BSseq objects + dmr_regions
  # Output: X_train, X_test (samples x DMRs)
  X_train <- dmr_methylation_table(bs_train, dmr_regions)
  X_test  <- dmr_methylation_table(bs_test,  dmr_regions)

  # ---- Step 3: Keep only usable samples and DMRs ---------------------------
  # Samples: drop any with an unrecognised (NA) label — cannot train/score them.
  keep_train_samples <- !is.na(train_labels)
  keep_test_samples  <- !is.na(test_labels)
  X_train <- X_train[keep_train_samples, , drop = FALSE]
  y_train <- train_labels[keep_train_samples]
  X_test  <- X_test[keep_test_samples, , drop = FALSE]
  y_test  <- test_labels[keep_test_samples]

  # DMRs: drop any with missing values in EITHER set (no imputation), so both
  # sets keep exactly the same columns in the same order.
  dmrs_with_na <- colSums(is.na(X_train)) > 0 | colSums(is.na(X_test)) > 0
  X_train <- X_train[, !dmrs_with_na, drop = FALSE]
  X_test  <- X_test[,  !dmrs_with_na, drop = FALSE]

  # Near-zero-variance DMRs carry no information; judged on TRAINING data only
  # so the test set does not influence model building.
  flat_dmrs <- nearZeroVar(X_train)
  if (length(flat_dmrs) > 0) {
    X_train <- X_train[, -flat_dmrs, drop = FALSE]
    X_test  <- X_test[,  -flat_dmrs, drop = FALSE]
  }

  message("  Dropped ", sum(dmrs_with_na), " DMRs with NA, ", length(flat_dmrs), " flat DMRs")
  message("  Train: ", nrow(X_train), " samples x ", ncol(X_train), " DMRs")
  message("  Test : ", nrow(X_test),  " samples x ", ncol(X_test),  " DMRs")
  print(table(train = y_train)); print(table(test = y_test))
  if (any(table(y_train) == 0)) stop("Training set is missing one class.")

  # ---- Step 4: Train both models -------------------------------------------
  # Input : X_train, y_train
  # Output: rf_model, svm_model
  # trainControl():
  #   method = "cv", number = cv_folds -> k-fold CV to tune each model
  #   classProbs = TRUE                -> also return class probabilities (for ROC)
  #   summaryFunction = twoClassSummary + metric = "ROC" -> tune by AUC, not accuracy
  cv_settings <- trainControl(method = "cv", number = cv_folds, classProbs = TRUE,
                              summaryFunction = twoClassSummary, savePredictions = "final")

  set.seed(random_seed)
  rf_model <- train(x = X_train, y = y_train, method = "rf",
                    metric = "ROC", trControl = cv_settings, ntree = rf_trees)

  set.seed(random_seed)
  svm_model <- train(x = X_train, y = y_train, method = "svmLinear",
                     metric = "ROC", trControl = cv_settings,
                     preProcess = c("center", "scale"))  # SVM needs scaled inputs

  # ---- Step 5: Predict the independent test set ----------------------------
  # Input : trained models, X_test, y_test
  # Output: confusion matrices, ROC curves, one summary row per model
  rf_prob_asd  <- predict(rf_model,  newdata = X_test, type = "prob")[, case_label]
  svm_prob_asd <- predict(svm_model, newdata = X_test, type = "prob")[, case_label]
  rf_class     <- predict(rf_model,  newdata = X_test)
  svm_class    <- predict(svm_model, newdata = X_test)

  # positive = case_label -> Sensitivity means "fraction of ASD correctly called".
  # (Without it caret uses the first level, Control, and flips sens/spec.)
  rf_confusion  <- confusionMatrix(rf_class,  y_test, positive = case_label)
  svm_confusion <- confusionMatrix(svm_class, y_test, positive = case_label)

  # levels = c(Control, ASD), direction = "<" -> higher ASD probability = ASD
  rf_roc  <- roc(y_test, rf_prob_asd,  levels = c(control_label, case_label), direction = "<")
  svm_roc <- roc(y_test, svm_prob_asd, levels = c(control_label, case_label), direction = "<")

  subtype_metrics <- data.frame(
    Subtype       = subtype_info$subtype,
    Model         = c("Random Forest", "SVM"),
    N_DMRs_used   = ncol(X_train),
    CV_AUC_train  = c(max(rf_model$results$ROC), max(svm_model$results$ROC)),
    Test_AUC      = c(as.numeric(auc(rf_roc)), as.numeric(auc(svm_roc))),
    Test_Accuracy = c(rf_confusion$overall["Accuracy"], svm_confusion$overall["Accuracy"]),
    Test_Sensitivity = c(rf_confusion$byClass["Sensitivity"], svm_confusion$byClass["Sensitivity"]),
    Test_Specificity = c(rf_confusion$byClass["Specificity"], svm_confusion$byClass["Specificity"]),
    Test_BalancedAccuracy = c(rf_confusion$byClass["Balanced Accuracy"], svm_confusion$byClass["Balanced Accuracy"])
  )
  print(subtype_metrics)
  all_subtype_metrics[[subtype_info$subtype]] <- subtype_metrics
  all_test_rocs[[paste(subtype_info$subtype, "RF")]]  <- rf_roc
  all_test_rocs[[paste(subtype_info$subtype, "SVM")]] <- svm_roc

  # ---- Step 6: Save outputs ------------------------------------------------
  # Output files in output_dir: ROC png, results xlsx, models rds
  png(file.path(output_dir, paste0(subtype_info$subtype, "_ROC_RF_vs_SVM.png")),
      width = 1000, height = 800, res = 120)
  plot(rf_roc, col = "blue", lwd = 2,
       main = paste0(subtype_info$subtype, " DMRs: test-set ROC"))
  plot(svm_roc, col = "red", lwd = 2, add = TRUE)
  legend("bottomright", lwd = 2, col = c("blue", "red"),
         legend = c(sprintf("RF  (AUC = %.3f)", auc(rf_roc)),
                    sprintf("SVM (AUC = %.3f)", auc(svm_roc))))
  dev.off()

  test_predictions <- data.frame(
    Sample        = rownames(X_test),
    True_label    = y_test,
    RF_prob_ASD   = rf_prob_asd,
    RF_call       = rf_class,
    SVM_prob_ASD  = svm_prob_asd,
    SVM_call      = svm_class
  )

  workbook <- createWorkbook()
  addWorksheet(workbook, "Summary")
  writeData(workbook, "Summary", subtype_metrics)
  write_confusion_sheet(workbook, "RandomForest", rf_confusion)
  write_confusion_sheet(workbook, "SVM", svm_confusion)
  addWorksheet(workbook, "Test_predictions")
  writeData(workbook, "Test_predictions", test_predictions)
  addWorksheet(workbook, "DMRs_used")
  writeData(workbook, "DMRs_used", data.frame(DMR = colnames(X_train)))
  saveWorkbook(workbook, file.path(output_dir, paste0(subtype_info$subtype, "_results.xlsx")),
               overwrite = TRUE)

  saveRDS(list(rf_model = rf_model, svm_model = svm_model),
          file.path(output_dir, paste0(subtype_info$subtype, "_models.rds")))

  message("  Saved results to: ", output_dir)
}


# ============================================================================
# COMPARE DMR LISTS — which one predicts ASD best in the test set?
# ============================================================================

# ---- Table: every DMR list x model, ranked by test AUC ---------------------
# Input : all_subtype_metrics (one small table per DMR list)
# Output: combined_metrics, best row first
combined_metrics <- do.call(rbind, all_subtype_metrics)  # stack the tables
rownames(combined_metrics) <- NULL
combined_metrics <- combined_metrics[order(combined_metrics$Test_AUC, decreasing = TRUE), ]
print(combined_metrics)
write.csv(combined_metrics, file.path(output_root, "DMR_list_comparison_test_metrics.csv"), row.names = FALSE)

# ---- Plot: all test-set ROC curves on one figure ---------------------------
# Solid = Random Forest, dashed = SVM; one colour per DMR list
list_colours <- c(Subtype1 = "#1b9e77", Subtype2 = "#d95f02", Total = "#7570b3")  # MODIFY colours
png(file.path(output_root, "DMR_list_comparison_ROC.png"), width = 1000, height = 900, res = 120)
first_curve <- TRUE
legend_text <- character(0); legend_col <- character(0); legend_lty <- numeric(0)
for (curve_name in names(all_test_rocs)) {
  dmr_list   <- sub(" (RF|SVM)$", "", curve_name)
  line_type  <- if (grepl("SVM$", curve_name)) 2 else 1
  plot(all_test_rocs[[curve_name]], col = list_colours[dmr_list], lty = line_type,
       lwd = 2, add = !first_curve, main = "CHDS test set: ROC by DMR list and model")
  first_curve <- FALSE
  legend_text <- c(legend_text, sprintf("%s (AUC = %.3f)", curve_name, auc(all_test_rocs[[curve_name]])))
  legend_col  <- c(legend_col, list_colours[dmr_list])
  legend_lty  <- c(legend_lty, line_type)
}
legend("bottomright", legend = legend_text, col = legend_col, lty = legend_lty, lwd = 2, cex = 0.8)
dev.off()

# ---- Test: are the AUC differences real or noise? --------------------------
# roc.test(method = "delong") compares two AUCs measured on the SAME test
# samples (paired). Why: with a small test set, AUCs of 0.70 vs 0.65 can
# easily differ by chance; a p-value tells you whether to trust the ranking.
# We compare every pair of DMR lists within the same model type.
auc_comparisons <- list()
for (model_type in c("RF", "SVM")) {
  curve_names <- grep(paste0(" ", model_type, "$"), names(all_test_rocs), value = TRUE)
  if (length(curve_names) < 2) next
  curve_pairs <- combn(curve_names, 2)  # every pair, one pair per column
  for (pair_index in seq_len(ncol(curve_pairs))) {
    name_a <- curve_pairs[1, pair_index]
    name_b <- curve_pairs[2, pair_index]
    delong <- roc.test(all_test_rocs[[name_a]], all_test_rocs[[name_b]],
                       method = "delong", paired = TRUE)
    auc_comparisons[[length(auc_comparisons) + 1]] <- data.frame(
      Model = model_type, List_A = name_a, List_B = name_b,
      AUC_A = as.numeric(auc(all_test_rocs[[name_a]])),
      AUC_B = as.numeric(auc(all_test_rocs[[name_b]])),
      DeLong_p = delong$p.value
    )
  }
}
auc_comparisons <- do.call(rbind, auc_comparisons)
print(auc_comparisons)
write.csv(auc_comparisons, file.path(output_root, "DMR_list_comparison_DeLong.csv"), row.names = FALSE)

message("\nDone. Comparison files in: ", output_root)
message("  DMR_list_comparison_test_metrics.csv  (ranked by test AUC)")
message("  DMR_list_comparison_ROC.png           (all curves on one plot)")
message("  DMR_list_comparison_DeLong.csv        (is one list significantly better?)")
