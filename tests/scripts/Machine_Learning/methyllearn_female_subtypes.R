# ============================================================
# DEBUG SCRIPT: Subtype 1 only (SVM + Random Forest using caret)
# Author: Giovani Pimentel-Solorio
# ============================================================

# ---- Load libraries ----
suppressPackageStartupMessages({
  library(openxlsx)
  library(caret)
  library(glue)
  library(stringr)
  library(tidyverse)
  library(bsseq)
  library(GenomicRanges)
  library(IRanges)
  library(pROC)
})


# ============================================================
# ---- File paths for machine learning ----
# ============================================================

# Define training data file paths
female_subtype1_training_rda <- "/Users/alexi/Documents/github/2025_NDBS_ASDsubtypes_dmrichr_ml/tests/results/DMRichR/females/ASD_neurotypical_comparisons/Subtype1_ASD_vs_Neurotypical/bs_filtered_smoothed.rda"
female_subtype2_training_rda <- "/Users/alexi/Documents/github/2025_NDBS_ASDsubtypes_dmrichr_ml/tests/results/DMRichR/females/ASD_neurotypical_comparisons/Subtype2_ASD_vs_Neurotypical/bs_filtered_smoothed.rda"

# Create a list with training BSseq file paths for each subtype
training_datasets <- list(female_subtype1_training_rda, female_subtype2_training_rda)

# Define testing data file path
testing_rda  <- "/Users/alexi/Documents/github/2025_NDBS_ASDsubtypes_dmrichr_ml/tests/results/Machine_Learning/CHDS/Females/bs_filtered_smoothed.rda"

# Create a list of CSV paths for each subtype
root <- "/Users/alexi/Documents/github/2025_NDBS_ASDsubtypes_dmrichr_ml/tests/results/DMRichR/females/ASD_neurotypical_comparisons"
pattern = file.path(root, "female_ASD_subtype*_vs_Control", "topPercent_*", "female_ASD_subtype*_vs_Control_dmrs_overlap_svm_rf_topPercent_*.csv")
matches <- Sys.glob(pattern)

# Extract subtype number from each file path
subtypes <- str_extract(matches, "subtype[0-9]+")

# Split into a named list by subtype
length(subtypes)
length(matches)
list_grouped_by_subtype <- split(matches, subtypes)


# # Define DMR file paths
# dmr_xlsx_subtype1  <- "/quobyte/lasallegrp/George/ECHO_NBDS/DM_cyto/cytosine_reports_combined/Males/DMR_pairwise_batches_ASD_TD/Idiopathic_ASD_subtype1_vs_Control_subtype1/V3_cutoff_0025_maxPerms_71/DMRs/DMRs_annotated.xlsx"
# dmr_xlsx_subtype2  <- "/quobyte/lasallegrp/George/ECHO_NBDS/DM_cyto/cytosine_reports_combined/Males/DMR_pairwise_batches_ASD_TD/Idiopathic_ASD_subtype2_vs_Control_subtype1/V3_cutoff_003_maxPerms_64/DMRs/DMRs_annotated.xlsx"
# dmr_xlsx_subtype3  <- "/quobyte/lasallegrp/George/ECHO_NBDS/DM_cyto/cytosine_reports_combined/Males/DMR_pairwise_batches_ASD_TD/Idiopathic_ASD_subtype3_vs_Control_subtype1/V3_cutoff_0023_maxPerms_95/DMRs/DMRs_annotated.xlsx"
# dmr_xlsx_subtype4  <- "/quobyte/lasallegrp/George/ECHO_NBDS/DM_cyto/cytosine_reports_combined/Males/DMR_pairwise_batches_ASD_TD/Idiopathic_ASD_subtype4_vs_Control_subtype1/V5_cutoff_0025_maxPerms_82/DMRs/DMRs_annotated.xlsx"

# Create a list with spreadsheet paths for each subtype
# annotated_spreadsheets <- list(dmr_xlsx_subtype1, dmr_xlsx_subtype2, dmr_xlsx_subtype3, dmr_xlsx_subtype4)

# # base output root; each iteration will write into a subtype-specific folder
# output_root <- "/quobyte/lasallegrp/Giovani/ECHO_Machine_Learning/03_ML_debug"


# ============================================================
# ---- Loop through each subtype and perform ML ----
# ============================================================
if (length(training_datasets) != length(list_grouped_by_subtype)) {
  stop("training_datasets and list_grouped_by_subtype must have the same length")
}
for (i in seq_along(training_datasets)) {
  train_rda <- training_datasets[[i]]
  # dmr_xlsx  <- annotated_spreadsheets[[i]]

  # ============================================================
  # ---- Load BSseq objects ----
  # ============================================================

  # Load training BSseq object
  message("\nLoading training BSseq: ", train_rda)
  obj_train <- load(train_rda)
  bs_train <- get(obj_train)
  message("Training BSseq loaded with ", nrow(pData(bs_train)), " samples")

  # Load testing BSseq object (testing_rda defined above)
  message("Loading testing BSseq: ", testing_rda)
  obj_test <- load(testing_rda)
  bs_test <- get(obj_test)
  message("Testing BSseq loaded with ", nrow(pData(bs_test)), " samples")


  # ============================================================
  # ---- Loop through DMR CSVs for this subtype ----
  # ============================================================
  for (dmr_csv in list_grouped_by_subtype[[i]]) {
    # derive a concise subtype name (adjust extraction if you prefer different naming)
    subtype_name <- basename(dirname(dmr_csv)) # e.g. "Idiopathic_ASD_subtype1_vs_Control_subtype1"
    # create per-subtype output dir
    output_dir <- dirname(dmr_csv)
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    message("\n========================================")
    message("Processing Subtype ", i, ":")
    message(" Training BSseq: ", train_rda)
    message(" DMR file: ", dmr_csv)
    message("========================================")

    # ============================================================
    # ---- Load and inspect DMR file ----
    # ============================================================

    # Load DMRs from Excel or CSV (try Excel first)
    message("\nReading DMRs from: ", dmr_csv)
    dmr_df <- tryCatch({
      read.xlsx(dmr_csv, colNames = TRUE)
    }, error = function(e) {
      read.csv(dmr_csv, stringsAsFactors = FALSE)
    })
    names(dmr_df) <- tolower(names(dmr_df))

    # Inspect DMR file
    message("\nDMR columns detected:")
    print(names(dmr_df))
    message("Number of DMRs: ", nrow(dmr_df))
    print(head(dmr_df))

    # Check required columns
    if (!all(c("chr", "start", "end") %in% names(dmr_df))) {
      stop("Required columns 'chr', 'start', 'end' not found in DMR file.")
    }

    # Clean DMR table
    dmr_df <- dmr_df[!is.na(dmr_df$chr) & !is.na(dmr_df$start) & !is.na(dmr_df$end), ]
    dmr_df$start <- as.numeric(dmr_df$start)
    dmr_df$end   <- as.numeric(dmr_df$end)
    message("Cleaned DMR table: ", nrow(dmr_df), " valid regions remain.")


    # ============================================================
    # ---- Create GRanges ----
    # ============================================================

    # Create GRanges object from DMRs
    message("\nCreating GRanges object...")
    tryCatch({
      sigRegions <- GRanges(
        seqnames = dmr_df$chr,
        ranges = IRanges(start = dmr_df$start, end = dmr_df$end)
      )
      message("GRanges created with ", length(sigRegions), " regions.")
    }, error = function(e) {
      message("GRanges creation failed: ", e$message)
      print(summary(dmr_df))
      stop("Stopping due to GRanges error.")
    })


    # ============================================================
    # ---- Extract methylation matrices ----
    # ============================================================

    # Extract methylation data for significant regions
    # These represent the methylation values in each DMR per sample
    message("\nExtracting methylation data...")
    train_beta <- getMeth(bs_train, regions = sigRegions, type = "smooth", what = "perRegion")
    test_beta  <- getMeth(bs_test,  regions = sigRegions, type = "smooth", what = "perRegion")
    message("Extracted methylation matrices.")


    # ============================================================
    # ---- Harmonize and standardize labels ----
    # ============================================================
    # Harmonize labels between train and test (normalize common patterns,
    # remove unlabeled training samples, and build factors from training labels only)
    message("\nHarmonizing and standardizing labels...")
    train_labels_raw <- as.character(pData(bs_train)$Diagnosis)
    test_labels_raw  <- as.character(pData(bs_test)$Diagnosis)

    # normalize subtype patterns to canonical class names
    train_labels_raw[grepl("Idiopathic_ASD_subtype", train_labels_raw, ignore.case=TRUE)] <- "Idiopathic_ASD"
    test_labels_raw[grepl("Idiopathic_ASD_subtype", test_labels_raw,  ignore.case=TRUE)] <- "Idiopathic_ASD"

    train_labels_raw[grepl("Control_subtype", train_labels_raw, ignore.case=TRUE)] <- "Control"
    test_labels_raw[grepl("Control_subtype", test_labels_raw,  ignore.case=TRUE)] <- "Control"

    # catch other common variants
    train_labels_raw[grepl("^TD$|^Typical|^control", train_labels_raw, ignore.case=TRUE)] <- "Control"
    test_labels_raw[grepl("^TD$|^Typical|^control", test_labels_raw,  ignore.case=TRUE)] <- "Control"

    # remove training samples with missing/unknown labels (cannot train on NA)
    keep_train <- which(!is.na(train_labels_raw) & nzchar(train_labels_raw))
    if (length(keep_train) < length(train_labels_raw)) {
      message("Removing ", length(train_labels_raw) - length(keep_train), " training samples with missing/unknown labels.")
      # train_beta has regions x samples, so subset columns
      train_beta <- train_beta[, keep_train, drop = FALSE]
      train_labels_raw <- train_labels_raw[keep_train]
      # also subset bs_train pData if other code depends on it
      if (!is.null(pData(bs_train))) pData(bs_train) <- pData(bs_train)[keep_train, , drop = FALSE]
    }

    # build outcome factors from training labels only (caret requires each level to have data)
    y_train <- factor(train_labels_raw)
    if (nlevels(y_train) < 2) stop("Training set must contain at least two outcome classes. Found: ", paste(levels(y_train), collapse = ", "))

    # make test factor use same levels as training (unseen test labels become NA)
    y_test <- factor(test_labels_raw, levels = levels(y_train))

    message("Train label counts:")
    print(table(y_train))
    message("Test label counts (NA = label not present in training):")
    print(table(y_test, useNA = "ifany"))

    if (any(is.na(y_test))) {
      warning("Some test samples have labels not present in training and will be NA; remove or relabel these before evaluation.")
    }


    # ============================================================
    # ---- Prepare predictors (no imputation; drop NA columns) ----
    # ============================================================

    message("\nPreparing data frames for modeling...")

    # Transpose so rows = samples, cols = regions/features
    X_train_raw <- data.frame(t(train_beta), check.names = TRUE)
    X_test_raw  <- data.frame(t(test_beta),  check.names = TRUE)

    # IMPORTANT: We observed test_df$X616 was all NA, which breaks predict.
    # Per request, do NOT impute; instead drop any predictor columns that contain NA
    # in either train or test, and drop them from BOTH sets to keep alignment.
    na_cols_train <- names(which(colSums(is.na(X_train_raw)) > 0))
    na_cols_test  <- names(which(colSums(is.na(X_test_raw))  > 0))
    na_cols_any   <- union(na_cols_train, na_cols_test)

    # Drop NA columns from both sets
    if (length(na_cols_any) > 0) {
      message("Dropping ", length(na_cols_any), " predictor columns with NA values (e.g., ",
              head(na_cols_any, 1), ").")
      X_train_raw <- X_train_raw[, setdiff(colnames(X_train_raw), na_cols_any), drop = FALSE]
      X_test_raw  <- X_test_raw[,  setdiff(colnames(X_test_raw),  na_cols_any), drop = FALSE]
    }

    # Keep only features common to both sets (safety)
    common_feats <- intersect(colnames(X_train_raw), colnames(X_test_raw))
    if (length(common_feats) == 0) stop("No common features between train and test after NA-column removal.")
    X_train <- X_train_raw[, common_feats, drop = FALSE]
    X_test  <- X_test_raw[,  common_feats, drop = FALSE]

    # Remove near-zero variance predictors based on training set only
    nzv_idx <- nearZeroVar(X_train)
    if (length(nzv_idx) > 0) {
      keep_idx <- setdiff(seq_len(ncol(X_train)), nzv_idx)
      X_train <- X_train[, keep_idx, drop = FALSE]
      X_test  <- X_test[,  keep_idx, drop = FALSE]
    }

    # Sanity checks
    stopifnot(nrow(X_train) == length(y_train))
    stopifnot(nrow(X_test)  == length(y_test))
    stopifnot(ncol(X_train) == ncol(X_test))
    message("Training predictors: ", nrow(X_train), " x ", ncol(X_train))
    message("Testing  predictors: ", nrow(X_test),  " x ", ncol(X_test))


    # ============================================================
    # ---- Train Random Forest using caret (train on train_rda, test on test_rda) ----
    # ============================================================

    # Train Random Forest model
    message("\nTraining Random Forest model using caret...")
    rf_model <- train(
      x = X_train,
      y = y_train,
      method = "rf",
      trControl = trainControl(method = "cv", number = 5, classProbs = TRUE),
      ntree = 500
    )

    # Predict on test set
    rf_pred <- predict(rf_model, newdata = X_test)
    rf_conf <- confusionMatrix(rf_pred, y_test)
    message("Random Forest training complete.")
    print(rf_conf)


    # ============================================================
    # ---- Train SVM using caret (train on train_rda, test on test_rda) ----
    # ============================================================

    # Train SVM model
    message("\nTraining SVM model using caret...")
    svm_model <- train(
      x = X_train,
      y = y_train,
      method = "svmLinear",
      trControl = trainControl(method = "cv", number = 5, classProbs = TRUE),
      preProcess = c("center", "scale")  # no imputation performed
    )

    # Predict on test set
    svm_pred <- predict(svm_model, newdata = X_test)
    svm_conf <- confusionMatrix(svm_pred, y_test)
    message("SVM training complete.")
    print(svm_conf)


    # ============================================================
    # ---- Save outputs ----
    # ============================================================

    # Create output directory if it doesn't exist
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    # Probabilities for ROC/AUC (predictors only)
    rf_probs  <- predict(rf_model,  newdata = X_test, type = "prob")
    svm_probs <- predict(svm_model, newdata = X_test, type = "prob")

    # Detect positive class
    positive_class <- setdiff(levels(y_test), "Control")
    if (length(positive_class) != 1) stop("Could not automatically identify positive class.")
    positive_class <- positive_class[1]
    message("Detected positive class: ", positive_class)

    # ROC and AUC
    rf_roc <- roc(y_test, rf_probs[, positive_class])
    svm_roc <- roc(y_test, svm_probs[, positive_class])
    rf_auc <- as.numeric(auc(rf_roc))
    svm_auc <- as.numeric(auc(svm_roc))

    # Metrics
    rf_metrics <- data.frame(
      Model = "Random Forest",
      Accuracy = rf_conf$overall["Accuracy"],
      Sensitivity = rf_conf$byClass["Sensitivity"],
      Specificity = rf_conf$byClass["Specificity"],
      AUC = rf_auc
    )
    svm_metrics <- data.frame(
      Model = "SVM",
      Accuracy = svm_conf$overall["Accuracy"],
      Sensitivity = svm_conf$byClass["Sensitivity"],
      Specificity = svm_conf$byClass["Specificity"],
      AUC = svm_auc
    )
    all_metrics <- dplyr::bind_rows(rf_metrics, svm_metrics)

    # ROC plot
    png(file.path(output_dir, "ROC_curves_RF_vs_SVM.png"), width = 1000, height = 800)
    plot(rf_roc, col = "blue", lwd = 2, main = "ROC Curves: Random Forest (RF) vs Support Vector Machine (SVM)")
    plot(svm_roc, col = "red", lwd = 2, add = TRUE)
    legend("bottomright",
          legend = c(paste("RF (AUC =", round(rf_auc, 3), ")"),
                      paste("SVM (AUC =", round(svm_auc, 3), ")")),
          col = c("blue", "red"), lwd = 2)
    dev.off()

    # Save to Excel
    library(openxlsx)

    out_xlsx <- file.path(output_dir, paste0(subtype_name, "_results.xlsx"))
    wb <- createWorkbook()

    # Helper to write a confusionMatrix object to a worksheet
    write_confusion_sheet <- function(wb, sheet_name, conf) {
      addWorksheet(wb, sheet_name)

      # create bold style for headings
      boldStyle <- createStyle(textDecoration = "bold")

      # confusion table as data.frame with rownames = Prediction levels
      cm_df <- as.data.frame.matrix(conf$table)
      # Write "Reference" header and the table with row names
      writeData(wb, sheet_name, "Reference", startCol = 2, startRow = 1)
      writeData(wb, sheet_name, cm_df, startCol = 2, startRow = 2, rowNames = TRUE, colNames = TRUE)
      writeData(wb, sheet_name, "Prediction", startCol = 1, startRow = 2)

      # make "Prediction" label bold
      addStyle(wb, sheet_name, style = boldStyle, rows = 2, cols = 1, gridExpand = FALSE, stack = TRUE)

      # overall metrics (safe extraction of whatever exists)
      overall <- conf$overall
      overall_names <- names(overall)
      overall_df <- data.frame(Metric = overall_names, Value = as.character(unname(overall)), stringsAsFactors = FALSE)

      # byClass metrics
      byclass <- conf$byClass
      byclass_df <- data.frame(Metric = names(byclass), Value = as.character(unname(byclass)), stringsAsFactors = FALSE)

      # positive class
      pos_class <- if (!is.null(conf$positive)) conf$positive else NA_character_

      # write blocks below the confusion matrix
      start_row <- 4 + nrow(cm_df)
      writeData(wb, sheet_name, "Overall metrics", startCol = 1, startRow = start_row)
      # make "Overall metrics" label bold
      addStyle(wb, sheet_name, style = boldStyle, rows = start_row, cols = 1, gridExpand = FALSE, stack = TRUE)

      writeData(wb, sheet_name, overall_df, startCol = 1, startRow = start_row + 1, colNames = TRUE)
      # bold the header row of overall_df
      addStyle(wb, sheet_name, style = boldStyle, rows = start_row + 1, cols = 1:2, gridExpand = TRUE, stack = TRUE)

      writeData(wb, sheet_name, paste0("Positive class: ", pos_class), startCol = 1, startRow = start_row + 2 + nrow(overall_df))

      # write byClass metrics after that
      bc_start <- start_row + 4 + nrow(overall_df)
      writeData(wb, sheet_name, "By-class metrics", startCol = 1, startRow = bc_start)
      # make "By-class metrics" label bold
      addStyle(wb, sheet_name, style = boldStyle, rows = bc_start, cols = 1, gridExpand = FALSE, stack = TRUE)

      writeData(wb, sheet_name, byclass_df, startCol = 1, startRow = bc_start + 1, colNames = TRUE)
      # bold the header row of byclass_df
      addStyle(wb, sheet_name, style = boldStyle, rows = bc_start + 1, cols = 1:2, gridExpand = TRUE, stack = TRUE)
    }

    # Add RF sheet
    write_confusion_sheet(wb, "RandomForest", rf_conf)

    # Add SVM sheet
    write_confusion_sheet(wb, "SVM", svm_conf)

    # Summary sheet (concise metrics)
    addWorksheet(wb, "Summary")
    writeData(wb, "Summary", all_metrics, startCol = 1, startRow = 1, colNames = TRUE)

    # Save workbook
    saveWorkbook(wb, out_xlsx, overwrite = TRUE)
    message("Wrote detailed Excel results to: ", out_xlsx)

    # Save trained models
    saveRDS(list(rf_model = rf_model, svm_model = svm_model),
            file = file.path(output_dir, paste0(subtype_name, "_debug_models.rds")))

    message("\nDebug analysis complete — metrics, confusion matrices, ROC curves, and models saved to: ", output_dir)
  }
}