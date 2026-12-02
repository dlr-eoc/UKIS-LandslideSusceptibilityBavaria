############################################################################
##########   BENCHMARK OF THE ANN AGAINST LOGISTIC REGRESSION,  ############
##########   RANDOM FOREST AND XGBOOST (SAME TRAIN/TEST SPLIT)  ############

############################################################################
##########   LAST CHANGES:        08.08.2026                 ###############
##########   EDITOR:              Veronika Buchauer          ###############
############################################################################

############################################################################
##########   A)  SETUP    ##################################################
#########################################################################{{{

rm(list = ls())

# clear the PROJ_LIB from env_variables
Sys.unsetenv("PROJ_LIB")
Sys.setenv(lang = "en_US")

# Load libraries, check if need to install
list.of.packages <- c("rstudioapi", "DBI", "RSQLite", "caret", "ranger", "xgboost")
new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]
if(length(new.packages)) install.packages(new.packages)

invisible(lapply(list.of.packages, library, character.only = TRUE))

# set working path, works only in interactive setup
if (rstudioapi::isAvailable()) setwd(dirname(getActiveDocumentContext()$path))
getwd()

# set seed
set.seed(345)

# prevents scientific notation in strings
options(scipen = 999)


#########################################################################}}}
##########   B)  Paths and settings                         ################
#########################################################################{{{

path_slopeunits <- "results/slopeunits_Bayern_pred_final_wUpdates.gpkg"
layer_slopeunits <- "slopeunits_Bayern_pred_final_wUpdates"
path_out <- "results/model_benchmark/"
dir.create(path_out, recursive = TRUE, showWarnings = FALSE)

split_seed <- 345                   # seed used for the split in 07_NN_keras.R
n_repeats <- 3                      # runs per baseline (different seeds)
rf_trees <- 500                     # trees of the final random forest
thresholds <- c(0.20, 0.50)         # thresholds for the confusion-matrix metrics
n_threads <- max(1L, parallel::detectCores() - 1L)

ann_roc_published <- 0.953          # used to check that the split is reproduced


#########################################################################}}}
##########   C)  Metric functions                           ################
#########################################################################{{{

# ROC AUC via ranks (Mann-Whitney U)
roc_auc <- function(labels, scores) {
  n_pos <- as.double(sum(labels == 1))
  n_neg <- as.double(sum(labels == 0))
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  ranks <- rank(scores)
  (sum(ranks[labels == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

# PR AUC as average precision
pr_auc <- function(labels, scores) {
  if (sum(labels == 1) == 0) return(NA_real_)
  ord <- order(scores, decreasing = TRUE)
  labels <- labels[ord]
  true_pos <- cumsum(labels == 1)
  false_pos <- cumsum(labels == 0)
  precision <- true_pos / (true_pos + false_pos)
  recall <- true_pos / sum(labels == 1)
  sum(diff(c(0, recall)) * precision)
}

# confusion-matrix metrics at a fixed threshold
confusion_metrics <- function(labels, scores, thr) {
  predicted_pos <- scores >= thr
  TP <- sum(predicted_pos & labels == 1)
  FP <- sum(predicted_pos & labels == 0)
  TN <- sum(!predicted_pos & labels == 0)
  FN <- sum(!predicted_pos & labels == 1)
  sensitivity <- TP / (TP + FN)
  specificity <- TN / (TN + FP)
  c(sensitivity = sensitivity,
    specificity = specificity,
    accuracy = (TP + TN) / length(labels),
    balanced_accuracy = (sensitivity + specificity) / 2)
}

all_metrics <- function(labels, scores) {
  conf <- unlist(lapply(thresholds, function(t) {
    cm <- confusion_metrics(labels, scores, t)
    setNames(cm, paste0(names(cm), "_", sprintf("%.1f", t)))
  }))
  c(ROC_AUC = roc_auc(labels, scores), PR_AUC = pr_auc(labels, scores), conf)
}


#########################################################################}}}
##########   D)  Load data, mask flat units, rebuild the split  ############
#########################################################################{{{

#-------------------------------------------
# 84 model features + target + stored ANN prediction
#-------------------------------------------
con <- dbConnect(SQLite(), path_slopeunits)
all_cols <- dbGetQuery(con, sprintf("PRAGMA table_info('%s')", layer_slopeunits))$name

features <- grep("^D[0-9]{2}|^E[0-9]{2}", all_cols, value = TRUE)
features <- features[!grepl("^E24_precipitation", features)]
features <- features[!grepl("^E19_lithology|geological_units_16cat|geological_units_34cat|^E21_soil_BGL", features)]

cols_to_read <- unique(c("SU_ID", "georisk_landslide", "pred", features))
data_all <- dbGetQuery(con, sprintf("SELECT %s FROM '%s'",
                                    paste(sprintf('"%s"', cols_to_read), collapse = ", "), layer_slopeunits))
dbDisconnect(con)
cat(sprintf("Loaded %d slope units and %d features.\n", nrow(data_all), length(features)))

#-------------------------------------------
# flat-area mask (same rule as in 07_NN_keras.R)
#-------------------------------------------
is_flat <- data_all$E23_landcover_Water_perc >= 0.9 |
           data_all$E23_landcover_Artificial_Land_perc >= 0.9 |
           (data_all$D04_slope_mean < 1 & data_all$D04_slope_sd < 0.5)

su <- data_all[!is_flat, ]
labels <- as.numeric(su$georisk_landslide)
cat(sprintf("Kept %d non-flat units (%d landslides).\n", nrow(su), sum(labels)))

#-------------------------------------------
# train / validation / test split as in 07_NN_keras.R
#-------------------------------------------
set.seed(split_seed)
trainval_rows <- caret::createDataPartition(su$georisk_landslide, p = 0.8, list = FALSE)[, 1]
test_rows <- setdiff(seq_len(nrow(su)), trainval_rows)

val_within <- caret::createDataPartition(su$georisk_landslide[trainval_rows], p = 0.1, list = FALSE)[, 1]
val_rows <- trainval_rows[val_within]
train_rows <- trainval_rows[-val_within]

cat(sprintf("Split: train %d (%d pos) | val %d (%d pos) | test %d (%d pos)\n",
            length(train_rows), sum(labels[train_rows]),
            length(val_rows), sum(labels[val_rows]),
            length(test_rows), sum(labels[test_rows])))

#-------------------------------------------
# z-score standardization with mean/sd of the training rows
#-------------------------------------------
feature_matrix <- as.matrix(su[, features])
storage.mode(feature_matrix) <- "double"
colnames(feature_matrix) <- make.names(features)

train_mean <- colMeans(feature_matrix[train_rows, ])
train_sd <- apply(feature_matrix[train_rows, ], 2, sd)
train_sd[train_sd == 0 | is.na(train_sd)] <- 1

X <- sweep(feature_matrix, 2, train_mean, "-")
X <- sweep(X, 2, train_sd, "/")

X_test <- X[test_rows, , drop = FALSE]
labels_test <- labels[test_rows]
X_val <- X[val_rows, , drop = FALSE]
labels_val <- labels[val_rows]

#-------------------------------------------
# ANN reference from stored prediction (also checks the split)
#-------------------------------------------
ann_scores <- all_metrics(labels_test, su$pred[test_rows])
cat(sprintf("\nANN on this test set: ROC = %.4f, PR = %.4f (published ROC: %.3f)\n",
            ann_scores["ROC_AUC"], ann_scores["PR_AUC"], ann_roc_published))
if (abs(ann_scores["ROC_AUC"] - ann_roc_published) > 0.01) {
  warning("ANN ROC differs from the published value: the split is probably not identical (e.g. other caret version).")
}


#########################################################################}}}
##########   E)  Model functions                            ################
#########################################################################{{{

# training set of the original size with ~10% landslides (as in 07_NN_keras.R)
oversampled_training_rows <- function(seed) {
  set.seed(seed)
  n <- length(train_rows)
  pos_rows <- train_rows[labels[train_rows] == 1]
  neg_rows <- train_rows[labels[train_rows] == 0]
  c(sample(pos_rows, size = round(0.10 * n), replace = TRUE),
    sample(neg_rows, size = round(0.90 * n), replace = TRUE))
}

fit_logistic_regression <- function(X_train, y_train, X_new) {
  train_df <- as.data.frame(X_train)
  train_df$landslide <- y_train
  model <- suppressWarnings(glm(landslide ~ ., data = train_df,
                                family = binomial(), control = glm.control(maxit = 50)))
  as.numeric(suppressWarnings(predict(model, as.data.frame(X_new), type = "response")))
}

fit_random_forest <- function(X_train, y_train, X_new, seed, mtry, num_trees) {
  train_df <- data.frame(X_train, landslide = factor(y_train, levels = c(0, 1)))
  model <- ranger::ranger(landslide ~ ., data = train_df, num.trees = num_trees,
                          mtry = mtry, probability = TRUE,
                          num.threads = n_threads, seed = seed)
  predict(model, data.frame(X_new), num.threads = n_threads)$predictions[, "1"]
}

fit_xgboost <- function(X_train, y_train, X_new, seed, max_depth, eta, nrounds) {
  dtrain <- xgboost::xgb.DMatrix(X_train, label = y_train)
  params <- list(objective = "binary:logistic", eval_metric = "aucpr",
                 max_depth = max_depth, eta = eta,
                 subsample = 0.8, colsample_bytree = 0.8,
                 nthread = n_threads, seed = seed)
  model <- xgboost::xgb.train(params, dtrain, nrounds = nrounds, verbose = 0)
  predict(model, X_new)
}


#########################################################################}}}
##########   F)  Hyperparameter tuning on the validation set  ##############
#########################################################################{{{

tune_rows <- oversampled_training_rows(split_seed)
X_tune <- X[tune_rows, , drop = FALSE]
y_tune <- labels[tune_rows]

#-------------------------------------------
# random forest: mtry
#-------------------------------------------
rf_mtry_grid <- unique(round(c(sqrt(ncol(X)), ncol(X) / 6, ncol(X) / 4)))
rf_val_pr <- sapply(rf_mtry_grid, function(mtry) {
  pr_auc(labels_val, fit_random_forest(X_tune, y_tune, X_val, split_seed, mtry, num_trees = 200))
})
rf_mtry <- rf_mtry_grid[which.max(rf_val_pr)]

#-------------------------------------------
# XGBoost: tree depth, learning rate, boosting rounds
#-------------------------------------------
xgb_grid <- expand.grid(max_depth = c(4, 6, 8), eta = c(0.05, 0.10), nrounds = c(200, 400, 800))
xgb_val_pr <- apply(xgb_grid, 1, function(g) {
  pr_auc(labels_val, fit_xgboost(X_tune, y_tune, X_val, split_seed, as.integer(g["max_depth"]),
                                 as.numeric(g["eta"]), as.integer(g["nrounds"])))
})
best_xgb <- which.max(xgb_val_pr)
xgb_max_depth <- as.integer(xgb_grid$max_depth[best_xgb])
xgb_eta <- as.numeric(xgb_grid$eta[best_xgb])
xgb_nrounds <- as.integer(xgb_grid$nrounds[best_xgb])

cat(sprintf("Tuned: RF mtry = %d | XGBoost max_depth = %d, eta = %.2f, nrounds = %d\n",
            rf_mtry, xgb_max_depth, xgb_eta, xgb_nrounds))
writeLines(c(
  "Tuned hyperparameters (selected on the validation set):",
  "  Logistic regression: plain GLM (no tuning)",
  sprintf("  Random forest:       mtry = %d, num.trees = %d", rf_mtry, rf_trees),
  sprintf("  XGBoost:             max_depth = %d, eta = %.2f, nrounds = %d",
          xgb_max_depth, xgb_eta, xgb_nrounds)),
  paste0(path_out, "tuned_hyperparameters.txt"))


#########################################################################}}}
##########   G)  Train each baseline three times, evaluate on test  ########
#########################################################################{{{

models <- c("Logistic regression", "Random forest", "XGBoost")

per_run <- list()
for (model_name in models) {
  for (seed in seq_len(n_repeats)) {
    rows <- oversampled_training_rows(seed)
    X_train <- X[rows, , drop = FALSE]
    y_train <- labels[rows]
    probs <- switch(model_name,
      "Logistic regression" = fit_logistic_regression(X_train, y_train, X_test),
      "Random forest" = fit_random_forest(X_train, y_train, X_test, seed, rf_mtry, rf_trees),
      "XGBoost" = fit_xgboost(X_train, y_train, X_test, seed, xgb_max_depth, xgb_eta, xgb_nrounds))
    scores <- all_metrics(labels_test, probs)
    per_run[[length(per_run) + 1]] <- data.frame(model = model_name, run = seed,
                                                 as.list(scores), check.names = FALSE)
    cat(sprintf("  %-20s run %d: ROC = %.4f  PR = %.4f  balAcc@0.2 = %.4f\n",
                model_name, seed, scores["ROC_AUC"], scores["PR_AUC"], scores["balanced_accuracy_0.2"]))
  }
}
per_run <- do.call(rbind, per_run)
write.csv(per_run, paste0(path_out, "benchmark_per_run.csv"), row.names = FALSE)

#-------------------------------------------
# summary: mean and sd per model, ANN appended
#-------------------------------------------
metrics <- setdiff(names(per_run), c("model", "run"))

summary_table <- do.call(rbind, lapply(models, function(model_name) {
  rows <- per_run[per_run$model == model_name, ]
  row <- data.frame(model = model_name, check.names = FALSE)
  for (mc in metrics) {
    row[[paste0(mc, "_mean")]] <- round(mean(rows[[mc]]), 4)
    row[[paste0(mc, "_sd")]] <- round(sd(rows[[mc]]), 4)
  }
  row
}))

ann_row <- data.frame(model = "ANN", check.names = FALSE)
for (mc in metrics) {
  ann_row[[paste0(mc, "_mean")]] <- round(unname(ann_scores[mc]), 4)
  ann_row[[paste0(mc, "_sd")]] <- NA
}
summary_table <- rbind(summary_table, ann_row)
write.csv(summary_table, paste0(path_out, "benchmark_summary.csv"), row.names = FALSE)

means_only <- summary_table[, c("model", paste0(metrics, "_mean"))]
names(means_only) <- c("model", metrics)
print(means_only, row.names = FALSE)

#########################################################################}}}
