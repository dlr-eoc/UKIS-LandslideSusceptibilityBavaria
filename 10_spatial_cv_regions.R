############################################################################
##########   SPATIAL LEAVE-ONE-REGION-OUT CROSS-VALIDATION      ############
##########   (SLOO-CV) OVER THE SEVEN REGIERUNGSBEZIRKE        ############

############################################################################
##########   LAST CHANGES:        08.08.2026                 ###############
##########   EDITOR:              Veronika Buchauer          ###############
############################################################################
# Nested leave-one-region-out CV with the published ANN architecture:
#   outer loop: each Regierungsbezirk is the test region once,
#   inner loop: each of the remaining six regions is the validation region
#               (early stopping) once, the other five are used for training.
#   -> 7 x 6 = 42 ANN fits; the six inner models are averaged per test region.
############################################################################
##########   A)  SETUP    ##################################################
#########################################################################{{{

rm(list = ls())

# clear the PROJ_LIB from env_variables
Sys.unsetenv("PROJ_LIB")
Sys.setenv(lang = "en_US")

run_cv <- FALSE

# Load libraries, check if need to install
list.of.packages <- c("rstudioapi", "DBI", "RSQLite")
new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]
if(length(new.packages)) install.packages(new.packages)

invisible(lapply(list.of.packages, library, character.only = TRUE))

# same TensorFlow backend as for 07_NN_keras.R
if (run_cv) {
  reticulate::use_condaenv("r-tensorflow", required = TRUE)   # adjust to your TensorFlow environment
  library(keras)
  library(tensorflow)
}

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
path_out <- "results/spatial_cv/"
dir.create(path_out, recursive = TRUE, showWarnings = FALSE)

# ANN as in 07_NN_keras.R
neurons <- c(200, 600, 450, 200, 75, 20)
dropout <- 0.45
epochs <- 100
patience <- 25
pos_frac <- 0.10          # minority fraction after oversampling
batch_size <- 512         # larger than the keras default to keep 42 fits feasible
seed <- 345
threshold <- 0.20

region_names <- c("91" = "Oberbayern", "92" = "Niederbayern", "93" = "Oberpfalz",
                  "94" = "Oberfranken", "95" = "Mittelfranken", "96" = "Unterfranken",
                  "97" = "Schwaben")


#########################################################################}}}
##########   C)  Metric functions                           ################
#########################################################################{{{

# ROC AUC via ranks (Mann-Whitney U)
roc_auc <- function(y, p) {
  n1 <- as.double(sum(y == 1)); n0 <- as.double(sum(y == 0))
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# PR AUC as average precision
pr_auc <- function(y, p) {
  if (sum(y == 1) == 0) return(NA_real_)
  o <- order(p, decreasing = TRUE); ys <- y[o]
  tp <- cumsum(ys == 1); fp <- cumsum(ys == 0)
  sum(diff(c(0, tp / sum(ys == 1))) * (tp / (tp + fp)))
}

confusion <- function(y, p, thr) {
  pp <- p >= thr
  TP <- sum(pp & y == 1); FP <- sum(pp & y == 0); TN <- sum(!pp & y == 0); FN <- sum(!pp & y == 1)
  sens <- TP / (TP + FN); spec <- TN / (TN + FP)
  c(sensitivity = sens, specificity = spec, balanced_accuracy = (sens + spec) / 2)
}

metric_row <- function(y, p) {
  c(n = length(y), n_pos = sum(y == 1), prevalence = mean(y == 1),
    ROC_AUC = roc_auc(y, p), PR_AUC = pr_auc(y, p), confusion(y, p, threshold))
}


#########################################################################}}}
##########   D)  Load data, select features, mask flat units  ##############
#########################################################################{{{

con <- dbConnect(SQLite(), path_slopeunits)
all_cols <- dbGetQuery(con, sprintf("PRAGMA table_info('%s')", layer_slopeunits))$name
feat <- grep("^D[0-9]{2}|^E[0-9]{2}", all_cols, value = TRUE)
feat <- feat[!grepl("^E24_precipitation", feat)]
feat <- feat[!grepl("^E19_lithology|geological_units_16cat|geological_units_34cat|^E21_soil_BGL", feat)]
read_cols <- unique(c("SU_ID", "georisk_landslide", feat))
d <- dbGetQuery(con, sprintf("SELECT %s FROM '%s'",
                             paste(sprintf('"%s"', read_cols), collapse = ", "), layer_slopeunits))
dbDisconnect(con)

# flat-area mask (same rule as in 07_NN_keras.R)
flat <- d$E23_landcover_Water_perc >= 0.9 | d$E23_landcover_Artificial_Land_perc >= 0.9 |
        (d$D04_slope_mean < 1 & d$D04_slope_sd < 0.5)
m <- d[!flat, ]
y <- as.numeric(m$georisk_landslide)
region <- region_names[as.character(floor(m$SU_ID / 1e9))]
Xraw <- as.matrix(m[, feat]); storage.mode(Xraw) <- "double"
cat(sprintf("Modelled units: %d | features: %d | landslides: %d\n", nrow(m), length(feat), sum(y)))

print(data.frame(region = names(table(region)),
                 n = as.integer(table(region)),
                 pct_pos = round(100 * tapply(y, region, mean), 2)), row.names = FALSE)


#########################################################################}}}
##########   E)  Nested leave-one-region-out CV              ###############
#########################################################################{{{

if (run_cv) {

  #-------------------------------------------
  # helpers: oversampling, z-score, ANN
  #-------------------------------------------
  oversample_rows <- function(rows, seed) {
    set.seed(seed)
    n <- length(rows)
    pos <- rows[y[rows] == 1]; neg <- rows[y[rows] == 0]
    c(sample(pos, size = round(pos_frac * n), replace = TRUE),
      sample(neg, size = round((1 - pos_frac) * n), replace = TRUE))
  }

  make_scaler <- function(rows) {
    mu <- colMeans(Xraw[rows, , drop = FALSE]); sdv <- apply(Xraw[rows, , drop = FALSE], 2, sd)
    sdv[sdv == 0 | is.na(sdv)] <- 1
    list(mu = mu, sd = sdv)
  }
  apply_scaler <- function(rows, sc)
    sweep(sweep(Xraw[rows, , drop = FALSE], 2, sc$mu, "-"), 2, sc$sd, "/")

  build_ann <- function(input_dim, seed) {
    k_clear_session(); tensorflow::set_random_seed(seed)
    model <- keras_model_sequential()
    model %>% layer_dense(units = neurons[1], activation = "relu", input_shape = input_dim,
                          kernel_initializer = initializer_he_normal()) %>%
      layer_dropout(rate = dropout)
    for (u in neurons[-1]) {
      model %>% layer_dense(units = u, activation = "relu",
                            kernel_initializer = initializer_he_normal()) %>%
        layer_dropout(rate = dropout)
    }
    model %>% layer_dense(units = 1, activation = "sigmoid")
    model %>% compile(loss = "binary_crossentropy", optimizer = optimizer_adam())
    model
  }

  # train on oversampled train_rows, early stopping on val_rows, predict test_rows
  fit_predict <- function(train_rows, val_rows, test_rows, seed) {
    bal <- oversample_rows(train_rows, seed)
    sc <- make_scaler(bal)
    Xtr <- apply_scaler(bal, sc); ytr <- y[bal]
    Xva <- apply_scaler(val_rows, sc); yva <- y[val_rows]
    Xte <- apply_scaler(test_rows, sc)
    model <- build_ann(ncol(Xtr), seed)
    cbs <- list(callback_early_stopping(monitor = "val_loss", patience = patience, min_delta = 0.001),
                callback_reduce_lr_on_plateau())
    model %>% fit(Xtr, ytr, epochs = epochs, validation_data = list(Xva, yva),
                  batch_size = batch_size, verbose = 0, callbacks = cbs, shuffle = TRUE)
    as.numeric(predict(model, Xte, verbose = 0))
  }

  #-------------------------------------------
  # CV loop
  #-------------------------------------------
  regions <- sort(unique(region))
  by_fold <- list()
  ens_pred <- list()
  fold_i <- 0

  for (test_r in regions) {
    test_rows <- which(region == test_r)
    remaining <- setdiff(regions, test_r)
    test_pred_stack <- matrix(NA_real_, nrow = length(test_rows), ncol = length(remaining))
    cat(sprintf("\n==== test region: %s (n=%d, pos=%d) ====\n",
                test_r, length(test_rows), sum(y[test_rows])))

    for (j in seq_along(remaining)) {
      val_r <- remaining[j]
      train_rows <- which(region %in% setdiff(remaining, val_r))
      val_rows <- which(region == val_r)
      fold_i <- fold_i + 1
      p_test <- fit_predict(train_rows, val_rows, test_rows, seed = seed + fold_i)
      test_pred_stack[, j] <- p_test
      mr <- metric_row(y[test_rows], p_test)
      by_fold[[length(by_fold) + 1]] <- data.frame(test_region = test_r, val_region = val_r,
                                                   as.list(round(mr, 4)), check.names = FALSE)
      cat(sprintf("  val=%-13s ROC=%.3f PR=%.3f balAcc=%.3f\n",
                  val_r, mr["ROC_AUC"], mr["PR_AUC"], mr["balanced_accuracy"]))
    }

    # ensemble of the six inner models
    ens_pred[[length(ens_pred) + 1]] <- data.frame(
      SU_ID = m$SU_ID[test_rows], region = test_r, y = y[test_rows], pred = rowMeans(test_pred_stack))
  }

  write.csv(do.call(rbind, by_fold), paste0(path_out, "spatialcv_metrics_by_fold.csv"), row.names = FALSE)
  saveRDS(do.call(rbind, ens_pred), paste0(path_out, "spatialcv_oof_predictions.rds"))
}


#########################################################################}}}
##########   F)  Metrics per region and pooled               ###############
#########################################################################{{{

# out-of-fold predictions: every unit predicted once by a model trained without its region
oof <- readRDS(paste0(path_out, "spatialcv_oof_predictions.rds"))
regions <- sort(unique(oof$region))

by_region <- do.call(rbind, lapply(regions, function(r) {
  s <- oof[oof$region == r, ]
  data.frame(test_region = r, as.list(round(metric_row(s$y, s$pred), 4)), check.names = FALSE)
}))
write.csv(by_region, paste0(path_out, "spatialcv_metrics_by_region.csv"), row.names = FALSE)

pooled <- data.frame(scope = "pooled_spatial_CV",
                     as.list(round(metric_row(oof$y, oof$pred), 4)), check.names = FALSE)
write.csv(pooled, paste0(path_out, "spatialcv_pooled.csv"), row.names = FALSE)

print(by_region, row.names = FALSE)
print(pooled, row.names = FALSE)


#########################################################################}}}
##########   G)  Region diagnostics: setting of the landslides  ############
#########################################################################{{{

#-------------------------------------------
# cross-validated susceptibility of each region's own landslide units
#-------------------------------------------
fe <- m[, c("SU_ID", "D04_slope_mean", "D01_elevation_mean")]
dd <- merge(oof, fe, by = "SU_ID")
pos <- dd[dd$y == 1, ]

prof <- do.call(rbind, lapply(regions, function(r) {
  p <- pos[pos$region == r, ]
  data.frame(region = r, n_pos = nrow(p),
             prevalence_pct = round(100 * mean(dd$y[dd$region == r]), 2),
             med_pred_pos = round(median(p$pred), 3),
             share_missed_0.2 = round(mean(p$pred < threshold), 2),
             med_slope_pos = round(median(p$D04_slope_mean), 1),
             med_elev_pos = round(median(p$D01_elevation_mean), 0))
}))
print(prof, row.names = FALSE)
write.csv(prof, paste0(path_out, "region_landslide_profile.csv"), row.names = FALSE)

#-------------------------------------------
# categorical setting of the landslides in Niederbayern vs. all other regions
# (area shares of geology, rock type, permeability, soil and land cover)
#-------------------------------------------
cat_cols <- grep("^E20_geological_units_6cat|^E19_geochemical_rock_type|^E19_permeability|^E21_soil_BR|^E23_landcover",
                 all_cols, value = TRUE)
con <- dbConnect(SQLite(), path_slopeunits)
ps <- dbGetQuery(con, sprintf("SELECT SU_ID, %s FROM '%s' WHERE georisk_landslide = 1",
                              paste(sprintf('"%s"', cat_cols), collapse = ", "), layer_slopeunits))
dbDisconnect(con)

is_nb <- floor(ps$SU_ID / 1e9) == 92
setting <- data.frame(
  feature = cat_cols,
  share_niederbayern = round(sapply(cat_cols, function(c) mean(ps[[c]][is_nb])), 3),
  share_other = round(sapply(cat_cols, function(c) mean(ps[[c]][!is_nb])), 3))
setting$diff <- round(setting$share_niederbayern - setting$share_other, 3)
setting <- setting[order(-abs(setting$diff)), ]
write.csv(setting, paste0(path_out, "region_landslide_setting_diff.csv"), row.names = FALSE)
print(head(setting, 8), row.names = FALSE)


#########################################################################}}}
##########   H)  Plot: CV susceptibility of landslide units  ###############
#########################################################################{{{

pos$region <- factor(pos$region, levels = names(sort(tapply(pos$pred, pos$region, median))))

png(paste0(path_out, "fig_spatialcv_pred_of_landslides.png"),
    width = 15, height = 9.205, units = "cm", res = 600, pointsize = 10)
par(mar = c(4.0, 7.0, 0.2, 1.0), family = "serif")
boxplot(pred ~ region, data = pos, horizontal = TRUE, las = 1, outline = FALSE,
        col = "#9ec3de", border = "#4179a7", ylab = "",
        xlab = "Spatial-CV predicted susceptibility of landslide units")
abline(v = threshold, col = "#67000d", lty = 2, lwd = 2)
text(threshold + 0.005, 0.6, "0.20 threshold", col = "#67000d", pos = 4, cex = 0.8, xpd = TRUE)
dev.off()

#########################################################################}}}
