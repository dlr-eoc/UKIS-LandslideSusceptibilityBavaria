
##########   CALCULATION OF SUSCEPTIBILITY ANN MODEL, SHAP #################
##########   AND RESULT VALIDATION   #######################################

############################################################################
##########   LAST CHANGES:        06.09.2024                 ###############
##########   EDITOR:              Veronika Buchauer          ###############
############################################################################
##########   A)  SETUP    ##################################################
#########################################################################{{{

rm(list = ls())

# clear the PROJ_LIB from env_variables before doing library(rgdal)
Sys.unsetenv("PROJ_LIB")
Sys.setenv(lang = "en_US")

# install and load packages
list.of.packages <- c(
  "caret",
  "rstudioapi",
  "yaml",
  "terra",
  "sf",
  "ggplot2",
  "dplyr",
  #"tidyr",
  "readr",
  "purrr",
  "tibble",
  "stringr",
  "forcats",
  #  "hrbrthemes",
  "viridis",
  "gridExtra",
  "keras",
  "lwgeom",
  "extrafont",
  "RColorBrewer",
  "pROC",
  "lhs",
  "ROSE",
  "PRROC"
)

new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]

if(length(new.packages)) {
  install.packages(new.packages, dep=TRUE)
}
invisible(lapply(list.of.packages, library, character.only = TRUE))

# installing tensorflow: https://tensorflow.rstudio.com/install/
# install.packages("remotes")
# remotes::install_github("rstudio/tensorflow")   # option 3: no updates
# reticulate::install_python()
# install_keras()
library(tensorflow)

# set seed
set.seed(345)

# prevents scientific notation in strings
options(scipen=999)

getwd()


#########################################################################}}}
##########   B)  Prepare paths                          ####################
#########################################################################{{{

# paths to run locally 
setwd(dirname(getActiveDocumentContext()$path))
data_paths <- yaml.load_file("config.yml")
current_directory <- paste0(getwd(),'/')
path_slopeunits_cov <- paste0(data_paths$data_drive, data_paths$slopeunits_with_covariates)
path_alkis <- paste0(data_paths$alkis_boundaries_prep)

path_out <- paste0(data_paths$data_drive, data_paths$output_ML_models)
path_tmp <- paste0(data_paths$data_drive, data_paths$output_ML_models_tmp)


#########################################################################}}}
##########   C)  Preparing and splitting data                 ##############
#########################################################################{{{

#-------------------------------------------
# crop data to Bavarian border to avoid wrong predictions for slope units outside border
#-------------------------------------------

slopeunits_orig <- st_read(paste0(path_slopeunits_cov, "slopeunits_with_covariates_Bavaria.gpkg"))

# load sf of Bavaria
alkis_bayern <- st_read(path_alkis, layer = "alkis_bayern")
alkis_bayern <- alkis_bayern[,!grepl("pop|age|youth|income", names(alkis_bayern))][1,]

# Calculate the intersection of each polygon with Bavaria
intersections <- st_intersection(slopeunits_orig, alkis_bayern)

# Calculate the area of the intersections
intersections$intersect_area <- st_area(intersections)

# Calculate the proportion of slopeunits area that is within Bavaria, only keep if at least 10% of its area is inside the border
slopeunits <- intersections %>%
  mutate(proportion_inside = as.numeric(intersect_area / E22_slopeunit_size)) %>%
  filter(proportion_inside >= 0.10)

st_write(slopeunits, paste0(path_slopeunits_cov, "slopeunits_with_covariates_Bavaria_cropped.gpkg"), format = "GPKG", overwrite = TRUE, append = FALSE)


#-------------------------------------------
# load data, set aoi and select features
#-------------------------------------------

# read already cropped slope units
slopeunits <- st_read(paste0(path_slopeunits_cov, "slopeunits_with_covariates_Bavaria_cropped.gpkg"))

slopeunits <- slopeunits %>% select(!c(gml_id,oid,aktualit,art,name,rs,mun_code,lk_name,intersect_area,proportion_inside))

# decide how many categories for geological_units should be used (6, 16, 34)
slopeunits <- slopeunits %>%
  select(!starts_with(c("E20_geological_units_34cat", "E20_geological_units_16cat")))

# decide which version of soil variable should be used (BGL with 26 categories or BR with 13 categories)
slopeunits <- slopeunits %>%
  select(!starts_with("E21_soil_BGL"))

# try without lithology (189 less features for model)
slopeunits <- slopeunits %>%
  select(!starts_with("E19_lithology"))


#-------------------------------------------------
# split training and test data
#-------------------------------------------------
test_split = 0.2      
validation_split = 0.1 

# drop observations that cant have landslides: +90% covered with water, urban settlements, 0-1° of slope and low standard deviation of slope
slopeunits_notflat <- slopeunits %>% 
  filter(E23_landcover_Water_perc < 0.9) %>%
  filter(E23_landcover_Artificial_Land_perc < 0.9) %>%
  filter(!(D04_slope_mean < 1 & D04_slope_sd < 0.5))
slopeunits_flat <- slopeunits %>% 
  filter(E23_landcover_Water_perc >= 0.9 | E23_landcover_Artificial_Land_perc >= 0.9 | (D04_slope_mean < 1 & D04_slope_sd < 0.5))

# random split into training+validation and test data
train_test <- caret::createDataPartition(slopeunits_notflat$georisk_landslide, p = (1-test_split), list = FALSE)
slopeunits_train_geom <- slopeunits_notflat[train_test,]
slopeunits_test_geom <- slopeunits_notflat[-train_test,]

# random split into training and validation data
train_val <- caret::createDataPartition(slopeunits_train_geom$georisk_landslide, p = validation_split, list = FALSE)
slopeunits_val_geom <- slopeunits_train_geom[train_val,]
slopeunits_train_geom <- slopeunits_train_geom[-train_val,]

# alternatively train on 6 Regierungsbezirke and test on 1
#slopeunits_train_geom <- slopeunits_notflat %>% filter(!str_starts(SU_ID, "94"))
#slopeunits_test_geom <- slopeunits_notflat %>% filter(str_starts(SU_ID, "94"))

# convert sf to data.frame without geometry
slopeunits_train <-  slopeunits_train_geom %>% as.data.frame() %>% select(-geom)
slopeunits_test <-  slopeunits_test_geom %>% as.data.frame() %>% select(-geom)
slopeunits_val <-  slopeunits_val_geom %>% as.data.frame() %>% select(-geom)


#-------------------------------------------------
# balance data, oversample Ones and/or undersample Zeros
#-------------------------------------------------
sum(slopeunits_train$georisk_landslide)/nrow(slopeunits_train)
cols_NA <- names(slopeunits_train)[sapply(slopeunits_train, function(x) any(is.na(x)))]

# manually randomly oversample Ones and randomly undersample Zeros
slopeunits_train_balanced1 <- slopeunits_train %>% filter(georisk_landslide == 1)
slopeunits_train_balanced1 <- slopeunits_train_balanced1[sample(nrow(slopeunits_train_balanced1), size = 0.1*nrow(slopeunits_train), replace = TRUE),]

slopeunits_train_balanced0 <- slopeunits_train %>% filter(georisk_landslide == 0)
slopeunits_train_balanced0 <- slopeunits_train_balanced0[sample(nrow(slopeunits_train_balanced0), size = 0.9*nrow(slopeunits_train), replace = TRUE),]

slopeunits_train_balanced <- rbind(slopeunits_train_balanced1,slopeunits_train_balanced0)

# dont resample at all
# slopeunits_train_balanced <- slopeunits_train

# evaluate new percentage 
sum(slopeunits_train_balanced$georisk_landslide)/nrow(slopeunits_train_balanced)


#-------------------------------------------------
# save x and y as matrices and vectors
#-------------------------------------------------
# select columns to be used as input features and as y
x_train_unbalanced <- slopeunits_train%>%
  select(matches("^D\\d{2}|^E\\d{2}")) %>% 
  select(-matches("^E24_precipitation")) %>%
  as.matrix()
x_train <- slopeunits_train_balanced%>%
  select(matches("^D\\d{2}|^E\\d{2}")) %>% 
  select(-matches("^E24_precipitation")) %>%
  as.matrix()
x_test <- slopeunits_test%>%
  select(matches("^D\\d{2}|^E\\d{2}")) %>% 
  select(-matches("^E24_precipitation")) %>%
  as.matrix()
x_val <- slopeunits_val%>%
  select(matches("^D\\d{2}|^E\\d{2}")) %>% 
  select(-matches("^E24_precipitation")) %>%
  as.matrix()
x <- rbind(x_train, x_test , x_val)

y_train_unbalanced <- c(slopeunits_train[,"georisk_landslide"])
y_train <- c(slopeunits_train_balanced[,"georisk_landslide"])
y_test <- c(slopeunits_test[,"georisk_landslide"])
y_val <- c(slopeunits_val[,"georisk_landslide"])

y <- c(y_train, y_test, y_val)


#-------------------------------------------------
# Standardization of x data 
#-------------------------------------------------
x_mean <- apply(x, 2, mean)
x_sd <- apply(x, 2, sd)

# normalize the input features for training data
x_train_norm <- matrix(ncol = ncol(x_train), nrow = nrow(x_train), dimnames = list(rownames(x_train), colnames(x_train)))
for(column in 1:ncol(x_train)){
  x_train_norm[,column] <- (x_train[,column] - x_mean[column])/x_sd[column]
}
# discard variables where all observations in training data are NA
x_train_norm <- x_train_norm[, !apply(x_train_norm, 2, function(x) all(is.na(x)))]


# normalize the input features of test data, for comparability still using mean and sd of whole data
x_test_norm <- matrix(ncol = ncol(x_test), nrow = nrow(x_test), dimnames = list(rownames(x_test), colnames(x_test)))
for(column in 1:ncol(x_test)){
  x_test_norm[,column] <- (x_test[,column] - x_mean[column])/x_sd[column]
}
# keep same columns as in training data
x_test_norm <- x_test_norm[,colnames(x_train_norm)]


# normalize the input features of validation data, for comparability still using mean and sd of whole data
x_val_norm <- matrix(ncol = ncol(x_val), nrow = nrow(x_val), dimnames = list(rownames(x_val), colnames(x_val)))
for(column in 1:ncol(x_val)){
  x_val_norm[,column] <- (x_val[,column] - x_mean[column])/x_sd[column]
}
# keep same columns as in training data
x_val_norm <- x_val_norm[,colnames(x_train_norm)]


# normalize the input features of unbalanced training data, for comparability still using mean and sd of whole data
x_train_unbalanced_norm <- matrix(ncol = ncol(x_train_unbalanced), nrow = nrow(x_train_unbalanced), dimnames = list(rownames(x_train_unbalanced), colnames(x_train_unbalanced)))
for(column in 1:ncol(x_train_unbalanced)){
  x_train_unbalanced_norm[,column] <- (x_train_unbalanced[,column] - x_mean[column])/x_sd[column]
}
# keep same columns as in training data
x_train_unbalanced_norm <- x_train_unbalanced_norm[,colnames(x_train_norm)]

x_notnorm_unbalanced <- rbind(x_train_unbalanced, x_test, x_val)


#########################################################################}}}
##########   D)  use hyperparameters to build and fit the ANN   ######
#########################################################################{{{

# parameters for model
hyperparameters <- list(
  epochs = 100,
  hidden_layers = 5,
  neurons = c(200, 600, 450, 200, 75, 20),
  dropout = 0.45,
  learning_rate = 0.001,
  val_split = 0.1
)

# data for the model
data <- list(x_train = x_train_norm,
             x_test = x_test_norm,
             x_val = x_val_norm,
             y_train = y_train,
             y_test = y_test,
             y_val = y_val,
             x_train_unbalanced = x_train_unbalanced_norm,
             y_train_unbalanced = y_train_unbalanced,
             x_notnorm_unbalanced = x_notnorm_unbalanced)


#### build model architecture #############
tf$keras$backend$clear_session()  

model <- keras_model_sequential()

  # Input layer
  model %>% layer_dense(units = hyperparameters$neurons[1], 
                        activation = 'relu', 
                        input_shape = ncol(data$x_train), 
                        kernel_initializer = initializer_he_normal()) %>%
    layer_dropout(rate = hyperparameters$dropout)
  
  # Hidden layers
  for (i in 1:hyperparameters$hidden_layers) {
    model %>% layer_dense(units = hyperparameters$neurons[i+1], 
                          activation = 'relu',
                          kernel_initializer = initializer_he_normal()) %>%
      layer_dropout(rate = hyperparameters$dropout)
  }
  
  # Output layer
  model %>% layer_dense(units = 1, activation = 'sigmoid')
 
 
  
  # Compile model
  model %>% compile(
    #loss = tf$keras$losses$BinaryFocalCrossentropy(apply_class_balancing = TRUE)$call,
    loss = "binary_crossentropy", 
    optimizer = optimizer_adam(learning_rate = hyperparameters$learning_rate),
  )
  
  earlyStopping <-  callback_early_stopping(
    monitor = "val_loss",
    patience = 25,
    #restore_best_weights = TRUE,
    min_delta = 0.001
  )
  
  reduceLR <- callback_reduce_lr_on_plateau()
  
  # Train model
  history <- model %>% fit(
    data$x_train, data$y_train,
    epochs = hyperparameters$epochs,
    validation_data = list(data$x_val, data$y_val),
    verbose = 1,
    callbacks = list(earlyStopping, reduceLR),
    shuffle = TRUE
  )
  
keras::save_model_tf(model, paste0(path_out, "saved_models/model7"))
model <- load_model_tf(paste0(path_out, "saved_models/model7"))

#-------------------------------------------
# evaluate results of the model
#-------------------------------------------
  pred_test <- as.numeric(model %>% predict(data$x_test))
  
  # Evaluate model with ROC-AUC and loss
  eval_results <- model %>% evaluate(data$x_test, data$y_test, verbose = 0)
  auc_roc <- roc(data$y_test, pred_test)
  plot(auc_roc)
  cat("loss = ", eval_results["loss"], "AUC = ", auc_roc$auc)
  
  # precision recall curve and PR-AUC
  # scores have to be split by class (scores.class0 = positives)
  pr <- pr.curve(scores.class0 = pred_test[data$y_test == 1], scores.class1 = pred_test[data$y_test == 0], curve = TRUE)
  plot(pr)
  pr
  
  # Brier score -> find ich nicht so sinnvoll, ich versteh nicht wo BS imbalanced Daten gut vertritt
  brier_score <- function(y_pred, y_true) {
    mean((y_pred - y_true)^2)
  }
  brier_skill_score <- function(y_pred, y_true){
    BS <- mean((y_pred - y_true)^2)
    BS_ref <- mean((mean(y_true) - y_true)^2)
    BSS <- 1- (BS/BS_ref)
    return(BSS)
  }
  brier_score(pred_test, data$y_test)
  brier_skill_score(pred_test, data$y_test)
  
  # plot distribution of predicted susceptibilities
  plot(density(pred_test[data$y_test == 1]), main = "PDF of Predicted Susceptibility, test data")
  lines(density(pred_test[data$y_test == 0]), col = "red")
  max(pred_test)
  
  # Confusion matrix using certain threshold
  thres <- 0.2
  confusionMatrix(as.factor(as.vector(model %>% predict(data$x_test) %>% `>`(thres) %>% k_cast("int32"))), as.factor(data$y_test))
  thres <- 0.25
  confusionMatrix(as.factor(as.vector(model %>% predict(data$x_test) %>% `>`(thres) %>% k_cast("int32"))), as.factor(data$y_test))
  thres <- 0.15
  confusionMatrix(as.factor(as.vector(model %>% predict(data$x_test) %>% `>`(thres) %>% k_cast("int32"))), as.factor(data$y_test))
  thres <- 0.5
  confusionMatrix(as.factor(as.vector(model %>% predict(data$x_test) %>% `>`(thres) %>% k_cast("int32"))), as.factor(data$y_test))
  

#########################################################################}}}
##########   E)  predict and plot results for whole data    ###############
#########################################################################{{{

data$x_unbalanced <- rbind(data$x_train_unbalanced, data$x_test, data$x_val)
data$y_unbalanced <- c(data$y_train_unbalanced, data$y_test, data$y_val)
pred_train <- model %>% predict(data$x_train_unbalanced)
pred_val <- model %>% predict(data$x_val)
data$pred <- rbind(pred_train, pred_test, pred_val)


# Plot distribution of predictions as histogram
hist(data$pred[data$y_unbalanced == 1], main = "Histogram of Predicted Susceptibility",
     xlab = "Predicted Values", ylab = "Frequency (y == 1)", col = "darkblue", xlim = range(data$pred),
    freq = TRUE)
# Add secondary y-axis for the second histogram
par(new = TRUE)
hist(data$pred[data$y_unbalanced == 0], main = "",
     xlab = "", ylab = "", col = "red", xlim = range(data$pred),
     freq = TRUE, axes = FALSE)
# Plot the histogram for y == 0
axis(side = 4)
mtext("Frequency (y == 0)", side = 4, line = 3)
legend("topright", legend = c("y == 1", "y == 0"), fill = c("darkblue", "red"))


# merge predicted susceptibility to slopeunit dataset
slopeunits_train_pred <- slopeunits_train_geom 
slopeunits_test_pred <- slopeunits_test_geom
slopeunits_val_pred <- slopeunits_val_geom
slopeunits_flat_pred <- slopeunits_flat
slopeunits_train_pred$pred <- as.numeric(pred_train)
slopeunits_test_pred$pred <- as.numeric(pred_test)
slopeunits_val_pred$pred <- as.numeric(pred_val)
slopeunits_flat_pred$pred <- as.numeric(0)
slopeunits_notflat_pred <- rbind(slopeunits_train_pred, slopeunits_test_pred, slopeunits_val_pred)
slopeunits_pred <- rbind(slopeunits_train_pred, slopeunits_test_pred, slopeunits_val_pred, slopeunits_flat_pred)
slopeunits_pred_sf <- st_as_sf(slopeunits_pred)

# export the susceptibility prediction in GPKG
slopeunits_pred <- st_cast(slopeunits_pred, "POLYGON")
st_write(slopeunits_pred, paste0(path_out, "slopeunits_Bayern_pred_final.gpkg"), format = "GPKG", overwrite = TRUE, append = FALSE)

#### PLOTS #############
# Density plot of the predictions 
density_ypred <- ggplot(slopeunits_pred, aes(x = pred)) +
  geom_density(linewidth = 1.7) +
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Density of Predicted Susceptibility")) +
  xlab("Predicted Susceptibility") +
  ylab("Density") +
  theme(legend.position = "none", 
        plot.title = element_text(face = "bold", size = 21, hjust = 0.5), 
        axis.title.x = element_text(vjust=0, size = 19, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 19, face = "italic"),
        panel.grid.major = element_line(size = 0.5), 
        panel.grid.minor = element_line(size = 0.2))
print(density_ypred) 
ggsave(paste0(path_out, "plots/densityplot_ypred_Bavaria.png"), dpi = 500, width = 20, height = 15, units = "cm")


# BOXPLOTS AND INVERTED HISTOGRAM
boxplot_ypred <- ggplot(slopeunits_pred, aes(group = as.factor(georisk_landslide), y = pred, fill = as.factor(georisk_landslide))) +
  geom_boxplot() +
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Boxplot of Predicted Susceptibility")) +
  ylab("Predicted Susceptibility") +
  scale_fill_manual(name = "", labels = c("No Landslide", "Landslide"), values = c("#f9eecc","#933164")) +
  theme(legend.position = "bottom", 
        plot.title = element_text(face = "bold", size = 17, hjust = 0.5), 
        axis.title.x = element_blank(),
        axis.title.y = element_text(vjust=2, size = 15, face = "italic"),
        axis.text.x = element_blank(), 
        axis.text.y = element_text(size = 13), 
        axis.ticks.x = element_blank(),
        panel.grid.major = element_line(size = 0.5), 
        panel.grid.minor = element_line(size = 0.2),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        legend.text = element_text(size = 14))
print(boxplot_ypred) 
ggsave(paste0(path_out, "plots/boxplot_ypred_Bavaria.png"), dpi = 500, width = 11, height = 10, units = "cm")

# histogram of the predictions 
hist_ypred <- ggplot(slopeunits_pred, aes(y = pred, fill = as.factor(georisk_landslide), color = as.factor(georisk_landslide))) +
  geom_histogram(bins = 10, position = "identity", alpha = 0.5, aes(x=..density..)) +
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Histogram of Predicted Susceptibility")) +
  scale_fill_manual(name = "", labels = c("No Landslide", "Landslide"), values = c("#f5e2a9","#933164")) +
  scale_color_manual(name = "", labels = c("No Landslide", "Landslide"), values = c("#e7b92e","#762750")) +
  theme(legend.position = "none", 
        plot.title = element_blank(), 
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_blank(), 
        axis.ticks.x = element_blank(),
        axis.text.y = element_blank(), 
        axis.ticks.y = element_blank(),        
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major = element_line(size = 0.5), 
        panel.grid.minor = element_line(size = 0.2))
print(hist_ypred) 
ggsave(paste0(path_out, "plots/histogram_ypred_Bavaria.png"), dpi = 500, width = 10, height = 10, units = "cm")


# map the predicted susceptibility
map_risk <- ggplot(slopeunits_pred_sf) +
  geom_sf(aes(fill = pred, geometry = geometry), color = NA) +
  #scale_fill_gradientn(colours = terrain.colors(10)) +
  scale_fill_gradient(low = "white", high = "#67000d", na.value = "black") +
  theme_minimal(base_family = "Times New Roman") +
  labs(fill = "Pred. Susceptibility") +
  ggtitle(paste("Predicted Susceptibility in Bavaria")) +
  #annotate("text", x = 612000, y = 5590000, label = paste("100 Epochs \n 200-600-450-200-75-20"), color = "#666666", size = 4.2, family = "Times New Roman") +
  theme(plot.title = element_text(face = "bold", size = 15, hjust = 0.5), 
        axis.title.x = element_blank(),
        axis.text.x = element_blank(), 
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(), 
        axis.ticks.y = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        legend.title = element_text(size = 12))
print(map_risk) 
ggsave(paste0(path_out, "plots/susceptibility_map_Bavaria", "_100epochs_200_600_450_200_75_20.png"), dpi = 500, width = 21, height = 15, units = "cm")



#########################################################################}}}
##########   F)  validate results with updated LfU GEORISK objects  ########
#########################################################################{{{
georisk_update <- st_read(paste0(current_directory, data_paths$georisk_objects_prep_update_val))

# filter by relevant landslide types
landslide_types <- c("Earth flow", "Flow", "Flow slide, slope type debris flow", "Complex landslide", 
  "Creep", "Debris Flow", "Rotational landslide", "Slide, general", "Slide, uncertain", "Sagging", "Translational landslide")
georisk_update <- georisk_update %>% filter(HPTBEWPROZ %in% landslide_types)

# add a variable whether slopeuntis contains a new landslide or not
slopeunits_pred_sf$new_georisk_landslide <- st_contains(slopeunits_pred_sf, georisk_update, sparse = FALSE) %>% rowSums() > 0
sum(slopeunits_pred_sf$new_georisk_landslide)

# add a factor whether slope unit contains no, old or new landslide
slopeunits_pred_sf <- slopeunits_pred_sf %>% mutate(old_new_landslide = case_when(
  georisk_landslide == 0 & new_georisk_landslide == 0 ~ 0,
  georisk_landslide == 1 ~ 1,
  georisk_landslide == 0 & new_georisk_landslide == 1 ~ 2,
)) 

# calculate mean predicted susceptibility for areas with new landslides
mean(slopeunits_pred_sf$pred[slopeunits_pred_sf$new_georisk_landslide])

# table predictions using certain threshold
thres <- 0.15
slopeunits_updated <- slopeunits_pred_sf %>% filter(new_georisk_landslide) %>% mutate(pred_thres = ifelse(pred > thres, 1, 0))
table(slopeunits_updated$pred_thres, slopeunits_updated$new_georisk_landslide)

# density plot showing predicted susceptibility in those areas where slopeunits happened
density_ypred_update <- ggplot(slopeunits_updated, aes(x = pred)) +
  geom_density(linewidth = 1.5, trim = TRUE) +
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Predicted Susceptibility for Updated LfU Landslides")) +
  xlab("Predicted Susceptibility") +
  ylab("Density") +
  #xlim(range(abc$x)) +
  #geom_text(data = annotations, aes(x = x, y = y, label = paste(label, x)), size = 5, fontface = "italic") +
  theme(legend.position = "none", 
        plot.title = element_text(face = "bold", size = 21, hjust = 0.5), 
        axis.title.x = element_text(vjust=0, size = 19, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 19, face = "italic"),
        axis.text = element_text(size = 17),
        panel.grid.major = element_line(size = 0.5), 
        panel.grid.minor = element_line(size = 0.2))
print(density_ypred_update) 
ggsave(paste0(path_out, "plots/densityplot_ypred_validation_Bavaria.png"), dpi = 500, width = 21, height = 15, units = "cm")

# histogram showing predicted susceptibility in those areas where slopeunits happened
hist_ypred_update <- ggplot(slopeunits_updated, aes(x = pred)) +
  geom_histogram(bins = 50, col = "#7da9cd", fill = "#4179a7", closed = "left", aes(y=..density..)) +
  #geom_density() +
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Predicted Susceptibility for Updated LfU Landslides")) +
  xlab("Predicted Susceptibility") +
  ylab("Count") +
  theme(legend.position = "none", 
        plot.title = element_text(face = "bold", size = 22, hjust = 0.5), 
        axis.title.x = element_text(vjust=0, size = 20, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 20, face = "italic"),
        axis.text = element_text(size = 18),
        panel.grid.major = element_line(size = 0.5), 
        panel.grid.minor = element_line(size = 0.2))+
  annotate("text", x = min(slopeunits_updated$pred), y = -0.25, label = paste("Min:", round(min(slopeunits_updated$pred), 2)), color = "black", size = 6.5, family = "Times New Roman")+ 
  annotate("text", x = mean(slopeunits_updated$pred), y = -0.25, label = paste("Mean:", round(mean(slopeunits_updated$pred), 2)), color = "black", size = 6.5, family = "Times New Roman") +
  annotate("text", x = max(slopeunits_updated$pred), y = -0.25, label = paste("Max:", round(max(slopeunits_updated$pred), 2)), color = "black", size = 6.5, family = "Times New Roman") 
print(hist_ypred_update) 
ggsave(paste0(path_out, "plots/histogram_ypred_validation_Bavaria_blue.png"), dpi = 500, width = 21, height = 15, units = "cm")

hist_ypred_update <- ggplot(slopeunits_updated, aes(x = pred)) +
  geom_histogram(bins = 50, col = "#fbba1f", fill = "#fca108", closed = "left", aes(y=..density..)) +
  #geom_density() +
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Predicted Susceptibility for Updated LfU Landslides")) +
  xlab("Predicted Susceptibility") +
  ylab("Count") +
  theme(legend.position = "none", 
        plot.title = element_text(face = "bold", size = 22, hjust = 0.5), 
        axis.title.x = element_text(vjust=0, size = 20, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 20, face = "italic"),
        axis.text = element_text(size = 18),
        panel.grid.major = element_line(size = 0.5), 
        panel.grid.minor = element_line(size = 0.2))+
  annotate("text", x = min(slopeunits_updated$pred), y = -0.25, label = paste("Min:", round(min(slopeunits_updated$pred), 2)), color = "black", size = 6.5, family = "Times New Roman")+ 
  annotate("text", x = mean(slopeunits_updated$pred), y = -0.25, label = paste("Mean:", round(mean(slopeunits_updated$pred), 2)), color = "black", size = 6.5, family = "Times New Roman") +
  annotate("text", x = max(slopeunits_updated$pred), y = -0.25, label = paste("Max:", round(max(slopeunits_updated$pred), 2)), color = "black", size = 6.5, family = "Times New Roman") 
print(hist_ypred_update) 
ggsave(paste0(path_out, "plots/histogram_ypred_validation_Bavaria_orange.png"), dpi = 500, width = 21, height = 15, units = "cm")


# function to adjust variable names
prep_features <- function(x) {
  feature <- substr(x, 5, nchar(x))
  feature <- ifelse(grepl("^[0-9]", feature), substr(feature, 3, nchar(feature)), feature)
  feature <- gsub("_", " ", feature)
  
  if(grepl("^soil BR", feature)){
    feature <- gsub("^.{8}", "", feature)
    feature <- gsub("2 Bodenregionen der ueberregionalen Flusslandschaften", "soil: supraregional river landscapes", feature)
    feature <- gsub("3 Bodenregionen der Jungmoraenenlandschaften", "soil: young moraine landscapes", feature)
    feature <- gsub("4 Bodenregionen der Altmoraenenlandschaften", "soil: old moraine landscapes", feature)
    feature <- gsub("5 Bodenregionen der Deckenschotterplatten und Tertiaerhuegellaender im Alpenvorland", "soil: blanket gravel plates and tertiary hills in the Alpine foothills", feature)
    feature <- gsub("6 Bodenregionen der Loess und Sandloesslandschaften", "soil: loess and sandy loess landscapes", feature)
    feature <- gsub("7 Bodenregionen der Berg und Huegellaender mit hohem Anteil an nichtmetamorphen Sedimentgesteinen im Wechsel mit Loess", "soil: mountain and hilly landscapes with a high proportion of non-metamorphic sedimentary rocks alternating with loess", feature)
    feature <- gsub("8 Bodenregionen der Berg und Huegellaender mit hohem Anteil an nichtmetamorphen carbonatischen Gesteinen", "soil: mountain and hilly landscapes with a high proportion of non-metamorphic carbonate rocks", feature)
    feature <- gsub("9 Bodenregionen der Berg und Huegellaender mit hohem Anteil an nichtmetamorphen Sand Schluff Ton und Mergelgesteinen", "soil: mountain and hill countries with a high proportion of non-metamorphic sand silt clay and marl rocks", feature)
    feature <- gsub("10 Bodenregionen der Berg und Huegellaender mit hohem Anteil an Magmatiten und Metamorphiten", "soil: mountain and hill countries with a high proportion of igneous and metamorphic rocks", feature)
    feature <- gsub("11 Bodenregionen der Berg und Huegellaender mit hohem Anteil an Ton und Schluffschiefern", "soil: mountain and hilly countries with a high proportion of clay and silty shales", feature)
    feature <- gsub("12 Bodenregionen der Alpen", "soil: Alps", feature)
    feature <- gsub("Anthropogen ueberpraegte Boeden", "soil: anthropogenically overprinted soils", feature)
    feature <- gsub("Gewaesser", "soil: water", feature)
  } 
  if (grepl("^landcover", feature) & nchar(feature) > 10) {
    feature <- gsub("landcover", "landcover:", feature)
    feature <- substr(feature, 1, nchar(feature) - 5)
    feature <- tolower(feature)  
  }
  feature <- gsub("geological units 6cat LF", "geological units: mixture of unconsolidated and consolidated rocks", feature)
  feature <- gsub("geological units 6cat L", "geological units: unconsolidated rocks", feature)
  feature <- gsub("geological units 6cat F", "geological units: consolidated rocks", feature)
  feature <- gsub("geological units 6cat V", "geological units: variable rocks", feature)
  feature <- gsub("geological units 6cat n", "geological units: unknown", feature)
  feature <- gsub("geological units 6cat W", "geological units: water", feature)
  
  feature <- gsub("geochemical rock type durch Auff U 00FC llung anthropogen ver U 00E4 ndert", "geochemical rock type: anthropogenically modified by filling", feature)
  feature <- gsub("geochemical rock type karbonatisch", "geochemical rock type: carbonate", feature)
  feature <- gsub("geochemical rock type silikatisch karbonatisch", "geochemical rock type: siliceous carbonate", feature)
  feature <- gsub("geochemical rock type silikatisch mit organischen Anteilen", "geochemical rock type: silicate with organic components", feature)
  feature <- gsub("geochemical rock type silikatisch", "geochemical rock type: siliceous", feature)
  feature <- gsub("geochemical rock type sulfatisch", "geochemical rock type: sulphatic", feature)
  feature <- gsub("geochemical rock type halitisch", "geochemical rock type: halitic", feature)
  feature <- gsub("geochemical rock type Gew U 00E4 sser", "geochemical rock type: water", feature)
  feature <- gsub("permeability gering 1E 7 1E 5 ", "permeability: low (1e^-7 - 1e^-5)", feature)
  feature <- gsub("permeability gering 1E 7 1E 5 ", "permeability: low (1e^-7 - 1e^-5)", feature)
  feature <- gsub("permeability gering bis U 00E4 u U 00DF erst gering 1E 5 ", "permeability: low to extremely low (< 1e^-5)", feature)
  feature <- gsub("permeability m U 00E4 U 00DF ig 1E 5 1E 4 ", "permeability: moderate (1e^-5 - 1e^-4)", feature)
  feature <- gsub("permeability m U 00E4 U 00DF ig bis gering 1E 6 1E 4 ", "permeability: moderate to low (1e^-6 - 1e^-4)", feature)
  feature <- gsub("permeability mittel bis m c3 a4 c3 9f ig 1E 5 1E 3 ", "permeability: medium (1e^-4 - 1e^-3)", feature) # correcting minor naming error
  feature <- gsub("permeability mittel bis m U 00E4 U 00DF ig 1E 5 1E 3 ", " permeability: medium to moderate (1e^-5 - 1e^-3)", feature)
  feature <- gsub("permeability sehr gering 1E 9 1E 7 ", "permeability: very low (1e^-9 - 1e^-7)", feature)
  feature <- gsub("permeability stark variabel", "permeability: highly variable", feature)
  feature <- gsub("permeability hoch 1E 3 1E 2 ", "permeability: high (1e^-3 - 1e^-2)", feature)
  feature <- gsub("permeability Gew U 00E4 sser", "permeability: water", feature)
  feature <- gsub("permeability U 00E4 u U 00DF erst gering 1E 9 ", "permeability: extremely low (< 1e^-9)", feature)
  
  return(feature)
}


# boxplot of covariates: compare slope units with no, old and new landslides 
num_covariates <- grep("^[A-Z][0-9]{2}", names(slopeunits_pred_sf), value = TRUE)
num_covariates <- c("D01_elevation_mean","D04_slope_mean","D04_slope_sd","D07_profile_curvature_sd",
                    "E25_rainfall_erosivity_mean","E19_permeability_gering_1E_7_1E_5_","E19_permeability_m_U_00E4_U_00DF_ig_1E_5_1E_4_",
                    "E19_permeability_m_U_00E4_U_00DF_ig_bis_gering_1E_6_1E_4_","E20_geological_units_6cat_V",
                    "E21_soil_BR_5_Bodenregionen_der_Deckenschotterplatten_und_Tertiaerhuegellaender_im_Alpenvorland")

# recode feature names, collapsed version
box_covariates <- sapply(num_covariates, prep_features)

# plot a violin plot with t-test results for every numeric variable
for(i in 1:length(num_covariates)) {
  # build violin plot with boxplot inside
  covar <- num_covariates[i]
  vec_covar <- as.numeric(slopeunits_pred_sf[[covar]])
  mean_0 <- mean(vec_covar[slopeunits_pred_sf$old_new_landslide == 0])
  mean_1 <- mean(vec_covar[slopeunits_pred_sf$old_new_landslide == 1])
  mean_2 <- mean(vec_covar[slopeunits_pred_sf$old_new_landslide == 2])
  
  violin_plot <- ggplot(slopeunits_pred_sf, aes(x = as.factor(old_new_landslide), y = .data[[covar]], fill = as.factor(old_new_landslide))) +
    geom_violin(trim = TRUE) +    #, draw_quantiles = c(0.25, 0.5, 0.75)) +
    geom_boxplot(width = 0.1, alpha = 0.5) 

  # add labels, title, colors etc to the plot
  violin_plot <- violin_plot +  
    theme_minimal(base_family = "Times New Roman") +
    ggtitle(paste("Violin Plot for", str_to_title(box_covariates[i]))) +
    ylab(str_to_title(box_covariates[i])) +
    scale_x_discrete(breaks=c("0","1","2"),
                     labels=c("No landslide", "Old landslide", "New landslide")) +
    theme(legend.position = "none", 
          plot.title = element_text(face = "bold", size = 22, hjust = 0.5), 
          axis.title.x = element_blank(),          
          axis.text.x = element_text(vjust=2, size = 20, face = "italic"),
          axis.title.y = element_text(vjust=2, size = 20, face = "italic"),
          axis.text.y = element_text(size = 18)) +
    scale_fill_manual(values = c("#c9cdd0","#b6cee3", "#7da9cd")) +
    annotate("text", x = 1.35, y = max(slopeunits_pred_sf[[covar]]), label = paste("Mean:", round(mean_0, 2)), color = "black", size = 5.5, family = "Times New Roman")+ 
    annotate("text", x = 2.35, y = max(slopeunits_pred_sf[[covar]]), label = paste("Mean:", round(mean_1, 2)), color = "black", size = 5.5, family = "Times New Roman") +
    annotate("text", x = 3.35, y = max(slopeunits_pred_sf[[covar]]), label = paste("Mean:", round(mean_2, 2)), color = "black", size = 5.5, family = "Times New Roman") 
    
  ggsave(paste0(path_out, "plots/boxplot_validation_", covar, ".png"), dpi = 500, width = 22.5, height = 15, units = "cm")
  #print(violin_plot)
}

# boxplots smaller
num_covariates <- c("D01_elevation_mean","D04_slope_mean","D04_slope_sd","D07_profile_curvature_sd",
                    "E25_rainfall_erosivity_mean","E19_permeability_gering_1E_7_1E_5_","E19_permeability_m_U_00E4_U_00DF_ig_1E_5_1E_4_")

# recode feature names, collapsed version
box_covariates <- sapply(num_covariates, prep_features)

# plot a violin plot with t-test results for every numeric variable
for(i in 1:length(num_covariates)) {
  # build violin plot with boxplot inside
  covar <- num_covariates[i]
  vec_covar <- as.numeric(slopeunits_pred_sf[[covar]])
  mean_0 <- mean(vec_covar[slopeunits_pred_sf$old_new_landslide == 0])
  mean_1 <- mean(vec_covar[slopeunits_pred_sf$old_new_landslide == 1])
  mean_2 <- mean(vec_covar[slopeunits_pred_sf$old_new_landslide == 2])
  
  violin_plot <- ggplot(slopeunits_pred_sf, aes(x = as.factor(old_new_landslide), y = .data[[covar]], fill = as.factor(old_new_landslide))) +
    geom_violin(trim = TRUE) +    #, draw_quantiles = c(0.25, 0.5, 0.75)) +
    geom_boxplot(width = 0.1, alpha = 0.5) 
  
  # add labels, title, colors etc to the plot
  violin_plot <- violin_plot +  
    theme_minimal(base_family = "Times New Roman") +
    ggtitle(paste("Violin Plot for", str_to_title(box_covariates[i]))) +
    ylab(str_to_title(box_covariates[i])) +
    scale_x_discrete(breaks=c("0","1","2"),
                     labels=c("No landslide", "Old landslide", "New landslide")) +
    theme(legend.position = "none", 
          plot.title = element_text(face = "bold", size = 22.5, hjust = 0.5), 
          axis.title.x = element_blank(),          
          axis.text.x = element_text(vjust=2, size = 22, face = "italic"),
          axis.title.y = element_text(vjust=2, size = 22, face = "italic"),
          axis.text.y = element_text(size = 20)) +
    scale_fill_manual(values = c("#c9cdd0","#b6cee3", "#7da9cd")) +
    annotate("text", x = 1.3, y = max(slopeunits_pred_sf[[covar]]), label = paste("Mean:", round(mean_0, 2)), color = "black", size = 6.2, family = "Times New Roman")+ 
    annotate("text", x = 2.3, y = max(slopeunits_pred_sf[[covar]]), label = paste("Mean:", round(mean_1, 2)), color = "black", size = 6.2, family = "Times New Roman") +
    annotate("text", x = 3.3, y = max(slopeunits_pred_sf[[covar]]), label = paste("Mean:", round(mean_2, 2)), color = "black", size = 6.2, family = "Times New Roman") 
  
  ggsave(paste0(path_out, "plots/boxplot_validation_small_", covar, ".png"), dpi = 500, width = 20, height = 15, units = "cm")
  #print(violin_plot)
}

#########################################################################}}}
##########   G)  Use SHAP to find importance of input features    ##########
#########################################################################{{{

library(fastshap)
library(shapviz)

my_predict_model <- function(object, newdata) {
  predictions <- predict(object, as.matrix(newdata))
  return(as.vector(predictions))
}
fastshap_res <- fastshap::explain(object = model, X = data$x_train, pred_wrapper = my_predict_model, newdata = data$x_unbalanced, shap_only = FALSE)
shapviz_res <- shapviz::shapviz(fastshap_res)


# recode variable names
shapviz_renamed <- shapviz_res
names_allfeatures <- sapply(names(shapviz_renamed$X), prep_features)
dimnames(shapviz_renamed$S)[[2]] <- names_allfeatures
names(shapviz_renamed$X) <- names_allfeatures

# bar plot with feature importance of all variables (and all single categories)
shap_bar <- sv_importance(shapviz_renamed, kind = "bar", max_display = 100, show_numbers = TRUE, fill = "#fca108")
shap_bar <- shap_bar + 
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Importance Plot of Features")) +
  theme(plot.title = element_text(face = "bold", size = 22, hjust = 0.4), 
        axis.title.x = element_text(vjust=0, size = 14, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 14, face = "italic"),
        axis.text.x = element_text(vjust=2, size = 11, face = "italic"), 
        axis.text.y = element_text(size = 10),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),)
  # Add text to the plot
  text_data <- layer_data(shap_bar, 2)
  shap_bar <- shap_bar + geom_text(
    aes(x+0.001, y, label = label), 
    data = text_data, family = "Times New Roman",
    #fontface = "italic", 
    size = 3.5
  )
  shap_bar$layers[[2]] <- NULL
print(shap_bar)
ggsave(paste0(path_out, "plots/SHAP_importance_bar_allvar.png"), dpi = 500, width = 35, height = 40, units = "cm")

#-----------------------------------------------------
# collapse categorical variables to single SHAP values
#-----------------------------------------------------
  # list of features to collapse
  list_features_collapsed <- list(
    E23_landcover = grep("landcover", colnames(shapviz_res$X), value = TRUE),
    E19_geochemical_rock_type = grep("geochemical_rock_type", colnames(shapviz_res$X), value = TRUE),
    E19_permeability = grep("permeability", colnames(shapviz_res$X), value = TRUE),
    E20_geological_units = grep("geological_units", colnames(shapviz_res$X), value = TRUE),
    E21_soil = grep("soil", colnames(shapviz_res$X), value = TRUE))

  # single variables of categorical feature sum up to one (because they are percentages of coverage)
  x_coll <- data$x_notnorm_unbalanced %>% as.data.frame() %>%
    select(!starts_with(c("E23_landcover","E19_geochemical_rock_type", "E19_permeability", "E20_geological_units", "E21_soil"))) %>%
    mutate(E23_landcover = 1) %>%
    mutate(E19_geochemical_rock_type = 1) %>%
    mutate(E19_permeability = 1) %>%
    mutate(E20_geological_units = 1) %>%
    mutate(E21_soil = 1) %>% as.matrix()
# collapse here
shapviz_coll <- shapviz(shapviz::collapse_shap(shapviz_res$S, collapse = list_features_collapsed), X = x_coll)

# scatter plot of feature values and SHAP values
shapviz_S <- as.data.frame(shapviz_coll$S)
shapviz_X <- as.data.frame(shapviz_coll$X)

# scatterplot as loop for all features
covar_scatter <- names(shapviz_X)
covar_scatter <- c("D01_elevation_mean","D01_elevation_sd","D04_slope_mean","D04_slope_sd","D07_profile_curvature_mean",
                   "D07_profile_curvature_sd","D09_LS_factor_mean","D11_topo_wetness_index_mean",
                   "D13_distance_stream_detailed_mean","D16_3_terrain_relief_variance_mean",
                   "E22_slopeunit_size","E25_rainfall_erosivity_mean")
for(covar in 1:length(covar_scatter)) {
  covar <- covar_scatter[covar]
  # create Name of covariate
  covar_name <- unlist(strsplit(str_to_title(gsub("_", " ", substr(covar, 5, nchar(covar)))), " "))
  covar_name <- paste(covar_name, collapse = " ")
  if (grepl("^[0-9]", covar_name)) {
    covar_name <- substr(covar_name, 3, nchar(covar_name))
  }  
  scatter <- ggplot(data = shapviz_X, aes(x = .data[[covar]], y = shapviz_S[[covar]], color = slopeunits_notflat_pred$pred)) + 
    geom_point() +
    theme_minimal(base_family = "Times New Roman") +
    ggtitle(paste("Scatterplot of SHAP Values and", covar_name)) +
    xlab(covar_name) +
    ylab("SHAP Value") +
    labs(color="Pred. Susceptibility") +
    scale_color_gradientn(colors= c("#470b6a", "#9b2964", "#b1325a", "#c43c4e","#d74b3f", "#e55c30", "#f1711f", "#f8870e", "#fca108", "#fbba1f", "#f9c72f"), breaks = c(0, 0.99), labels = c(0,1)) +
    #scale_color_gradientn(colors= c("#fac228", "#fa9407", "#ed6925", "#e25734","#d44842", "#b1325a", "#8c2369", "#781c6d", "#65156e", "#510e6c", "#3d0965"), breaks = c(0, 0.99), labels = c(0,1)) +
    theme(plot.title = element_text(face = "bold", size = 20, hjust = 0.5), 
          axis.title.x = element_text(vjust=0, size = 20, face = "italic"),
          axis.title.y = element_text(vjust=2, size = 20, face = "italic"),
          axis.text.x = element_text(vjust=2, size = 18), 
          axis.text.y = element_text(size = 18),
          legend.position = c(0.9, 0.2),
          legend.title.position = "right",
          legend.title = element_text(size = 15, angle = 90, hjust = 0.5),
          legend.text = element_text(size = 15),
          legend.ticks = element_blank())
  ggsave(paste0(path_out, "plots/scatterplot_SHAP_", covar, ".png"), dpi = 500, width = 22, height = 15, units = "cm")
  #print(scatter)
}

# scatterplot with smoothed line as loop
for(covar in 1:length(covar_scatter)) {
  covar <- covar_scatter[covar]
  # create Name of covariate
  covar_name <- unlist(strsplit(str_to_title(gsub("_", " ", substr(covar, 5, nchar(covar)))), " "))
  covar_name <- paste(covar_name, collapse = " ")
  if (grepl("^[0-9]", covar_name)) {
    covar_name <- substr(covar_name, 3, nchar(covar_name))
  }  
  scatter <- ggplot(data = shapviz_X, aes(x = .data[[covar]], y = shapviz_S[[covar]])) + 
    geom_point(aes(color = slopeunits_notflat_pred$pred)) +
    geom_smooth(color="#7da9cd") +
    theme_minimal(base_family = "Times New Roman") +
    ggtitle(paste("Scatterplot of SHAP Values and", covar_name)) +
    xlab(covar_name) +
    ylab("SHAP Value") +
    labs(color="Pred. Susceptibility") +
    scale_color_gradientn(colors= c("#470b6a", "#9b2964", "#b1325a", "#c43c4e","#d74b3f", "#e55c30", "#f1711f", "#f8870e", "#fca108", "#fbba1f", "#f9c72f"), breaks = c(0, 0.99), labels = c(0,1)) +
    #scale_color_gradientn(colors= c("#fac228", "#fa9407", "#ed6925", "#e25734","#d44842", "#b1325a", "#8c2369", "#781c6d", "#65156e", "#510e6c", "#3d0965"), breaks = c(0, 0.99), labels = c(0,1)) +
    theme(plot.title = element_text(face = "bold", size = 20, hjust = 0.5), 
          axis.title.x = element_text(vjust=0, size = 20, face = "italic"),
          axis.title.y = element_text(vjust=2, size = 20, face = "italic"),
          axis.text.x = element_text(vjust=2, size = 18), 
          axis.text.y = element_text(size = 18),
          legend.position = c(0.9, 0.2),
          legend.title.position = "right",
          legend.title = element_text(size = 15, angle = 90, hjust = 0.5),
          legend.text = element_text(size = 15),
          legend.ticks = element_blank())
  ggsave(paste0(path_out, "plots/scatterplot_smooth_SHAP_", covar, ".png"), dpi = 500, width = 22, height = 15, units = "cm")
  #print(scatter)
}


# recode feature names, collapsed version
names_features <- sapply(names(shapviz_coll$X), prep_features)
dimnames(shapviz_coll$S)[[2]] <- names_features
names(shapviz_coll$X) <- names_features

# bar plot of collapsed feature importance
shap_bar_coll <- sv_importance(shapviz_coll, kind = "bar", max_display = 100, show_numbers = TRUE, bar_width = 0.95, fill = "#fca108")
shap_bar_coll <- shap_bar_coll + 
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Importance Plot of Features")) +
  theme(plot.title = element_text(face = "bold", size = 25, hjust = 0.4), 
        axis.title.x = element_text(vjust=0, size = 22, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 22, face = "italic"),
        axis.text.x = element_text(vjust=2, size = 19, face = "italic"), 
        axis.text.y = element_text(size = 18),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),)
  # Add text to the plot
  text_data <- layer_data(shap_bar_coll, 2)
  shap_bar_coll <- shap_bar_coll + geom_text(
    aes(x+0.009, y, label = label), 
    data = text_data, family = "Times New Roman",
    #fontface = "italic", 
    size = 6
  )
  shap_bar_coll$layers[[2]] <- NULL
print(shap_bar_coll)
ggsave(paste0(path_out, "plots/SHAP_importance_bar_collapsed.png"), dpi = 500, width = 25, height = 25, units = "cm")


# beeswarm plot with susceptiblity as color
shap_bee_coll <- sv_importance(shapviz_coll, kind = "beeswarm", max_display = 10, show_numbers = TRUE)
shap_bee_coll <- shap_bee_coll + 
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Importance Plot of Features")) +
  labs(color="Pred. Susceptibility") +
  #scale_color_viridis_c(breaks = c(0,0.99), labels = c("0", "1"), option = "G", direction = -1) + 
  scale_color_gradientn(colors= c("#470b6a", "#9b2964", "#b1325a", "#c43c4e","#d74b3f", "#e55c30", "#f1711f", "#f8870e", "#fca108", "#fbba1f", "#f9c72f"), breaks = c(0, 0.99), labels = c(0,1)) +
  #scale_color_gradientn(colors= c("#fac228", "#fa9407", "#ed6925", "#e25734","#d44842", "#b1325a", "#8c2369", "#781c6d", "#65156e", "#510e6c", "#3d0965"), breaks = c(0, 0.99), labels = c(0,1)) +
  theme(plot.title = element_text(face = "bold", size = 23, hjust = 0.4), 
        axis.title.x = element_text(vjust=0, size = 19, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 19, face = "italic"),
        axis.text.x = element_text(vjust=2, size = 18, face = "italic"), 
        axis.text.y = element_text(size = 18, face = "italic"),
        axis.ticks.y = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.title.position = "right", 
        legend.title = element_text(size = 16, angle = 90, hjust = 0.5),
        legend.text = element_text(size = 16),
        legend.ticks = element_blank())
  # use predicted susceptibility as color
  shap_bee_coll$data$color <- slopeunits_notflat_pred$pred
  # Add text to the plot
  text_data <- layer_data(shap_bee_coll, 3)
  shap_bee_coll <- shap_bee_coll + geom_text(
      aes(x-0.1, y, label = label), 
      data = text_data, family = "Times New Roman",
      #fontface = "italic", 
      size = 5
    )
  shap_bee_coll$layers[[3]] <- NULL
print(shap_bee_coll)
ggsave(paste0(path_out, "plots/SHAP_importance_beeswarm_collapsed.png"), dpi = 500, width = 25, height = 15, units = "cm")

#-----------------------------------------------------
# plots for single observations
#-----------------------------------------------------
sv_force(shapviz_coll, row_id = 65, max_display = 10, size = 9, fill_colors = c("#9b2964","#fbba1f"))
ids0 <- which(slopeunits_pred_sf$georisk_landslide == 0)[1:8000]
ids1 <- which(slopeunits_pred_sf$georisk_landslide == 1)[1:8000]
ids0 <- which(slopeunits_notflat_pred$georisk_landslide == 0)[3]
ids1 <- which(slopeunits_notflat_pred$georisk_landslide == 1)[8]

sv_force(shapviz_coll, row_id = ids0, max_display = 8, size = 9, fill_colors = c("#9b2964","#fbba1f"))
sv_force(shapviz_coll, row_id = ids1, max_display = 8, size = 9, fill_colors = c("#9b2964","#fbba1f"))
sv_waterfall(shapviz_coll, row_id = ids0, max_display = 8, size = 9, fill_colors = c("#9b2964","#fbba1f"))
sv_waterfall(shapviz_coll, row_id = ids1, max_display = 8, size = 9, fill_colors = c("#9b2964","#fbba1f"))

sv_force(shapviz_coll)

#########################################################################}}}
##########   H)  Compare susceptibility map with LfU map      ##############
#########################################################################{{{

LfU_susceptibility <- st_read(paste0(current_directory, data_paths$LfU_susceptibility_prep))

# Intersect slopeunits with LfU polygons 
slopeunits_pred_sf <- st_cast(slopeunits_pred_sf, "POLYGON")
slopeunits_pred_sf <- st_make_valid(slopeunits_pred_sf)
LfU_susceptibility <- st_cast(LfU_susceptibility, "POLYGON")
LfU_susceptibility <- st_make_valid(LfU_susceptibility)

intersection_LfU <- st_intersection(slopeunits_pred_sf, LfU_susceptibility)

# Calculate mean predicted susceptibility per type of LfU risk map (present deep landslides, new deep landslides, shallow slope failures, shallow slope failure in extreme cases)
table(intersection_LfU$type)
intersection_LfU$size <- as.numeric(st_area(intersection_LfU))
mean_by_type <- intersection_LfU %>% as.data.frame() %>% group_by(type) %>% summarise(mean_type = mean(pred))
weighted_mean_by_type <- intersection_LfU %>% as.data.frame() %>% group_by(type) %>% summarise(mean_type = (sum(pred  * size)/sum(size)))
cat(" Mean Predicted Susceptibility in LfU Risk Areas:  \n",
    "   present deep landslides:", mean_by_type$mean_type[1], 
    "    new deep landslides",mean_by_type$mean_type[2] ,
    "   shallow slope failures",mean_by_type$mean_type[3], 
    "   shallow slope failure (extreme)",mean_by_type$mean_type[4], "\n",
    "Weighted Mean Predicted Susceptibility (by size) in LfU Risk Areas:  \n",
    "   present deep landslides:", weighted_mean_by_type$mean_type[1], 
    "   new deep landslides",weighted_mean_by_type$mean_type[2] ,
    "   shallow slope failures",weighted_mean_by_type$mean_type[3], 
    "   shallow slope failure (extreme)",weighted_mean_by_type$mean_type[4])

# density plot of susceptibility within LfU risk areas
density_ypred_LfU <- ggplot(intersection_LfU, aes(x = pred, color = as.factor(type))) +
  geom_density(linewidth = 1.5, position = "identity") +
  theme_minimal(base_family = "Times New Roman") +
  ggtitle(paste("Predicted Susceptibility in High Risk Areas According to LfU")) +
  xlab("Predicted Susceptibility") +
  ylab("Density") +
  scale_color_manual(name = "LfU Susceptibility Types", 
                     labels = c("Present deep landslides", "New deep landslides", "Shallow slope failures", "Shallow slope failures (extreme)"),
                     values = c("#470b6a", 
                                "#9b2964", 
                                "#f8850f", 
                                "#fbb61a")) +
  theme(legend.position= c(0.8, 0.8), 
        plot.title = element_text(face = "bold", size = 22, hjust = 0.5), 
        axis.title.x = element_text(vjust=0, size = 19, face = "italic"),
        axis.title.y = element_text(vjust=2, size = 19, face = "italic"),
        axis.text = element_text(size = 17),
        legend.title = element_text(size = 17),
        legend.text = element_text(size = 16),
        panel.grid.major = element_line(size = 0.5), 
        panel.grid.minor = element_line(size = 0.2))
print(density_ypred_LfU) 
ggsave(paste0(path_out, "plots/densityplot_ypred_LfU_maps_Bavaria.png"), dpi = 500, width = 25, height = 14, units = "cm")


# combine LfU risk areas of different types to get overall mean susceptibility
LfU_union <- st_union(LfU_susceptibility)
LfU_union <- st_as_sf(st_cast(LfU_union, "POLYGON"))
intersection_LfU_union <- st_intersection(slopeunits_pred_sf, LfU_union)

# unweighted mean, is skewed because shallow landslides have more observations but will small size
unweighted_mean <- mean(intersection_LfU_union$pred)

# weighted mean, takes size of observation into account
intersection_LfU_union$intersect_size <- st_area(intersection_LfU_union)
weighted_mean <- sum(intersection_LfU_union$pred * intersection_LfU_union$intersect_size) / sum(intersection_LfU_union$intersect_size)
cat("Mean of Predicted Susceptibility in the area where LfU predicts high risk:", unweighted_mean,
  "\nWeighted Mean of Predicted Susceptibility (by polygon size) in the area where LfU predicts high risk:", weighted_mean)


#########################################################################}}}
##########   I)  Descriptives of Data             ##########################
#########################################################################{{{
num_covariates <- grep("^[A-Z][0-9]{2}", names(slopeunits_pred_sf), value = TRUE)

# recode feature names, collapsed version
box_covariates <- sapply(num_covariates, prep_features)

# plot a violin plot with t-test results for every numeric variable
for(i in 1:length(num_covariates)) {
  covar <- num_covariates[i]
  # calculate the t-test
  ttest <- t.test(slopeunits_pred_sf[[covar]]~slopeunits_pred_sf$georisk_landslide, alternative = "two.sided")
  # build violin plot with boxplot inside
  violin_plot <- ggplot(slopeunits_pred_sf, aes(x = as.factor(georisk_landslide), y = .data[[covar]], fill = as.factor(georisk_landslide))) +
    geom_violin(trim = TRUE) +    #, draw_quantiles = c(0.25, 0.5, 0.75)) +
    geom_boxplot(width = 0.1, alpha = 0.5) 
  
  # add labels, title, colors etc to the plot
  violin_plot <- violin_plot +  
    theme_minimal(base_family = "Times New Roman") +
    ggtitle(paste("Violin Plot for", str_to_title(box_covariates[i]))) +
    ylab(str_to_title(box_covariates[i])) +
    scale_x_discrete(breaks=c("0","1"),
                     labels=c("No landslide", "Landslide")) +
    theme(legend.position = "none", 
          plot.title = element_text(face = "bold", size = 22, hjust = 0.5), 
          axis.title.x = element_blank(),          
          axis.text.x = element_text(vjust=2, size = 21, face = "italic"),
          axis.title.y = element_text(vjust=2, size = 21, face = "italic"),
          axis.text.y = element_text(size = 18),
          panel.grid.major.x = element_blank(), 
          panel.grid.minor.x = element_blank()) +
    scale_fill_manual(values = c("#c9cdd0", "#7da9cd")) +
  # add information from ttest
    annotate("text", x = 0.7, y = 0.9*max(slopeunits_pred_sf[[covar]]), label = paste("Mean 0:", round(ttest$estimate[1], 2)), color = "black", size = 6.5, family = "Times New Roman") +
    annotate("text", x = 2.3, y = 0.9*max(slopeunits_pred_sf[[covar]]), label = paste("Mean 1:", round(ttest$estimate[2], 2)), color = "black", size = 6.5, family = "Times New Roman") +
    annotate("text", x = 1.5, y = 0.9*max(slopeunits_pred_sf[[covar]]), label = paste("two-sided t-test: p =", round(ttest$p.value, 5)), color = "#666666", size = 6.5, family = "Times New Roman")
  
  ggsave(paste0(path_out, "plots/boxplot_", covar, ".png"), dpi = 500, width = 22.5, height = 15, units = "cm")
  #print(violin_plot)
}

#boxplots smaller
num_covariates <- c("D01_elevation_mean","D01_elevation_sd","D04_slope_mean","D04_slope_sd","D05_aspect_mean","D07_profile_curvature_mean","D07_profile_curvature_sd",
                    "D08_ruggedness_measure_mean", "D09_LS_factor_mean","D11_topo_wetness_index_mean","E25_rainfall_erosivity_mean")
# recode feature names, collapsed version
box_covariates <- sapply(num_covariates, prep_features)

# plot a violin plot with t-test results for every numeric variable
for(i in 1:length(num_covariates)) {
  covar <- num_covariates[i]
  # calculate the t-test
  ttest <- t.test(slopeunits_pred_sf[[covar]]~slopeunits_pred_sf$georisk_landslide, alternative = "two.sided")
  # build violin plot with boxplot inside
  violin_plot <- ggplot(slopeunits_pred_sf, aes(x = as.factor(georisk_landslide), y = .data[[covar]], fill = as.factor(georisk_landslide))) +
    geom_violin(trim = TRUE) +    #, draw_quantiles = c(0.25, 0.5, 0.75)) +
    geom_boxplot(width = 0.1, alpha = 0.5) 
  
  # add labels, title, colors etc to the plot
  violin_plot <- violin_plot +  
    theme_minimal(base_family = "Times New Roman") +
    ggtitle(paste("Violin Plot for", str_to_title(box_covariates[i]))) +
    ylab(str_to_title(box_covariates[i])) +
    scale_x_discrete(breaks=c("0","1"),
                     labels=c("No landslide", "Landslide")) +
    theme(legend.position = "none", 
          plot.title = element_text(face = "bold", size = 24, hjust = 0.5), 
          axis.title.x = element_blank(),          
          axis.text.x = element_text(vjust=2, size = 22, face = "italic"),
          axis.title.y = element_text(vjust=2, size = 22, face = "italic"),
          axis.text.y = element_text(size = 19),
          panel.grid.major.x = element_blank(), 
          panel.grid.minor.x = element_blank()) +
    scale_fill_manual(values = c("#c9cdd0", "#7da9cd")) +
    # add information from ttest
    annotate("text", x = 0.7, y = max(slopeunits_pred_sf[[covar]]), label = paste("Mean 0:", round(ttest$estimate[1], 2)), color = "black", size = 6.5, family = "Times New Roman") +
    annotate("text", x = 2.3, y = max(slopeunits_pred_sf[[covar]]), label = paste("Mean 1:", round(ttest$estimate[2], 2)), color = "black", size = 6.5, family = "Times New Roman") +
    annotate("text", x = 1.5, y = max(slopeunits_pred_sf[[covar]]), label = paste("two-sided t-test: p =", round(ttest$p.value, 5)), color = "#666666", size = 6.5, family = "Times New Roman")
  
  ggsave(paste0(path_out, "plots/boxplot_small_", covar, ".png"), dpi = 500, width = 18, height = 15, units = "cm")
  #print(violin_plot)
}

#exort data as csv without geometry
slopeunits_csv_export <- slopeunits_pred_sf %>% as.data.frame() %>% select(!geom) 
slopeunits_csv_export1 <- slopeunits_pred_sf %>% as.data.frame() %>% select(!geom) %>% slice(1:80000) 
slopeunits_csv_export2 <- slopeunits_pred_sf %>% as.data.frame() %>% select(!geom) %>% slice(80001:160000) 
slopeunits_csv_export3 <- slopeunits_pred_sf %>% as.data.frame() %>% select(!geom) %>% slice(160001:240000) 
slopeunits_csv_export4 <- slopeunits_pred_sf %>% as.data.frame() %>% select(!geom) %>% slice(240001:317788) 

write.csv(slopeunits_csv_export,paste0(path_out, "slopeunits_Bayern_pred_nogeom.csv"), row.names = FALSE)
write.csv(slopeunits_csv_export1,paste0(path_out, "slopeunits_Bayern_pred_nogeom1.csv"), row.names = FALSE)
write.csv(slopeunits_csv_export2,paste0(path_out, "slopeunits_Bayern_pred_nogeom2.csv"), row.names = FALSE)
write.csv(slopeunits_csv_export3,paste0(path_out, "slopeunits_Bayern_pred_nogeom3.csv"), row.names = FALSE)
write.csv(slopeunits_csv_export4,paste0(path_out, "slopeunits_Bayern_pred_nogeom4.csv"), row.names = FALSE)

st_write(slopeunits_pred_sf, paste0(path_out, "slopeunits_Bayern_pred_final_wUpdates.gpkg"), format = "GPKG", overwrite = TRUE, append = FALSE)


#########################################################################}}}
