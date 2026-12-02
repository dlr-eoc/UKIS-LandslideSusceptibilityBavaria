############################################################################
##########   EVALUATION OF THE SUSCEPTIBILITY MAP: MOUNTAINOUS  ############
##########   TERRAIN, SUCCESS-RATE AND PREDICTION-RATE CURVES   ############

############################################################################
##########   LAST CHANGES:        08.08.2026                 ###############
##########   EDITOR:              Veronika Buchauer          ###############
############################################################################
# Post-hoc evaluation of the ANN prediction (`pred`):
#   - distribution of the susceptibility within steep and high-elevation
#     terrain and by slope / elevation class,
#   - area-based success-rate curve (original inventory) and prediction-rate
#     curve (updated landslide events, old_new_landslide == 2).
############################################################################
##########   A)  SETUP    ##################################################
#########################################################################{{{

rm(list = ls())

# clear the PROJ_LIB from env_variables
Sys.unsetenv("PROJ_LIB")
Sys.setenv(lang = "en_US")

# Load libraries, check if need to install
list.of.packages <- c("rstudioapi", "DBI", "RSQLite")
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

# colours of the paper
paper_blue_fill <- "#7da9cd"
paper_blue <- "#4179a7"
paper_magenta <- "#933164"


#########################################################################}}}
##########   B)  Paths and data                             ################
#########################################################################{{{

path_slopeunits <- "results/slopeunits_Bayern_pred_final_wUpdates.gpkg"
layer_slopeunits <- "slopeunits_Bayern_pred_final_wUpdates"
path_out <- "results/susceptibility_evaluation/"
dir.create(path_out, recursive = TRUE, showWarnings = FALSE)

con <- dbConnect(SQLite(), path_slopeunits)
d <- dbGetQuery(con, sprintf('SELECT SU_ID, pred, georisk_landslide, old_new_landslide,
  D01_elevation_mean, D04_slope_mean, D04_slope_sd, E22_slopeunit_size,
  E23_landcover_Water_perc, E23_landcover_Artificial_Land_perc FROM "%s"', layer_slopeunits))
dbDisconnect(con)
d$georisk_landslide <- as.integer(d$georisk_landslide)

# flat-area mask (same rule as in 07_NN_keras.R): modelled units only
flat <- d$E23_landcover_Water_perc >= 0.9 | d$E23_landcover_Artificial_Land_perc >= 0.9 |
        (d$D04_slope_mean < 1 & d$D04_slope_sd < 0.5)
m <- d[!flat, ]
cat(sprintf("Masked units: %d | modelled units: %d\n", sum(flat), nrow(m)))


#########################################################################}}}
##########   C)  Susceptibility in mountainous terrain       ###############
#########################################################################{{{

pred_summary <- function(df) {
  p <- df$pred; y <- df$georisk_landslide
  data.frame(n_units = length(p), n_pos = sum(y == 1),
             prevalence_pct = round(100 * mean(y == 1), 2),
             pred_p25 = round(quantile(p, 0.25, names = FALSE), 4),
             pred_median = round(median(p), 4),
             pred_p75 = round(quantile(p, 0.75, names = FALSE), 4),
             pct_ge0.7 = round(100 * mean(p >= 0.7), 2))
}

#-------------------------------------------
# steep and high-elevation subsets
#-------------------------------------------
subsets <- list("modelled units" = rep(TRUE, nrow(m)),
                "slope_mean >= 15 deg" = m$D04_slope_mean >= 15,
                "elevation_mean >= 1000 m" = m$D01_elevation_mean >= 1000)
subset_tab <- do.call(rbind, lapply(names(subsets), function(s)
  cbind(subset = s, pred_summary(m[subsets[[s]], ]))))
write.csv(subset_tab, paste0(path_out, "pred_mountainous_subsets.csv"), row.names = FALSE)
print(subset_tab, row.names = FALSE)

#-------------------------------------------
# slope and elevation classes
#-------------------------------------------
slope_breaks <- c(0, 5, 10, 15, 20, 25, 30, 90)
slope_labs <- c("0-5", "5-10", "10-15", "15-20", "20-25", "25-30", ">=30")
slope_class <- cut(m$D04_slope_mean, slope_breaks, slope_labs, include.lowest = TRUE, right = FALSE)

elev_breaks <- c(0, 500, 800, 1000, 1500, 3000)
elev_labs <- c("0-500", "500-800", "800-1000", "1000-1500", ">=1500")
elev_class <- cut(m$D01_elevation_mean, elev_breaks, elev_labs, include.lowest = TRUE, right = FALSE)

slope_tab <- do.call(rbind, lapply(slope_labs, function(l)
  cbind(slope_class = l, pred_summary(m[which(slope_class == l), ]))))
elev_tab <- do.call(rbind, lapply(elev_labs, function(l)
  cbind(elevation_class = l, pred_summary(m[which(elev_class == l), ]))))
write.csv(slope_tab, paste0(path_out, "pred_by_slope_class.csv"), row.names = FALSE)
write.csv(elev_tab, paste0(path_out, "pred_by_elevation_class.csv"), row.names = FALSE)
print(slope_tab, row.names = FALSE)
print(elev_tab, row.names = FALSE)

#-------------------------------------------
# plot: boxplots by slope and elevation class
#-------------------------------------------
draw_box <- function(values, groups, levs, xlab, main) {
  k <- length(levs)
  plot.new(); plot.window(xlim = c(0.5, k + 0.5), ylim = c(0, 1))
  abline(h = seq(0, 1, 0.2), col = "grey90")
  boxplot(values ~ groups, outline = FALSE, add = TRUE, col = paper_blue_fill,
          border = paper_blue, medcol = paper_blue,
          whiskcol = paper_blue, staplecol = paper_blue,
          boxlwd = 1.4, medlwd = 2.6, axes = FALSE)
  axis(2, las = 1); axis(1, at = seq_len(k), labels = FALSE); box(col = "grey40")
  # class labels drawn manually, axis() drops overlapping labels
  text(seq_len(k), par("usr")[3] - 0.045, labels = levs, xpd = TRUE, adj = 0.5, cex = 0.85)
  title(main = main, xlab = xlab, ylab = "Predicted susceptibility")
}

png(paste0(path_out, "fig_susceptibility_slope_elevation.png"),
    width = 2300, height = 1150, res = 235)
par(mfrow = c(1, 2), mar = c(4.3, 4.4, 2.8, 1.0), family = "serif", cex.main = 1.05, cex.lab = 1.02)
draw_box(m$pred, slope_class, slope_labs, "Mean slope (deg)", "(a) Susceptibility by slope class")
draw_box(m$pred, elev_class, elev_labs, "Mean elevation (m)", "(b) Susceptibility by elevation class")
dev.off()


#########################################################################}}}
##########   D)  Success-rate and prediction-rate curves     ###############
#########################################################################{{{

# rank units by susceptibility; x = cumulative share of area, y = cumulative
# share of landslide units captured; AUC by trapezoidal rule
rate_curve <- function(score, pos, area) {
  o <- order(score, decreasing = TRUE)
  area <- area[o]; pos <- pos[o]
  x <- c(0, cumsum(area) / sum(area))
  y <- c(0, cumsum(pos) / sum(pos))
  auc <- sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
  list(x = x, y = y, auc = auc, npos = sum(pos))
}

area <- m$E22_slopeunit_size
src <- rate_curve(m$pred, as.integer(m$georisk_landslide == 1), area)   # original inventory
prc <- rate_curve(m$pred, as.integer(m$old_new_landslide == 2), area)   # updated events

auc_txt <- c(sprintf("Success-rate curve (original inventory, n_pos = %d): AUC = %.4f", src$npos, src$auc),
             sprintf("Prediction-rate curve (updated events, n_pos = %d): AUC = %.4f", prc$npos, prc$auc))
writeLines(auc_txt, paste0(path_out, "rate_curves_AUC.txt"))
cat(auc_txt, sep = "\n")

grid <- seq(0, 1, by = 0.005)
write.csv(data.frame(area_fraction = grid,
                     success_rate = approx(src$x, src$y, grid, ties = "ordered")$y,
                     prediction_rate = approx(prc$x, prc$y, grid, ties = "ordered")$y),
          paste0(path_out, "rate_curves.csv"), row.names = FALSE)

#-------------------------------------------
# plot
#-------------------------------------------
png(paste0(path_out, "fig_success_prediction_rate.png"),
    width = 12, height = 11.5, units = "cm", res = 600, pointsize = 11)
par(mar = c(4.2, 4.6, 1.0, 1.0), family = "serif", cex.lab = 1.1, cex.axis = 0.95)
plot(NA, xlim = c(0, 100), ylim = c(0, 100), xaxs = "i", yaxs = "i",
     xlab = "Cumulative % of study area (ranked by susceptibility)",
     ylab = "Cumulative % of landslides captured")
abline(h = seq(0, 100, 20), v = seq(0, 100, 20), col = "grey92")
abline(0, 1, lty = 2, lwd = 1.5, col = "grey55")
lines(src$x * 100, src$y * 100, lwd = 2.6, col = paper_blue)
lines(prc$x * 100, prc$y * 100, lwd = 2.6, col = paper_magenta)
box()
legend("bottomright", bty = "n", lwd = 2.6, lty = c(1, 1, 2), cex = 0.85,
       col = c(paper_blue, paper_magenta, "grey55"), inset = 0.02,
       legend = c(sprintf("Success rate (training inventory): AUC = %.3f", src$auc),
                  sprintf("Prediction rate (updated landslides): AUC = %.3f", prc$auc),
                  "Random (1:1)"))
dev.off()

#########################################################################}}}
