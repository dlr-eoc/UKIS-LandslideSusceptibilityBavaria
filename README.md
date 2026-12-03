# [![UKIS](figs/ukis-logo.png)](https://www.dlr.de/en/eoc/about-us/german-remote-sensing-data-center/geo-risks-and-civil-security/information-systems-and-geomatics/ukis) UKIS-LandslideSusceptibilityBavaria

[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
![R](https://img.shields.io/badge/R-4.3.2-276DC3?logo=r&logoColor=white)

This repository holds the code behind our paper on landslide susceptibility mapping for Bavaria, Germany. It covers everything from preparing the landslide inventory and delineating slope units, through feature extraction, to training the neural network and evaluating the final map.

The resulting susceptibility map for all of Bavaria is available in the EOC Data Portal of the German Aerospace Center (DLR): **https://doi.org/10.15489/1v9vovtwhx16**

<div align="center">
 <img src="figs/susceptibility_map_bavaria.png" width="60%"/>
</div>

## The paper

> Buchauer, V., Sapena, M., Geiß, C., Aravena Pelizari, P., and Taubenböck, H.: Landslide susceptibility mapping with explainable AI techniques: Evidence from Bavaria, Germany, EGUsphere [preprint], https://doi.org/10.5194/egusphere-2026-1647, 2026.

If you use the code or the map, please cite the paper.

**In short:** We trained a dense neural network on more than 11,000 recorded landslides from the LfU GEORISK inventory and NASA COOLR. Instead of a pixel grid, the mapping units are slope units, which follow ridges and drainage lines, and each one is described by 84 topographic, geological, soil, hydrological and land-cover features. The model reaches a ROC AUC of 0.95 and a PR AUC of 0.53 on the test set. Logistic regression, random forest and XGBoost perform almost the same or worse. SHAP shows that geology, soil properties and terrain heterogeneity drive the predictions most. An interesting result is where the map fails, as newly recorded landslides and a leave-one-region-out cross-validation (pooled PR AUC 0.37) show that regions and geological settings underrepresented in the inventory get systematically low susceptibility. The completeness of the inventory matters more than the choice of model.

## Contents

Each R script reads the outputs of the previous steps, so you can rerun any stage on its own.

| Script | What it does |
|---|---|
| `01_prepare_admin_boundaries.R` | Extracts the Bavarian border and the seven administrative regions (Regierungsbezirke) from ALKIS |
| `02_preparation_georisk_objects.R` | Cleans and merges the GEORISK landslide inventory and adds the NASA COOLR events |
| `02_preparation_georisk_objects_validation.R` | Same for the updated landslide records and the LfU hazard maps used for validation |
| `03_r_slopeunits.R` | R version of the `r.slopeunits` algorithm ([Alvioli et al., 2016](https://doi.org/10.5194/gmd-9-3975-2016)), with test areas for parameter tuning |
| `04_rslopeunits_admindistricts.R` | Delineates slope units for each region (with 5 km overlap) and joins the landslide events |
| `05_covariates_whiteboxtools.R` | Computes terrain and hydrology features with WhiteboxTools and attaches all input features to the slope units |
| `06_merge_clean_slopeunits.R` | Merges the regions, removes duplicates at the borders, fills gaps and writes the Bavaria-wide dataset |
| `07_NN_keras.R` | Trains the neural network (Keras/TensorFlow), predicts the map, runs SHAP and the validation |
| `08_hist_validation_local_rerun.R` | Histograms comparing the test set with the updated landslide records |
| `09_model_benchmark.R` | Benchmark against logistic regression, random forest and XGBoost |
| `10_spatial_cv_regions.R` | Spatial leave-one-region-out cross-validation over the seven regions |
| `11_susceptibility_evaluation.R` | Susceptibility by slope/elevation class, success-rate and prediction-rate curves |

Other files: `config.yml.example` (path template), `renv.lock` (R package versions).

## Getting started

You'll need R 4.3 (we used 4.3.2), GRASS GIS 7.8, WhiteboxTools ≥ 2.3 via the `whitebox` package, and a Python TensorFlow backend for Keras. To restore the R packages:

```r
install.packages("renv")
renv::restore()
```

TensorFlow is not managed by `renv`, so install it separately with `keras::install_keras()`.

Then copy `config.yml.example` to `config.yml`, fill in the paths to your data, and run the scripts in order.

A few things worth knowing before you start:

- Everything is in EPSG:25832 (ETRS89 / UTM 32N).
- Slope unit delineation (`04`) and feature extraction (`05`) are heavy for all of Bavaria and produce tens of gigabytes of intermediate files. The spatial CV (`10`) trains 42 networks and takes several hours.
- The workflow was developed on Windows. The GRASS path (`GRASSDir` in `03`/`04`) points to `C:/Program Files/GRASS GIS 7.8`, so adapt it for your system.
- All scripts use `set.seed(345)`. The data split comes from `caret::createDataPartition`, so a different `caret` version can give a slightly different split; `09` warns you if the ANN test ROC AUC deviates from the published 0.953.
- About 11,720 flat slope units (mostly water, artificial surfaces or almost no slope) are excluded from modelling and set to a susceptibility of 0 in the final map.

## Data

The input data are not part of this repository, but they are openly available:

- **DEM:** DGM1, LDBV Bayern, [geodaten.bayern.de](https://geodaten.bayern.de/opengeodata/OpenDataDetail.html?pn=dgm1), resampled to 5 m
- **Administrative boundaries:** ALKIS® Verwaltungsgebiete, LDBV, [geodaten.bayern.de](https://geodaten.bayern.de/opengeodata/OpenDataDetail.html?pn=verwaltung)
- **Landslide inventory and LfU hazard maps:** GEORISK, Bayerisches Landesamt für Umwelt, [LfU download service](https://www.lfu.bayern.de/umweltdaten/geodatendienste/pretty_downloaddienst.htm?dld=georisiken.xml)
- **NASA COOLR:** [Cooperative Open Online Landslide Repository](https://gpm.nasa.gov/applications/landslides/coolr)
- **All other input features** (geology, soil, land cover, rainfall erosivity, etc.) are listed in the paper.

## Licenses

This software is licensed under the [Apache 2.0 License](LICENSE).

Copyright (c) 2026 German Aerospace Center (DLR) * German Remote Sensing Data Center * Department: Geo-Risks and Civil Security

## Contributing

The UKIS team welcomes contributions from the community. For more detailed information, see our guide on [contributing](CONTRIBUTING.md) if you're interested in getting involved.

## What is UKIS?

The DLR project Environmental and Crisis Information System (the German abbreviation is UKIS, standing for [Umwelt- und Kriseninformationssysteme](https://www.dlr.de/en/eoc/about-us/german-remote-sensing-data-center/geo-risks-and-civil-security/information-systems-and-geomatics/ukis)) aims at harmonizing the development of information systems at the German Remote Sensing Data Center (DFD) and setting up a framework of modularized and generalized software components.

UKIS is intended to ease and standardize the process of setting up specific information systems and thus bridging the gap from EO product generation and information fusion to the delivery of products and information to end users.

Furthermore, the intention is to save and broaden know-how that was and is invested and earned in the development of information systems and components in several ongoing and future DFD projects.

