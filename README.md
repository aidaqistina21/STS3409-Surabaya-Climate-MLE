# Interactive Maximum Likelihood Estimation for ASEAN Climate Indicators

## STS3409 Computational Statistics – Group Assignment 1

### Project Overview

This project develops an interactive Shiny application to investigate Maximum Likelihood Estimation (MLE) for historical climate indicators in Surabaya, Indonesia.

### Dataset

- Location: Surabaya, Indonesia
- Source: NASA Earthdata – GLDAS
- Period: 1955–2014
- Frequency: Daily
- Observations: 21,914
- Variables: Surface temperature, solar radiation and wind speed

### Live Shiny Application

https://01a292f7-fef3-e802-d24c-19405808e387.share.connect.posit.cloud/

### Repository Structure

| File | Description |
|---|---|
| app.R | Main Shiny application |
| data_clean.R | Data cleaning and preprocessing |
| mle.R | Maximum likelihood estimation functions |
| diagnostic.R | Statistical inference and diagnostic functions |
| Surabaya_GLDAS_Daily_1955_2014.csv | Climate dataset |

### Application Features

- Interactive Data Explorer
- Maximum Likelihood Estimation Engine
- Likelihood Surfaces
- Statistical Inference and Diagnostics
- Distribution fitting and model comparison
- Seasonal and annual data subsetting

### Running the Application Locally

Download the repository, install the required R packages, open the project folder in RStudio and run `shiny::runApp()`.

### Academic Purpose

Developed for STS3409 Computational Statistics, Universiti Putra Malaysia (UPM).
