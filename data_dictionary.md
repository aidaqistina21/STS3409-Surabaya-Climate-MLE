# Data Dictionary

## 1. Dataset Information

| Attribute | Description |
|---|---|
| Filename | Surabaya_GLDAS_Daily_1955_2014.csv |
| Data Source | NASA Earthdata – GLDAS |
| Location | Surabaya, Indonesia |
| Study Period | 1955–2014 |
| Temporal Resolution | Daily |
| Number of Observations | 21,914 |
| Number of Columns | 4 |
| Number of Climate Variables | 3 |
| File Format | CSV |

## 2. Variable Definitions

| Variable Name | Description | Data Type | Unit |
|---|---|---|---|
| Date | Date of climate observation | Character / Date | YYYY-MM-DD |
| Surface_Skin_Temperature_C | Land surface skin temperature | Continuous numerical | °C |
| Solar_Radiation_W_m2 | Solar radiation flux | Continuous numerical | W/m² |
| Wind_Speed_m_s | Wind speed | Continuous numerical | m/s |

## 3. Example Observations

| Date | Surface Temperature | Solar Radiation | Wind Speed |
|---|---:|---:|---:|
| 1955-01-01 | 27.77389 | 276.7642 | 5.579542 |
| 1955-01-02 | 28.40402 | 242.4873 | 5.493306 |
| 1955-01-03 | 28.10375 | 289.9563 | 3.148187 |

## 4. Temporal Subsetting

The Shiny application supports five temporal regimes:

- All Daily Observations
- Wet Monsoon (November–April)
- Dry Monsoon (May–October)
- Annual Maxima
- Annual Minima

## 5. Data Processing

Data cleaning, preprocessing and temporal subsetting are performed using the `data_clean.R` script.

## 6. Purpose of Analysis

The dataset is used for:

- Exploratory data analysis
- Maximum Likelihood Estimation (MLE)
- Probability distribution fitting
- Parameter estimation
- Likelihood analysis
- Confidence interval estimation
- Model comparison
- Statistical diagnostics

This dataset supports the STS3409 Computational Statistics Group Assignment 1 at Universiti Putra Malaysia (UPM).
