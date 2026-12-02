# mitopaint manuscript

this repo is in process, and contains the Rproj. and script files necessary to perform the data analysis and generate the visualisations for the mitopaint manuscript that is in preparation.
all contents of this repo in its current state are unpublished, and for all intents and purposes not open to use by any users outside of the Brent Ryan lab group.
note that the data (raw and processed) and outputs (data and figures) are not set to update in git commits until final publication, but scripts are reliant on these files and the structure in the directory for complete functionality.

## structure
- `scripts/` – runnable scripts
- `data/` – input data
- `data/raw/` – raw data
- `data/processed/` – processed data
- `doc/` – documents
- `outputs/` – results
- `outputs/data/` – results data files
- `outputs/figures/` – results figure files

## usage
- `1.` tidy raw mitopaint data (mean per well)
- `2.` plate drift correct mitopaint data (mean per well)
  - `2.1` plate drift correct mitopaint vis (mean per well)
  - `2.2` plate drift raw mitopaint vis (mean per well) 
- `3.` robust zscore norm mitopaint data (mean per well) 
  - `3.1` robust zscore norm mitopaint vis (mean per well) 
- `4.` batch integration mitopaint data (mean per well) 
  - `4.1` batch integration mitopaint vis (mean per well) 
  -  `4.2` batch integration evaluation stats mitopaint data (mean per well) 
- `5.` remove redundant mitopaint data (mean per well) 
  - `5.1` remove redundant mitopaint vis (mean per well) 
- `6.` dim red mitopaint data - avg profile (mean per well) 
  - `6.1` pca- dim red mitopaint vis (mean per well) 
    - `6.1.2` pca scree- dim red mitopaint vis (mean per well) 
    - `6.1.3` pca biplot- dim red mitopaint vis (mean per well) 
    - `6.1.4` pca feature loadings- dim red mitopaint vis (mean per well) 
    - `6.1.5` pca grid- dim red mitopaint vis (mean per well) 
    - `6.1.6` pca ctrls- dim red mitopaint vis (mean per well) 
  - `6.2` umap- dim red mitopaint vis (mean per well) 
    - `6.2.2` umap grid- dim red mitopaint vis (mean per well) 
    - `6.2.3` umap ctrls- dim red mitopaint vis (mean per well) 
  - `6.3` abs zscore feature ranking vis (mean per well) 
    - `6.3.2` abs zscore feature ranking vis- NN (mean per well)
  - `6.4` nn bar- dim red mitopaint vis (mean per well)
    - `6.4.2` nn bar md hits- dim red mitpaint vis (mean per well)
  - `6.5` evaluate k_param- dim red mitopaint vis (mean per well)
- `7.` mahalanobis distance mitopaint data (mean per well) 
  - `7.1` dr- mahalanobis distance classic readouts vis (mean per well) 
  - `7.2` hits- mahalanobis distance mitopaint vis (mean per well) 
  - `7.3` library meta- merge library and hits metadata (mean per well)
- `8.` similarity heatmap mitopaint vis (mean per well) 
  - `8.1` profile heatmap mitopaint vis (mean per well) 
    - `8.1.2` profile heatmap mitopaint vis- NN (mean per well)
  - `8.2` similarity heatmap mitopaint vis- NN (mean per well)
- `9.` classic readouts mitopaint data (mean per well) 
  - `9.1` classic readouts pca vis (mean per well) 
    - `9.1.2` classic readouts pca pearson corr heatmap vis (mean per well) 
  - `9.2` channel corrected spot count mitopaint data (mean per well) 
  - `9.3` classic readouts umap vis (mean per well) 
  - `9.4` classic readouts mitpaint data vis- NN (mean per well)

---
### `1.` tidy raw mitopaint data (mean per well) 
- for mPaintDR2 (N2,N3,N4) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF240627_mPaintDR2_N2",
    batch_name = "N1"
  ),
  N2 = list(
    file_name = "SF240704_mPaintDR2_N3",
    batch_name = "N2"
  ),
  N3 = list(
    file_name = "SF240711_mPaintDR2_N4",
    batch_name = "N3"
  )
)
rm_cols <- c("Timepoint",
            "Number of Analyzed Fields",
            "Time [s]",
            "Temperature",
            "Target Temperature",
            "CO2",	"Target CO2",
            "Nuclei - Number of Objects",
            "Non-border cells Selected - Number of Objects",
            "Non-border cells Selected - Nucleus Area [µm²] - Mean per Well",
            "Non-border cells Selected - Nucleus Roundness - Mean per Well",
            "Non-border cells Selected - Cell Area [µm²] - Mean per Well",
            "Non-border cells Selected - Cell Roundness - Mean per Well",
            "Non-border cells Selected - Intensity Cytoplasm mKeima ph7 Mean - Mean per Well",
            "Non-border cells Selected - Intensity Cytoplasm mKeima ph4/TMRM Mean - Mean per Well",
            "Non-border cells Selected - mKeima ph4/ph7 ratio - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Area [µm²] - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Roundness - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Width [µm] - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Length [µm] - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Ratio Width to Length - Mean per Well",
            "Cell Type",	
            "Cell Count"
)
nuc_count <- "Non-border cells Selected - Number of Objects"
meta_cols <- c("Row",
              "Column",
              "Compound",	
              "Concentration")
rm_cond <- NULL
keep_cond <- NULL
min_nuc <- 100
```
- for mPaintSpace2 (N1,N2,N3) use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260604_mPaintSpace2_N1A",
    batch_name = "N1A"
  ),
  N1B = list(
    file_name = "SF260604_mPaintSpace2_N1B",
    batch_name = "N1B"
  ),
  N2A = list(
    file_name = "SF260604_mPaintSpace2_N2A",
    batch_name = "N2A"
  ),
  N2B = list(
    file_name = "SF260604_mPaintSpace2_N2B",
    batch_name = "N2B"
  ),
  N3A = list(
    file_name = "SF260701_mPaintSpace2_N3A",
    batch_name = "N3A"
  ),
  N3B = list(
    file_name = "SF260701_mPaintSpace2_N3B",
    batch_name = "N3B"
  )
)
rm_cols <- c("Timepoint",
            "Number of Analyzed Fields",
            "Time [s]",
            "Temperature",
            "Target Temperature",
            "CO2",	"Target CO2",
            "Nuclei - Number of Objects",
            "Non-border cells Selected - Number of Objects",
            "Non-border cells Selected - Nucleus Area [¬µm¬≤] - Mean per Well",
            "Non-border cells Selected - Nucleus Roundness - Mean per Well",
            "Non-border cells Selected - Cell Area [¬µm¬≤] - Mean per Well",
            "Non-border cells Selected - Cell Roundness - Mean per Well",
            "Non-border cells Selected - Intensity Cytoplasm mKeima ph7 Mean - Mean per Well",
            "Non-border cells Selected - Intensity Cytoplasm mKeima ph4/TMRM Mean - Mean per Well",
            "Non-border cells Selected - Intensity Cytoplasm TMRM test Mean - Mean per Well",
            "Non-border cells Selected - mKeima ph4/ph7 ratio - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Area [¬µm¬≤] - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Roundness - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Width [¬µm] - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Length [¬µm] - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Ratio Width to Length - Mean per Well",
            "Cell Type",	
            "Cell Count"
)
nuc_count <- "Non-border cells Selected - Number of Objects"
meta_cols <- c("Row",
              "Column",
              "Compound",	
              "Concentration",
              "Condition")
rm_cond <- "UT_0"
keep_cond <- NULL
min_nuc <- 100
```
- for cPaintSpace2 (N1,N2,N3) use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260713_cPaintSpace2_N1A",
    batch_name = "N1A"
  ),
  N1B = list(
    file_name = "SF260713_cPaintSpace2_N1B",
    batch_name = "N1B"
  ),
  N2A = list(
    file_name = "SF260713_cPaintSpace2_N2A",
    batch_name = "N2A"
  ),
  N2B = list(
    file_name = "SF260713_cPaintSpace2_N2B",
    batch_name = "N2B"
  ),
  N3A = list(
    file_name = "SF260713_cPaintSpace2_N3A",
    batch_name = "N3A"
  ),
  N3B = list(
    file_name = "SF260713_cPaintSpace2_N3B",
    batch_name = "N3B"
  )
)
rm_cols <- c("Timepoint",
             "Number of Analyzed Fields",
             "Time [s]",
             "Nuclei - Number of Objects",
             "Non-border cells Selected - Number of Objects"
)
nuc_count <- "Non-border cells Selected - Number of Objects"
meta_cols <- c("Row",
               "Column",
               "Compound",	
               "Concentration",
               "Condition")
rm_cond <- "UT_0"
keep_cond <- NULL
min_nuc <- 100
```
- for mPaintFDA (N1,2,3,4,5,6,7,8) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF250813_mPaintFDA_1",
    batch_name = "N1"
  ),
  N2 = list(
    file_name = "SF250813_mPaintFDA_2",
    batch_name = "N2"
  ),
  N3 = list(
    file_name = "SF250813_mPaintFDA_3",
    batch_name = "N3"
  ),
  N4 = list(
    file_name = "SF250813_mPaintFDA_4",
    batch_name = "N4"
  ),
  N5 = list(
    file_name = "SF250813_mPaintFDA_5",
    batch_name = "N5"
  ),
  N6 = list(
    file_name = "SF250813_mPaintFDA_6",
    batch_name = "N6"
  ),
  N7 = list(
    file_name = "SF250813_mPaintFDA_7",
    batch_name = "N7"
  ),
  N8 = list(
    file_name = "SF250813_mPaintFDA_8",
    batch_name = "N8"
  )
)
rm_cols <- c("Timepoint",
            "Number of Analyzed Fields",
            "Time [s]",
            "Temperature",
            "Target Temperature",
            "CO2",	"Target CO2",
            "Nuclei - Number of Objects",
            "Non-border cells Selected - Number of Objects",
            "Non-border cells Selected - Nucleus Area [¬µm¬≤] - Mean per Well",
            "Non-border cells Selected - Nucleus Roundness - Mean per Well",
            "Non-border cells Selected - Cell Area [¬µm¬≤] - Mean per Well",
            "Non-border cells Selected - Cell Roundness - Mean per Well",
            "Non-border cells Selected - Intensity Cytoplasm mKeima ph7 Mean - Mean per Well",
            "Non-border cells Selected - Intensity Cytoplasm mKeima ph4/TMRM Mean - Mean per Well",
            "Non-border cells Selected - Intensity Cytoplasm TMRM test Mean - Mean per Well",
            "Non-border cells Selected - mKeima ph4/ph7 ratio - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Area [¬µm¬≤] - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Roundness - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Width [¬µm] - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Length [¬µm] - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Ratio Width to Length - Mean per Well",
            "Cell Type",	
            "Cell Count"
)
nuc_count <- "Non-border cells Selected - Number of Objects"
meta_cols <- c("Row",
              "Column",
              "Compound",	
              "Concentration",
              "Condition")
rm_cond <- NULL
keep_cond <- NULL
min_nuc <- 100
```
- for mPaint2DR2 (N1) use the following variables
``` 
batches_info <- list(
  N1 = list(
    file_name = "SF261028_mPaint2DR2_N1",
    batch_name = "N1"
  )
)
rm_cols = c("Timepoint",
            "Sequence",
            "Nuclei - Number of Objects",
            "Non-border cells Selected - Number of Objects",
            "Percentage Cells Selected",
            "Number of Analyzed Fields",
            "Time [s]",
            "Temperature",
            "Target Temperature",
            "CO2",	"Target CO2"
)
nuc_count <- "Percentage Cells Selected"
meta_cols <- c("Row",
              "Column",
              "Compound",	
              "Concentration",
              "Condition")
rm_cond <- NULL
keep_cond <- NULL
min_nuc <- 50
```
- for mPaint2DR2 (N2) use the following variables
```
batches_info <- list(
  N2 = list(
    file_name = "SF261109_mPaint2DR2_N2",
    batch_name = "N2"
  )
)
rm_cols = c("Timepoint",
            "Sequence",
            "Nuclei - Number of Objects",
            "Non-border cells Selected - Number of Objects",
            "Percentage Cells Selected",
            "Number of Analyzed Fields",
            "Time [s]",
            "Temperature",
            "Target Temperature",
            "CO2",	"Target CO2"
)
nuc_count <- "Percentage Cells Selected"
meta_cols <- c("Row",
              "Column",
              "Compound",	
              "Concentration",
              "Condition")
rm_cond <- NULL
keep_cond <- NULL
min_nuc <- 50
```
---
### `1.1` fov- subset wells and tidy raw mitopaint data ###
- for mPaintDR2 (FOV1:9, WELLS1/2/3/4/6/11) use the following variables
```
batches_info <- list(
  FOV1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1",
    batch_name = "FOV1"
  ),
  FOV2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2",
    batch_name = "FOV2"
  ),
  FOV3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3",
    batch_name = "FOV3"
  ),
  FOV4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4",
    batch_name = "FOV4"
  ),
  FOV5 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5",
    batch_name = "FOV5"
  ),
  FOV6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6",
    batch_name = "FOV6"
  ),
  FOV7 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7",
    batch_name = "FOV7"
  ),
  FOV8 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8",
    batch_name = "FOV8"
  ),
  FOV9 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9",
    batch_name = "FOV9"
  )
)
file_name <- "SF240627_mPaintDR2_N2"
rm_cols <- c("Timepoint",
             "Number of Analyzed Fields",
             "Time [s]",
             "Temperature",
             "Target Temperature",
             "CO2",	"Target CO2",
             "Nuclei - Number of Objects",
             "Non-border cells Selected - Number of Objects",
             "Non-border cells Selected - Nucleus Area [µm²] - Mean per Well",
             "Non-border cells Selected - Nucleus Roundness - Mean per Well",
             "Non-border cells Selected - Cell Area [µm²] - Mean per Well",
             "Non-border cells Selected - Cell Roundness - Mean per Well",
             "Non-border cells Selected - Intensity Cytoplasm mKeima ph7 Mean - Mean per Well",
             "Non-border cells Selected - Intensity Cytoplasm mKeima ph4/TMRM Mean - Mean per Well",
             "Non-border cells Selected - mKeima ph4/ph7 ratio - Mean per Well",
             "Non-border cells Selected - mkeima ph7 mitochondria Area [µm²] - Mean per Well",
             "Non-border cells Selected - mkeima ph7 mitochondria Roundness - Mean per Well",
             "Non-border cells Selected - mkeima ph7 mitochondria Width [µm] - Mean per Well",
             "Non-border cells Selected - mkeima ph7 mitochondria Length [µm] - Mean per Well",
             "Non-border cells Selected - mkeima ph7 mitochondria Ratio Width to Length - Mean per Well",
             "Cell Type",	
             "Cell Count"
)
nuc_count <- "Non-border cells Selected - Number of Objects"
meta_cols <- c("Row",
               "Column",
               "Compound",	
               "Concentration",
               "Condition")
rm_cond <- NULL
keep_cond <- NULL
min_nuc <- 100
wells_info <- list(
  WELL1 = c(2,23),
  WELL2 = c(2,9,16,23),
  WELL3 = c(2,6,10,14,18,23),
  WELL4 = c(1,5,8,11,14,17,20,23),
  WELL6 = c(2,4,6,8,10,12,13,15,17,19,21,23),
  WELL11 = NULL
)
```
---
### `2.` plate drift correct mitopaint data (mean per well) 
- for mPaintDR2 (N2,N3,N4) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF240627_mPaintDR2_N2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2 = list(
    file_name = "SF240704_mPaintDR2_N3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N3 = list(
    file_name = "SF240711_mPaintDR2_N4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  )
)
p_sig <- 0.05
apply_corr <- TRUE
```
- for mPaintSpace2 (N1,N2,N3) use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260604_mPaintSpace2_N1A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                    "7_9","8_2","9_9","10_2","11_9",
                    "12_2","13_9","14_2","15_9",
                    "16_2","17_9","18_2","19_9",
                    "20_2","21_9","22_2","23_9")
  ),
  N1B = list(
    file_name = "SF260604_mPaintSpace2_N1B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
),
    N2A = list(
    file_name = "SF260604_mPaintSpace2_N2A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
 N2B = list(
    file_name = "SF260604_mPaintSpace2_N2B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                    "7_9","8_2","9_9","10_2","11_9",
                    "12_2","13_9","14_2","15_9",
                    "16_2","17_9","18_2","19_9",
                    "20_2","21_9","22_2","23_9")
  ),
  N3A = list(
    file_name = "SF260701_mPaintSpace2_N3A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                    "7_9","8_2","9_9","10_2","11_9",
                    "12_2","13_9","14_2","15_9",
                    "16_2","17_9","18_2","19_9",
                    "20_2","21_9","22_2","23_9")
  ),
  N3B = list(
    file_name = "SF260701_mPaintSpace2_N3B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
)
)
p_sig <- 0.05
apply_corr <- TRUE
```
- for cPaintSpace2 (N1,N2,N3) use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260713_cPaintSpace2_N1A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N1B = list(
    file_name = "SF260713_cPaintSpace2_N1B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2A = list(
    file_name = "SF260713_cPaintSpace2_N2A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2B = list(
    file_name = "SF260713_cPaintSpace2_N2B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3A = list(
    file_name = "SF260713_cPaintSpace2_N3A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3B = list(
    file_name = "SF260713_cPaintSpace2_N3B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  )
)
p_sig <- 0.05
apply_corr <- TRUE
```
- for mPaintFDA (N1,2,3,4,5,6,7,8) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF250813_mPaintFDA_1",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N2 = list(
    file_name = "SF250813_mPaintFDA_2",
    dmso_wells = c("2_8","4_8","6_8","8_8","10_8","12_8",
                   "14_8","16_8","18_8","20_8","22_8",
                   "3_15","5_15","7_15","9_15","11_15",
                   "13_15","15_15","17_15","19_15","21_15","23_15")
  ),
  N3 = list(
    file_name = "SF250813_mPaintFDA_3",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N4 = list(
    file_name = "SF250813_mPaintFDA_4",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N5 = list(
    file_name = "SF250813_mPaintFDA_5",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N6 = list(
    file_name = "SF250813_mPaintFDA_6",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N7 = list(
    file_name = "SF250813_mPaintFDA_7",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N8 = list(
    file_name = "SF250813_mPaintFDA_8",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  )
)
p_sig <- 0.05
apply_corr <- TRUE
```
- for mPaint2DR2 (N1) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF261028_mPaint2DR2_N1",
    dmso_wells = c(
      "2_9","2_2","3_2","3_9","4_9","5_2","5_9","6_9","6_2","7_2","7_9","8_9",
      "8_2","9_2","9_9","10_9","10_2","11_2","11_9","12_9","12_2","13_2","13_9",
      "14_9","14_2","15_2","15_9","16_9","16_2","17_2","17_9","18_9","18_2",
      "19_2","19_9","20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9"
      )
  )
)
p_sig <- 0.05
apply_corr <- TRUE
```
- for mPaint2DR2 (N2) use the following variables
``` 
batches_info <- list(
  N2 = list(
    file_name = "SF261109_mPaint2DR2_N2",
    dmso_wells = c(
      "2_15","2_8","3_8","3_15","4_15","4_8","5_8","5_15","6_8","7_8","7_15",
      "8_15","8_8","9_8","9_15","10_15","10_8","11_8","11_15","12_15","12_8",
      "13_8","13_15","14_15","14_8","15_8","15_15","16_15","16_8","17_8",
      "17_15","18_15","18_8","19_8","19_15","20_15","20_8","21_8","22_15",
      "22_8","23_8","23_15"
    )
  )
)
p_sig <- 0.05
apply_corr <- TRUE
```
- for mPaintDR2 (FOV1:9, WELLS1/2/3/4/6/11) use the following variables
```
batches_info <- list(
  N2_FOV1_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL1",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",           
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",       
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL1",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL1",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL1",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL1",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL1",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL1",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL1",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL1",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL2",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL2",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL2",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL2",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL2",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL2",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                    
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL2",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL2",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL2",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL3",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL3",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL3",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL3",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL3",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",           
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",      
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",              
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL3",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",               
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL3",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL3",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL3",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL4",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL4",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",      
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",               
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL4",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL4",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",             
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL4",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                 
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL4",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                 
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL4",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                   
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL4",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                 
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL4",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL6",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL6",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL6",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",               
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL6",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL6",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL6",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL6",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL6",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL6",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",              
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL11",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL11",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL11",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL11",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",              
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL11",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL11",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL11",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                    
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                    
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL11",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                    
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                    
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                    
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL11",
     dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                    "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                    
                    "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                    
                    "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                    
                    "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  )
)
p_sig <- 0.05
apply_corr <- TRUE
```
---
### `2.1` plate drift correct mitopaint vis (mean per well) 
- for mPaintDR2 (N2,N3,N4) use the following variables
```
batches_info <- list(
  N1 = list(file_name = "SF240627_mPaintDR2_N2",
            dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                           "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                           "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                           "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                           "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")),
  N2 = list(file_name = "SF240704_mPaintDR2_N3",
            dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                           "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                           "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                           "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                           "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")),
  N3 = list(file_name = "SF240711_mPaintDR2_N4",
            dmso_wells =  c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                            "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                            "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                            "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                            "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9"))
)
perc_width <- 4.2
perc_height <- 6.4
file_name <- "mPaintDR2_N2_N3_N4"
pos_control <- "CCCP_30"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
chan_cols <- c(
  "TMRM" = "#FFB000",
  "CellRox" = "#DC267F",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100",
    "BFP" = "#7E8CF3FF",
  "Other" = "grey60"
)
match_ids <- NULL
```
- for mPaintSpace2 (N1,N2,N3) use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260604_mPaintSpace2_N1A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N1B = list(
    file_name = "SF260604_mPaintSpace2_N1B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2A = list(
    file_name = "SF260604_mPaintSpace2_N2A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2B = list(
    file_name = "SF260604_mPaintSpace2_N2B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3A = list(
    file_name = "SF260701_mPaintSpace2_N3A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3B = list(
    file_name = "SF260701_mPaintSpace2_N3B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  )
)
perc_width <- 6.2
perc_height <- 6.4
file_name <- "mPaintSpace2_N1_N2_N3"
pos_control <- "CCCP_20"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
chan_cols <- c(
  "TMRM" = "#FFB000",
  "CellRox" = "#DC267F",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100",
    "BFP" = "#7E8CF3FF",
  "Other" = "grey60"
)
match_ids <- NULL
```
- for cPaintSpace2 (N1,N2,N3) use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260713_cPaintSpace2_N1A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N1B = list(
    file_name = "SF260713_cPaintSpace2_N1B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2A = list(
    file_name = "SF260713_cPaintSpace2_N2A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2B = list(
    file_name = "SF260713_cPaintSpace2_N2B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3A = list(
    file_name = "SF260713_cPaintSpace2_N3A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3B = list(
    file_name = "SF260713_cPaintSpace2_N3B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  )
)
perc_width <- 6.2
perc_height <- 6.4
file_name <- "cPaintSpace2_N1_N2_N3"
pos_control <- "CCCP_20"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
chan_cols <- c(
  "Concanavalin A 488" = "yellowgreen",
  "MitoTracker Deep Red" = "#DC267F",
  "Phalloidin 568 WGA 555" = "#FFB000",
  "SYTO 14" = "#23CC86",
  "Hoechst" = "#7E8CF3FF",
  "Other" = "grey60"
)
match_ids <- NULL
```
- for mPaintFDA (N1,2,3,4,5,6,7,8) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF250813_mPaintFDA_1",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N2 = list(
    file_name = "SF250813_mPaintFDA_2",
    dmso_wells = c("2_8","4_8","6_8","8_8","10_8","12_8",
                   "14_8","16_8","18_8","20_8","22_8",
                   "3_15","5_15","7_15","9_15","11_15",
                   "13_15","15_15","17_15","19_15","21_15","23_15")
  ),
  N3 = list(
    file_name = "SF250813_mPaintFDA_3",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N4 = list(
    file_name = "SF250813_mPaintFDA_4",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N5 = list(
    file_name = "SF250813_mPaintFDA_5",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N6 = list(
    file_name = "SF250813_mPaintFDA_6",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N7 = list(
    file_name = "SF250813_mPaintFDA_7",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N8 = list(
    file_name = "SF250813_mPaintFDA_8",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  )
)
perc_width <- 8.6
perc_height <- 6.4
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
pos_control <- "CCCP_30"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
chan_cols <- c(
  "TMRM" = "#FFB000",
  "CellRox" = "#DC267F",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100",
    "BFP" = "#7E8CF3FF",
  "Other" = "grey60"
)
match_ids <- NULL
```
- for mPaint2DR2 (N1) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF261028_mPaint2DR2_N1",
    dmso_wells = c(
      "2_9","2_2","3_2","3_9","4_9","5_2","5_9","6_9","6_2","7_2","7_9","8_9",
      "8_2","9_2","9_9","10_9","10_2","11_2","11_9","12_9","12_2","13_2","13_9",
      "14_9","14_2","15_2","15_9","16_9","16_2","17_2","17_9","18_9","18_2",
      "19_2","19_9","20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9"
    )
  )
)
perc_width <- 4
perc_height <- 5
file_name <- "mPaint2DR2_N1"
pos_control <- "CCCP_30"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
chan_cols <- c(
  "Alexa 647" = "#DC267F",
  "Alexa 488" = "yellowgreen",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100",
  "BFP" = "#7E8CF3FF",
  "Other" = "grey60"
)
match_ids <- NULL
```
- for mPaint2DR2 (N2) use the following variables
``` 
batches_info <- list(
  N2 = list(
    file_name = "SF261109_mPaint2DR2_N2",
    dmso_wells = c(
      "2_15","2_8","3_8","3_15","4_15","4_8","5_8","5_15","6_8","7_8","7_15",
      "8_15","8_8","9_8","9_15","10_15","10_8","11_8","11_15","12_15","12_8",
      "13_8","13_15","14_15","14_8","15_8","15_15","16_15","16_8","17_8",
      "17_15","18_15","18_8","19_8","19_15","20_15","20_8","21_8","22_15",
      "22_8","23_8","23_15"
    )
  )
)
perc_width <- 4
perc_height <- 5
file_name <- "mPaint2DR2_N2"
pos_control <- "CCCP_30"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
chan_cols <- c(
  "Alexa 647" = "#DC267F",
  "Alexa 488" = "yellowgreen",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100",
  "BFP" = "#7E8CF3FF",
  "Other" = "grey60"
)
match_ids <- NULL
```
- for mPaintDR2 (FOV1:9, WELLS1/2/3/4/6/11) use the following variables
```
batches_info <- list(
  N2_FOV1_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",           
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",       
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                    
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",           
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",      
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",              
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",               
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",      
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",               
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",             
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                 
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                 
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                   
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                 
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",               
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",              
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",              
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                    
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                    
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                    
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                    
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                    
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                    
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                    
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                    
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  )
)
perc_width <- 70
perc_height <- 8
file_name <- "mPaintDR2_N2_FOV"
pos_control <- "CCCP_30"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
chan_cols <- c(
  "TMRM" = "#FFB000",
  "CellRox" = "#DC267F",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100",
  "BFP" = "#7E8CF3FF",
  "Other" = "grey60"
)
```
---
### `2.2` plate drift raw mitopaint vis (mean per well) 
- for mPaintDrift_DMSO (N1) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF240215_mPaintDrift_DMSO_N1",
    batch_name = "N1"
  )
)
meta_cols <- c("Row",
                "Column",
                "Compound",	
                "Concentration")
rm_cols <- c("Timepoint",
            "Number of Analyzed Fields",
            "Time [s]",
            "Temperature",
            "Target Temperature",
            "CO2",	"Target CO2",
            "Nuclei - Number of Objects",
            "Non-border cells Selected - Number of Objects",
            "Non-border cells Selected - Nucleus Area [¬µm¬≤] - Mean per Well",
            "Non-border cells Selected - Nucleus Roundness - Mean per Well",
            "Non-border cells Selected - Cell Area [¬µm¬≤] - Mean per Well",
            "Non-border cells Selected - Cell Roundness - Mean per Well",
            "Non-border cells Selected - Intensity Cytoplasm mKeima ph7 Mean - Mean per Well",
            "Non-border cells Selected - Intensity Cytoplasm mKeima ph4/TMRM Mean - Mean per Well",
            "Non-border cells Selected - mKeima ph4/ph7 ratio - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Area [¬µm¬≤] - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Roundness - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Width [¬µm] - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Length [¬µm] - Mean per Well",
            "Non-border cells Selected - mkeima ph7 mitochondria Ratio Width to Length - Mean per Well",
            "Cell Type",	
            "Cell Count"
)
plot_var <- c("Intensity Cytoplasm Region TMRM test Mean",
              "Intensity Cytoplasm Region CellRox Deep Red test Mean")
legend_titles <- c(
  "TMRM Intensity",
  "CellROX Intensity"
)
```
---
### `2.3` plate drift dim red vis (mean per well) ###
- for mPaintDR2 (N2,N3,N4) use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
avg_profile <- FALSE
plot_width <- 12
plot_height <- 3
grid_width <- 3
plot_cond <- c("DMSO_0", "CCCP_30", "ROT_10")
```
---
### `3.` robust zscore norm mitopaint data 
- for mPaintDR2 (N2,N3,N4) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF240627_mPaintDR2_N2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2 = list(
    file_name = "SF240704_mPaintDR2_N3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N3 = list(
    file_name = "SF240711_mPaintDR2_N4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  )
)
```
- for mPaintSpace2 (N1,N2,N3) use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260604_mPaintSpace2_N1A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N1B = list(
    file_name = "SF260604_mPaintSpace2_N1B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2A = list(
    file_name = "SF260604_mPaintSpace2_N2A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2B = list(
    file_name = "SF260604_mPaintSpace2_N2B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3A = list(
    file_name = "SF260701_mPaintSpace2_N3A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3B = list(
    file_name = "SF260701_mPaintSpace2_N3B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  )
)
```
- for cPaintSpace2 (N1,N2,N3) use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260713_cPaintSpace2_N1A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N1B = list(
    file_name = "SF260713_cPaintSpace2_N1B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2A = list(
    file_name = "SF260713_cPaintSpace2_N2A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2B = list(
    file_name = "SF260713_cPaintSpace2_N2B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3A = list(
    file_name = "SF260713_cPaintSpace2_N3A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3B = list(
    file_name = "SF260713_cPaintSpace2_N3B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  )
)
```
- for mPaintFDA (N1,2,3,4,5,6,7,8) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF250813_mPaintFDA_1",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N2 = list(
    file_name = "SF250813_mPaintFDA_2",
    dmso_wells = c("2_8","4_8","6_8","8_8","10_8","12_8",
                   "14_8","16_8","18_8","20_8","22_8",
                   "3_15","5_15","7_15","9_15","11_15",
                   "13_15","15_15","17_15","19_15","21_15","23_15")
  ),
  N3 = list(
    file_name = "SF250813_mPaintFDA_3",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N4 = list(
    file_name = "SF250813_mPaintFDA_4",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N5 = list(
    file_name = "SF250813_mPaintFDA_5",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N6 = list(
    file_name = "SF250813_mPaintFDA_6",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N7 = list(
    file_name = "SF250813_mPaintFDA_7",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N8 = list(
    file_name = "SF250813_mPaintFDA_8",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  )
)
```
- for mPaint2DR2 (N1) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF261028_mPaint2DR2_N1",
    dmso_wells = c(
      "2_9","2_2","3_2","3_9","4_9","5_2","5_9","6_9","6_2","7_2","7_9","8_9",
      "8_2","9_2","9_9","10_9","10_2","11_2","11_9","12_9","12_2","13_2","13_9",
      "14_9","14_2","15_2","15_9","16_9","16_2","17_2","17_9","18_9","18_2",
      "19_2","19_9","20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9"
    )
  )
)
```
- for mPaint2DR2 (N2) use the following variables
```
batches_info <- list(
  N2 = list(
    file_name = "SF261109_mPaint2DR2_N2",
    dmso_wells = c(
      "2_15","2_8","3_8","3_15","4_15","4_8","5_8","5_15","6_8","7_8","7_15",
      "8_15","8_8","9_8","9_15","10_15","10_8","11_8","11_15","12_15","12_8",
      "13_8","13_15","14_15","14_8","15_8","15_15","16_15","16_8","17_8",
      "17_15","18_15","18_8","19_8","19_15","20_15","20_8","21_8","22_15",
      "22_8","23_8","23_15"
    )
  )
)
```
- for mPaintDR2 (FOV1:9, WELLS1/2/3/4/6/11) use the following variables
```
batches_info <- list(
  N2_FOV1_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",           
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",       
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                    
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",           
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",      
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",              
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",               
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",      
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",               
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",             
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                 
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                 
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                   
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                 
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",               
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",              
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV1_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",              
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                    
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                    
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                    
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                    
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                    
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                    
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                    
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                    
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  )
)
```
---
### `3.1` robust zscore norm mitopaint vis (mean per well) 
- for mPaintDR2 (N2,N3,N4) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF240627_mPaintDR2_N2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2 = list(
    file_name = "SF240704_mPaintDR2_N3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N3 = list(
    file_name = "SF240711_mPaintDR2_N4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  )
)
```
- for mPaintSpace2 (N1,N2,N3) use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260604_mPaintSpace2_N1A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N1B = list(
    file_name = "SF260604_mPaintSpace2_N1B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2A = list(
    file_name = "SF260604_mPaintSpace2_N2A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2B = list(
    file_name = "SF260604_mPaintSpace2_N2B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3A = list(
    file_name = "SF260701_mPaintSpace2_N3A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3B = list(
    file_name = "SF260701_mPaintSpace2_N3B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  )
)
```
- for cPaintSpace2 (N1,N2,N3) use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260713_cPaintSpace2_N1A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N1B = list(
    file_name = "SF260713_cPaintSpace2_N1B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2A = list(
    file_name = "SF260713_cPaintSpace2_N2A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2B = list(
    file_name = "SF260713_cPaintSpace2_N2B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3A = list(
    file_name = "SF260713_cPaintSpace2_N3A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3B = list(
    file_name = "SF260713_cPaintSpace2_N3B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  )
)
```
- for mPaintFDA (N1,2,3,4,5,6,7,8) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF250813_mPaintFDA_1",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N2 = list(
    file_name = "SF250813_mPaintFDA_2",
    dmso_wells = c("2_8","4_8","6_8","8_8","10_8","12_8",
                   "14_8","16_8","18_8","20_8","22_8",
                   "3_15","5_15","7_15","9_15","11_15",
                   "13_15","15_15","17_15","19_15","21_15","23_15")
  ),
  N3 = list(
    file_name = "SF250813_mPaintFDA_3",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N4 = list(
    file_name = "SF250813_mPaintFDA_4",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N5 = list(
    file_name = "SF250813_mPaintFDA_5",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N6 = list(
    file_name = "SF250813_mPaintFDA_6",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N7 = list(
    file_name = "SF250813_mPaintFDA_7",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N8 = list(
    file_name = "SF250813_mPaintFDA_8",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  )
)
```
- for mPaint2DR2 (N1) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF261028_mPaint2DR2_N1",
    dmso_wells = c(
      "2_9","2_2","3_2","3_9","4_9","5_2","5_9","6_9","6_2","7_2","7_9","8_9",
      "8_2","9_2","9_9","10_9","10_2","11_2","11_9","12_9","12_2","13_2","13_9",
      "14_9","14_2","15_2","15_9","16_9","16_2","17_2","17_9","18_9","18_2",
      "19_2","19_9","20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9"
    )
  )
)
```
- for mPaint2DR2 (N2) use the following variables
```
batches_info <- list(
  N2 = list(
    file_name = "SF261109_mPaint2DR2_N2",
    dmso_wells = c(
      "2_15","2_8","3_8","3_15","4_15","4_8","5_8","5_15","6_8","7_8","7_15",
      "8_15","8_8","9_8","9_15","10_15","10_8","11_8","11_15","12_15","12_8",
      "13_8","13_15","14_15","14_8","15_8","15_15","16_15","16_8","17_8",
      "17_15","18_15","18_8","19_8","19_15","20_15","20_8","21_8","22_15",
      "22_8","23_8","23_15"
    )
  )
)
```
---
### `4.` batch integration mitopaint data (mean per well) 
- for mPaintDR2 (N2,N3,N4) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF240627_mPaintDR2_N2"
  ),
  N2 = list(
    file_name = "SF240704_mPaintDR2_N3"
  ),
  N3 = list(
    file_name = "SF240711_mPaintDR2_N4"
  )
)
file_name <- "mPaintDR2_N2_N3_N4"
k_weight <- 50
dim <- 1:30
k_anchor <- 5
k_filter <- 200
k_score <- 30
```
- for mPaintSpace2 (N1,N2,N3) use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260604_mPaintSpace2_N1A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N1B = list(
    file_name = "SF260604_mPaintSpace2_N1B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2A = list(
    file_name = "SF260604_mPaintSpace2_N2A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2B = list(
    file_name = "SF260604_mPaintSpace2_N2B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3A = list(
    file_name = "SF260701_mPaintSpace2_N3A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3B = list(
    file_name = "SF260701_mPaintSpace2_N3B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  )
)
file_name <- "mPaintSpace2_N1_N2_N3"
k_weight <- 50
dim <- 1:30
k_anchor <- 5
k_filter <- 200
k_score <- 30
```
- for cPaintSpace2 (N1,N2,N3) use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260713_cPaintSpace2_N1A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N1B = list(
    file_name = "SF260713_cPaintSpace2_N1B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2A = list(
    file_name = "SF260713_cPaintSpace2_N2A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N2B = list(
    file_name = "SF260713_cPaintSpace2_N2B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3A = list(
    file_name = "SF260713_cPaintSpace2_N3A",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  ),
  N3B = list(
    file_name = "SF260713_cPaintSpace2_N3B",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9")
  )
)
file_name <- "cPaintSpace2_N1_N2_N3"
k_weight <- 50
dim <- 1:30
k_anchor <- 5
k_filter <- 200
k_score <- 30
```
- for mPaintFDA (N1,2,3,4,5,6,7,8) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF250813_mPaintFDA_1",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N2 = list(
    file_name = "SF250813_mPaintFDA_2",
    dmso_wells = c("2_8","4_8","6_8","8_8","10_8","12_8",
                   "14_8","16_8","18_8","20_8","22_8",
                   "3_15","5_15","7_15","9_15","11_15",
                   "13_15","15_15","17_15","19_15","21_15","23_15")
  ),
  N3 = list(
    file_name = "SF250813_mPaintFDA_3",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N4 = list(
    file_name = "SF250813_mPaintFDA_4",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N5 = list(
    file_name = "SF250813_mPaintFDA_5",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N6 = list(
    file_name = "SF250813_mPaintFDA_6",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N7 = list(
    file_name = "SF250813_mPaintFDA_7",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  ),
  N8 = list(
    file_name = "SF250813_mPaintFDA_8",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9")
  )
)
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
k_weight <- 50
dim <- 1:30
k_anchor <- 5
k_filter <- 200
k_score <- 30
```
- for mPaint2DR2 (N1) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF261028_mPaint2DR2_N1",
    dmso_wells = c(
      "2_9","2_2","3_2","3_9","4_9","5_2","5_9","6_9","6_2","7_2","7_9","8_9",
      "8_2","9_2","9_9","10_9","10_2","11_2","11_9","12_9","12_2","13_2","13_9",
      "14_9","14_2","15_2","15_9","16_9","16_2","17_2","17_9","18_9","18_2",
      "19_2","19_9","20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9"
    )
  )
)
file_name <- "mPaint2DR2_N1"
k_weight <- 50
dim <- 1:30
k_anchor <- 5
k_filter <- 200
k_score <- 30
```
- for mPaint2DR2 (N2) use the following variables
```
batches_info <- list(
  N2 = list(
    file_name = "SF261109_mPaint2DR2_N2",
    dmso_wells = c(
      "2_15","2_8","3_8","3_15","4_15","4_8","5_8","5_15","6_8","7_8","7_15",
      "8_15","8_8","9_8","9_15","10_15","10_8","11_8","11_15","12_15","12_8",
      "13_8","13_15","14_15","14_8","15_8","15_15","16_15","16_8","17_8",
      "17_15","18_15","18_8","19_8","19_15","20_15","20_8","21_8","22_15",
      "22_8","23_8","23_15"
    )
  )
)
file_name <- "mPaint2DR2_N2"
k_weight <- 50
dim <- 1:30
k_anchor <- 5
k_filter <- 200
k_score <- 30
```
- for mPaintDR2 (N2_FOV_WELL1) use the following variables
```
batches_info <- list(
  N2_FOV1_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",           
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",       
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL1 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL1",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  )
)
file_name <- "mPaintDR2_N2_FOV_WELL1"
k_anchor <- 5
k_filter <- 30
k_score <- 10
k_weight <- 20
dim <- 1:25
```
- for mPaintDR2 (N2_FOV_WELL2) use the following variables
```
batches_info <- list(
  N2_FOV1_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                    
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL2 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL2",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  )
)
file_name <- "mPaintDR2_N2_FOV_WELL2"
k_weight <- 50
dim <- 1:30
k_anchor <- 5
k_filter <- 200
k_score <- 30
```
- for mPaintDR2 (N2_FOV_WELL3) use the following variables
```
batches_info <- list(
  N2_FOV1_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",           
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",      
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",              
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",               
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL3 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL3",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  )
)
file_name <- "mPaintDR2_N2_FOV_WELL3"
k_weight <- 50
dim <- 1:30
k_anchor <- 5
k_filter <- 200
k_score <- 30
```
- for mPaintDR2 (N2_FOV_WELL4) use the following variables
```
batches_info <- list(
  N2_FOV1_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",      
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",               
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",             
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                 
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                 
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                   
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                 
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL4 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL4",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  )
)
file_name <- "mPaintDR2_N2_FOV_WELL4"
k_weight <- 50
dim <- 1:30
k_anchor <- 5
k_filter <- 200
k_score <- 30
```
- for mPaintDR2 (N2_FOV_WELL6) use the following variables
```
batches_info <- list(
  N2_FOV1_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",               
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",        
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",            
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",            
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",               
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",           
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL6 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL6",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",              
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  )
)
file_name <- "mPaintDR2_N2_FOV_WELL6"
k_weight <- 50
dim <- 1:30
k_anchor <- 5
k_filter <- 200
k_score <- 30
```
- for mPaintDR2 (N2_FOV_WELL11) use the following variables
```
batches_info <- list(
  N2_FOV1_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV1_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",             
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",         
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                 
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV2_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV2_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV3_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV3_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",               
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV4_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV4_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                  
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",              
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV5_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV5_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",              
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",          
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                 
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                  
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV6_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV6_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                  
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV7_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV7_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                    
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                   
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                    
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV8_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV8_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                    
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                    
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                    
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  ),
  N2_FOV9_WELL11 = list(
    file_name = "SF240627_mPaintDR2_N2_FOV9_WELL11",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",                    
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",                    
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",                    
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",                    
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9")
  )
)
file_name <- "mPaintDR2_N2_FOV_WELL11"
k_weight <- 50
dim <- 1:30
k_anchor <- 5
k_filter <- 200
k_score <- 30
```
---
### `4.1` batch integration mitopaint vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_state <- c("integrated", "unintegrated")
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
n_neighbors <- 30
n_epochs <- 500
avg_profile <- FALSE
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- c("integrated", "unintegrated")
pastel_cols <- lighten(c("#440154FF","#414487FF","#2A788EFF","#22A884FF","#7AD151FF","#FDE725FF"), amount = 0.3)
n_neighbors <- 30
n_epochs <- 500
avg_profile <- FALSE
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- c("integrated", "unintegrated")
pastel_cols <- lighten(c("#440154FF","#414487FF","#2A788EFF","#22A884FF","#7AD151FF","#FDE725FF"), amount = 0.3)
n_neighbors <- 30
n_epochs <- 500
avg_profile <- FALSE
```
- for mPaintFDA (N1,2,3,4,5,6,7,8) use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- c("integrated", "unintegrated")
pastel_cols <- lighten(c("#440154FF","#46337EFF","#365C8DFF","#277F8EFF","#1FA187FF","#4AC16DFF","#9FDA3AFF","#FDE725FF"), amount = 0.3)
n_neighbors <- 30
n_epochs <- 500
avg_profile <- TRUE
```
---
### `4.2` batch integration evaluation stats mitopaint data (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_states <- c("integrated", "unintegrated")
ctrl_cond <- c("DMSO_0", "CCCP_30", "ROT_10")
avg_profile <- FALSE
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_states <- c("integrated", "unintegrated")
ctrl_cond <- c("DMSO_0", "CCCP_20", "ROT_3")
avg_profile <- FALSE
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- c("integrated", "unintegrated")
ctrl_cond <- c("DMSO_0", "CCCP_20", "ROT_3")
avg_profile <- FALSE
```
- for mPaintFDA (N1,2,3,4,5,6,7,8) use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_states <- c("integrated", "unintegrated")
ctrl_cond <- c("DMSO_0", "CCCP_30", "ROT_4")
avg_profile <- TRUE
```
---
### `5.` remove redundant mitopaint data (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
integrate_state <- "integrated"
dataset_name <- "mPaintDR2_N2_N3_N4"
cor_thresh <- 0.95
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
dataset_name <- "mPaintSpace2_N1_N2_N3"
cor_thresh <- 0.95
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
```
- for cPaintSpace2 (N1,N2,N3) use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
dataset_name <- "cPaintSpace2_N1_N2_N3"
cor_thresh <- 0.95
var_tol <- 1e-12
excl_feats <- NULL
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
integrate_state <- "integrated"
dataset_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
cor_thresh <- 0.95
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
```
- for mPaint2DR2 (N1) use the following variables
```
file_name <- "mPaint2DR2_N1"
integrate_state <- "unintegrated"
dataset_name <- "mPaint2DR2_N1"
cor_thresh <- 0.95
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
```
- for mPaint2DR2 (N2) use the following variables
``` 
file_name <- "mPaint2DR2_N2"
integrate_state <- "unintegrated"
dataset_name <- "mPaint2DR2_N2"
cor_thresh <- 0.95
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
```
- for mPaintDR2 (N2_FOV_WELL1) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL1"
integrate_state <- "integrated"
dataset_name <- "mPaintDR2_N2_FOV_WELL1"
cor_thresh <- 0.95
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
```
- for mPaintDR2 (N2_FOV_WELL2) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL2"
integrate_state <- "integrated"
dataset_name <- "mPaintDR2_N2_FOV_WELL2"
cor_thresh <- 0.95
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
```
- for mPaintDR2 (N2_FOV_WELL3) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL3"
integrate_state <- "integrated"
dataset_name <- "mPaintDR2_N2_FOV_WELL3"
cor_thresh <- 0.95
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
```
- for mPaintDR2 (N2_FOV_WELL4) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL4"
integrate_state <- "integrated"
dataset_name <- "mPaintDR2_N2_FOV_WELL4"
cor_thresh <- 0.95
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
```
- for mPaintDR2 (N2_FOV_WELL6) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL6"
integrate_state <- "integrated"
dataset_name <- "mPaintDR2_N2_FOV_WELL6"
cor_thresh <- 0.95
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
```
- for mPaintDR2 (N2_FOV_WELL11) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL11"
integrate_state <- "integrated"
dataset_name <- "mPaintDR2_N2_FOV_WELL11"
cor_thresh <- 0.95
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
```
---
### `5.1` remove redundant mitopaint vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
integrate_state <- "integrated"
dataset_name <- "mPaintDR2_N2_N3_N4"
cor_thresh <- 0.95
cor_thresh_range_scree <- seq(from = 0.90, to = 1, by = 0.01)
cor_thresh_range_pca <- seq(from = 0.65, to = 1, by = 0.05)
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
patterns <- c(
  "mTagBFP2" = "mTagBFP2",
  "CellROX" = "CellRox",
  "mt-Keima pH7" = "mt-Keima pH7",
  "mt-Keima pH4" = "mt-Keima pH4",
  "TMRM" = "TMRM test"
)
pattern_cols <- c("TMRM" = "#FFB000", "CellROX" = "#DC267F", "mt-Keima pH7" = "#23CC86", "mt-Keima pH4" = "#FE6100", "Other" = "grey70")
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
dataset_name <- "mPaintSpace2_N1_N2_N3"
cor_thresh <- 0.95
cor_thresh_range_scree <- seq(from = 0.90, to = 1, by = 0.01)
cor_thresh_range_pca <- seq(from = 0.65, to = 1, by = 0.05)
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
patterns <- c(
  "mTagBFP2" = "mTagBFP2",
  "CellROX" = "CellRox",
  "mt-Keima pH7" = "mt-Keima pH7",
  "mt-Keima pH4" = "mt-Keima pH4",
  "TMRM" = "TMRM test"
)
pattern_cols <- c("TMRM" = "#FFB000", "CellROX" = "#DC267F", "mt-Keima pH7" = "#23CC86", "mt-Keima pH4" = "#FE6100", "Other" = "grey70")
```
- for cPaintSpace2 (N1,N2,N3) use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
dataset_name <- "cPaintSpace2_N1_N2_N3"
cor_thresh <- 0.95
cor_thresh_range_scree <- seq(from = 0.90, to = 1, by = 0.01)
cor_thresh_range_pca <- seq(from = 0.65, to = 1, by = 0.05)
var_tol <- 1e-12
excl_feats <- NULL
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
patterns <- c(
  "Concanavalin A 488" = "Concanavalin A 488",
  "MitoTracker Deep Red" = "MitoTracker Deep Red",
  "Phalloidin 568 WGA 555" = "Phalloidin 568 WGA 555",
  "SYTO 14" = "SYTO 14",
  "Hoechst" = "Hoechst"
)
pattern_cols <- c(
  "Concanavalin A 488" = "yellowgreen",
  "MitoTracker Deep Red" = "#DC267F",
  "Phalloidin 568 WGA 555" = "#FFB000",
  "SYTO 14" = "#23CC86",
  "Hoechst" = "#7E8CF3FF",
  "Other" = "grey60"
)
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
integrate_state <- "integrated"
dataset_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
cor_thresh <- 0.95
cor_thresh_range_scree <- seq(from = 0.90, to = 1, by = 0.01)
cor_thresh_range_pca <- seq(from = 0.65, to = 1, by = 0.05)
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
patterns <- c(
  "mTagBFP2" = "mTagBFP2",
  "CellROX" = "CellRox",
  "mt-Keima pH7" = "mt-Keima pH7",
  "mt-Keima pH4" = "mt-Keima pH4",
  "TMRM" = "TMRM test"
)
pattern_cols <- c("TMRM" = "#FFB000", "CellROX" = "#DC267F", "mt-Keima pH7" = "#23CC86", "mt-Keima pH4" = "#FE6100", "Other" = "grey70")
```
- for mPaint2DR2 (N1) use the following variables
```
file_name <- "mPaint2DR2_N1"
integrate_state <- "unintegrated"
dataset_name <- "mPaint2DR2_N1"
cor_thresh <- 0.95
cor_thresh_range_scree <- seq(from = 0.90, to = 1, by = 0.01)
cor_thresh_range_pca <- seq(from = 0.65, to = 1, by = 0.05)
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
patterns <- c(
  "mTagBFP2" = "mTagBFP2",
  "CellROX" = "Alexa 488",
  "mt-Keima pH7" = "mt-Keima pH7",
  "mt-Keima pH4" = "mKeima ph4 test",
  "DilC15" = "Alexa 647"
)
pattern_cols <- c("DilC15" = "#DC267F", "CellROX" = "yellowgreen", "mt-Keima pH7" = "#23CC86", "mt-Keima pH4" = "#FE6100", "Other" = "grey70")
```
- for mPaint2DR2 (N2) use the following variables
``` 
file_name <- "mPaint2DR2_N2"
integrate_state <- "unintegrated"
dataset_name <- "mPaint2DR2_N2"
cor_thresh <- 0.95
cor_thresh_range_scree <- seq(from = 0.90, to = 1, by = 0.01)
cor_thresh_range_pca <- seq(from = 0.65, to = 1, by = 0.05)
var_tol <- 1e-12
excl_feats <- c("Nucleus", "Nuclei", "mTagBFP2")
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
patterns <- c(
  "mTagBFP2" = "mTagBFP2",
  "CellROX" = "Alexa 488",
  "mt-Keima pH7" = "mt-Keima pH7",
  "mt-Keima pH4" = "mt-Keima pH4",
  "DilC15" = "Alexa 647"
)
pattern_cols <- c("DilC15" = "#DC267F", "CellROX" = "yellowgreen", "mt-Keima pH7" = "#23CC86", "mt-Keima pH4" = "#FE6100", "Other" = "grey70")
```
---
### `6.` dim red mitopaint data - avg profile (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_param <- 16
res <- 1
perplexity <- 20
max_iter <- 4000
avg_profile <- FALSE
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_param <- 20
res <- 1
perplexity <- 20
max_iter <- 500
avg_profile <- FALSE
```
- for cPaintSpace2 (N1,N2,N3) use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_param <- 20
res <- 1
perplexity <- 20
max_iter <- 500
avg_profile <- FALSE
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_param <- 8
res <- 1
perplexity <- 20
max_iter <- 500
avg_profile <- TRUE
```
- for mPaint2DR2 (N1) use the following variables
```
file_name <- "mPaint2DR2_N1"
redu_state <- "redu"
integrate_state <- "unintegrated"
dims_use <- 1:50
k_param <- 16
res <- 1
perplexity <- 20
max_iter <- 4000
avg_profile <- FALSE
```
- for mPaint2DR2 (N2) use the following variables
``` 
file_name <- "mPaint2DR2_N2"
redu_state <- "redu"
integrate_state <- "unintegrated"
dims_use <- 1:50
k_param <- 16
res <- 1
perplexity <- 20
max_iter <- 4000
avg_profile <- FALSE
```
- for mPaintDR2 (N2_FOV_WELL1) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL1"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_param <- 16
res <- 1
perplexity <- 20
max_iter <- 4000
avg_profile <- FALSE
```
- for mPaintDR2 (N2_FOV_WELL2) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL2"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_param <- 16
res <- 1
perplexity <- 20
max_iter <- 4000
avg_profile <- FALSE
```
- for mPaintDR2 (N2_FOV_WELL3) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL3"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_param <- 16
res <- 1
perplexity <- 20
max_iter <- 4000
avg_profile <- FALSE
```
- for mPaintDR2 (N2_FOV_WELL4) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL4"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_param <- 16
res <- 1
perplexity <- 20
max_iter <- 4000
avg_profile <- FALSE
```
- for mPaintDR2 (N2_FOV_WELL6) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL6"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_param <- 16
res <- 1
perplexity <- 20
max_iter <- 4000
avg_profile <- FALSE
```
- for mPaintDR2 (N2_FOV_WELL11) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL11"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_param <- 16
res <- 1
perplexity <- 20
max_iter <- 4000
avg_profile <- FALSE
```
---
### `6.1` pca- dim red mitopaint vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
pastel_cols <- "viridis"
avg_profile <- FALSE
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
pastel_cols <- "hues"
avg_profile <- FALSE
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
pastel_cols <- "hues"
avg_profile <- FALSE
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
pastel_cols <- "hues"
avg_profile <- TRUE
```
- for mPaint2DR2 (N1) use the following variables
```
file_name <- "mPaint2DR2_N1"
redu_state <- "redu"
integrate_state <- "unintegrated"
pastel_cols <- "viridis"
avg_profile <- FALSE
```
- for mPaint2DR2 (N2) use the following variables
```
file_name <- "mPaint2DR2_N2"
redu_state <- "redu"
integrate_state <- "unintegrated"
pastel_cols <- "viridis"
avg_profile <- FALSE
```
---
### `6.1.2` pca scree- dim red mitopaint vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following file variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
```
- for mPaintSpace2_N1_N2_N3 use the following file variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
```
- for mPaint2DR2 (N1) use the following variables
```
file_name <- "mPaint2DR2_N1"
redu_state <- "redu"
integrate_state <- "unintegrated"
```
- for mPaint2DR2 (N2) use the following variables
```
file_name <- "mPaint2DR2_N1"
redu_state <- "redu"
integrate_state <- "unintegrated"
```
---
### `6.1.3` pca biplot- dim red mitopaint vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following file variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
chan_cols <- c(
  "TMRM" = "#FFB000",
  "CellRox" = "#DC267F",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100"
)
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
chan_cols <- c(
  "TMRM" = "#FFB000",
  "CellRox" = "#DC267F",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100"
)
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
chan_cols <- c(
  "Concanavalin A 488" = "yellowgreen",
  "MitoTracker Deep Red" = "#DC267F",
  "Phalloidin 568 WGA 555" = "#FFB000",
  "SYTO 14" = "#23CC86",
  "Hoechst" = "#7E8CF3FF"
)
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
chan_cols <- c(
  "TMRM" = "#FFB000",
  "CellRox" = "#DC267F",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100"
)
```
- for mPaint2DR2 (N1) use the following variables
```
file_name <- "mPaint2DR2_N1"
redu_state <- "redu"
integrate_state <- "unintegrated"
chan_cols <- c(
  "Alexa 647" = "#DC267F",
  "Alexa 488" = "yellowgreen",
  "mt-Keima pH7" = "#23CC86",
  "mKeima ph4" = "#FE6100"
)
```
- for mPaint2DR2 (N2) use the following variables
```
file_name <- "mPaint2DR2_N2"
redu_state <- "redu"
integrate_state <- "unintegrated"
chan_cols <- c(
  "Alexa 647" = "#DC267F",
  "Alexa 488" = "yellowgreen",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100"
)
```
---
### `6.1.4` pca feature loadings- dim red mitopaint vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
integrate_state <- "integrated"
redu_state <- "redu"
annot_colors <- c(
    CellROX = "#DC267F",
    TMRM = "#FFB000",
    `mt-Keima pH7` = "#23CC86",
    `mt-Keima pH4` = "#FE6100",
    Other = "grey")
feature_patterns <- c(
  CellROX = "cellrox",
  TMRM = "tmrm",
  `mt-Keima pH7` = "mt-keima ph7",
  `mt-Keima pH4` = "mt-keima ph4")
dims_plot <- c("PC_1", "PC_2")
plot_width <- 7
plot_height <- 5
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
redu_state <- "redu"
annot_colors <- c(
    CellROX = "#DC267F",
    TMRM = "#FFB000",
    `mt-Keima pH7` = "#23CC86",
    `mt-Keima pH4` = "#FE6100",
    Other = "grey")
feature_patterns <- c(
  CellROX = "cellrox",
  TMRM = "tmrm",
  `mt-Keima pH7` = "mt-keima ph7",
  `mt-Keima pH4` = "mt-keima ph4")
dims_plot <- c("PC_1", "PC_2")
plot_width <- 7
plot_height <- 5
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
redu_state <- "redu"
annot_colors <- c(
  `Concanavalin A 488` = "yellowgreen",
  `MitoTracker Deep Red` = "#DC267F",
  `Phalloidin 568 WGA 555` = "#FFB000",
  `SYTO 14` = "#23CC86",
  `Hoechst` = "#7E8CF3FF",
  Other = "grey")
feature_patterns <- c(
  `Concanavalin A 488` = "Concanavalin",
  `MitoTracker Deep Red` = "MitoTracker",
  `Phalloidin 568 WGA 555` = "Phalloidin",
  `SYTO 14` = "SYTO",
  `Hoechst` = "Hoechst")
dims_plot <- c("PC_1", "PC_2")
plot_width <- 7
plot_height <- 5
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
integrate_state <- "integrated"
redu_state <- "redu"
annot_colors <- c(
  CellROX = "#DC267F",
  TMRM = "#FFB000",
  `mt-Keima pH7` = "#23CC86",
  `mt-Keima pH4` = "#FE6100",
  Other = "grey")
feature_patterns <- c(
  CellROX = "cellrox",
  TMRM = "tmrm",
  `mt-Keima pH7` = "mt-keima ph7",
  `mt-Keima pH4` = "mt-keima ph4")
dims_plot <- c("PC_1", "PC_2")
plot_width <- 7
plot_height <- 5
```
---
### `6.1.5` pca grid- dim red mitopaint vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
plot_width <- 12
plot_height <- 3
grid_width <- 3
avg_profile <- FALSE
plot_cond <- "all"
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
plot_width <- 12
plot_height <- 10
grid_width <- 6
avg_profile <- FALSE
plot_cond <- "all"
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
plot_width <- 12
plot_height <- 10
grid_width <- 6
avg_profile <- FALSE
plot_cond <- "all"
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
plot_width <- 10
plot_height <- 3
grid_width <- 5
avg_profile <- TRUE
plot_cond <- c("AntimycinA", "CCCP", "Chloroquine", "CytochalasinD", "DMSO",
               "MitoQ", "MLN4924", "Nocodazole", "Oligomycin", "ROT", "SodiumArsenite")
```
--- 
### `6.1.6` pca ctrls- dim red mitopaint vis (mean per well)  
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
avg_profile <- TRUE
pos_ctrls <- c("SodiumArsenite", "ROT", "Oligomycin", "Nocodazole", "MLN4924", 
               "MitoQ", "CytochalasinD", "Chloroquine", "CCCP", "AntimycinA")
plot_width <- 5
plot_height <- 4
grid_plot_width <- 3
grid_width <- 5
grid_height <- 7.5
ctrls_lab <- NULL
```
---
### `6.2` umap- dim red mitopaint vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
sep_legend_width <- 3
sep_legend_height <- 4
avg_profile <- FALSE
plot_width <- 3.7
plot_height <- 3
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
pastel_cols <- scales::hue_pal()(33)
sep_legend_width <- 3
sep_legend_height <- 5
avg_profile <- FALSE
plot_width <- 3.7
plot_height <- 3
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
pastel_cols <- scales::hue_pal()(33)
sep_legend_width <- 3
sep_legend_height <- 5
avg_profile <- FALSE
plot_width <- 3.7
plot_height <- 3
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
pastel_cols <- scales::hue_pal()(1006)
sep_legend_width <- 3
sep_legend_height <- 5
avg_profile <- TRUE
plot_width <- 5
plot_height <- 4
```
---
### `6.2.2` umap grid- dim red mitopaint vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
plot_width <- 12
plot_height <- 3
grid_width <- 3
avg_profile <- FALSE
plot_cond <- "all"
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
plot_width <- 12
plot_height <- 10
grid_width <- 6
avg_profile <- FALSE
plot_cond <- "all"
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
plot_width <- 12
plot_height <- 10
grid_width <- 6
avg_profile <- FALSE
plot_cond <- "all"
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
plot_width <- 10
plot_height <- 3
grid_width <- 5
avg_profile <- TRUE
plot_cond <- c("AntimycinA", "CCCP", "Cloroquine", "CytochalasinD", "DMSO",
               "MitoQ", "MLN4924", "Nocodazole", "Oligomycin", "ROT", "SodiumArsenite")
```
---
### `6.2.3` umap ctrls- dim red mitopaint vis (mean per well)  
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
avg_profile <- TRUE
pos_ctrls <- c("SodiumArsenite", "ROT", "Oligomycin", "Nocodazole", "MLN4924", 
               "MitoQ", "CytochalasinD", "Chloroquine", "CCCP", "AntimycinA")
plot_width <- 5
plot_height <- 4
grid_plot_width <- 3
grid_width <- 5
grid_height <- 7.5
ctrls_lab <- NULL
```
---
### `6.3` abs zscore feature ranking vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
ctrl_cond <- "DMSO_0"
plot_cond <- c("CCCP_30", "ROT_10")
contrast_all <- TRUE
rank <- 10
avg_profile <- FALSE
post_hoc <- "bonferroni"
chan_cols <- c(
  "TMRM" = "#FFB000",
  "CellRox" = "#DC267F",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100"
)
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
ctrl_cond <- "DMSO_0"
plot_cond <- c("Nigericin_3", "Oligomycin_10", "CCCP_20", "Rapamycin_10", "Valinomycin_5",
               "Cyclosporin A_10", "ROT_3", "CQ_20", "BAM15_10", "MitoQ_3", "Nocodazole_10",
               "Cytochalasin D_5")
contrast_all <- FALSE
rank <- 10
avg_profile <- FALSE
post_hoc <- "bonferroni"
chan_cols <- c(
  "TMRM" = "#FFB000",
  "CellRox" = "#DC267F",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100"
)
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
ctrl_cond <- "DMSO_0"
plot_cond <- c("Nigericin_3", "Oligomycin_10", "CCCP_20", "Rapamycin_10", "Valinomycin_5",
               "Cyclosporin A_10", "ROT_3", "CQ_20", "BAM15_10", "MitoQ_3", "Nocodazole_10",
               "Cytochalasin D_5")
contrast_all <- FALSE
rank <- 10
avg_profile <- FALSE
post_hoc <- "bonferroni"
chan_cols <- c(
  `Concanavalin A 488` = "yellowgreen",
  `MitoTracker Deep Red` = "#DC267F",
  `Phalloidin 568 WGA 555` = "#FFB000",
  `SYTO 14` = "#23CC86",
  `Hoechst` = "#7E8CF3FF"
)
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
ctrl_cond <- "DMSO_0"
plot_cond <- c("AntimycinA_0.01", "CCCP_30", "Cloroquine_20", "CytochalasinD_0.5",
               "MitoQ_3", "MLN4924_0.1", "Nocodazole_0.1", "Oligomycin_0.03", "ROT_4", "SodiumArsenite_1")
contrast_all <- FALSE
rank <- 10
avg_profile <- TRUE
post_hoc <- "bonferroni"
chan_cols <- c(
  "TMRM" = "#FFB000",
  "CellRox" = "#DC267F",
  "mt-Keima pH7" = "#23CC86",
  "mt-Keima pH4" = "#FE6100"
)
```
---
### `6.3.2` abs zscore feature ranking vis-NN (mean per well)  
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
``` 
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
ctrl_cond <- "DMSO_0"
ctrl_cond_col <- "Condition"
plot_cond <- c(seq(from = 0, to = 27, by = 1))
plot_cond_col <- "UMAP_NN"
post_hoc <- "bonferroni"
contrast_all <- FALSE
rank <- 10
avg_profile <- TRUE
chan_cols <- c("TMRM" = "#FFB000", "CellRox" = "#DC267F", "mt-Keima pH7" = "#23CC86", "mt-Keima pH4" = "#FE6100")
```
---
### `6.4` nn bar- dim red mitopaint vis (mean per well)  
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
avg_profile <- TRUE
pos_ctrls <- c("SodiumArsenite", "ROT", "Oligomycin", "Nocodazole", "MLN4924",
                "MitoQ", "CytochalasinD", "Chloroquine", "CCCP", "AntimycinA")
```
---
### `6.4.2` nn bar md hits- dim red mitopaint vis (mean per well) 
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
```
---
### `6.5` evaluate k_param- dim red mitopaint vis (mean per well)  
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_values <- c(8, 12, 16, 20, 30, 40)
res <- 1
perplexity <- 20
max_iter <- 500
avg_profile <- FALSE
selected_k <- 16
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_values <- c(8, 12, 16, 20, 30, 40)
res <- 1
perplexity <- 20
max_iter <- 500
avg_profile <- FALSE
selected_k <- 20
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_values <- c(8, 12, 16, 20, 30, 40)
res <- 1
perplexity <- 20
max_iter <- 500
avg_profile <- FALSE
selected_k <- 20
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
redu_state <- "redu"
integrate_state <- "integrated"
dims_use <- 1:50
k_values <- c(8, 12, 16, 20, 30, 40)
res <- 1
perplexity <- 20
max_iter <- 500
avg_profile <- TRUE
selected_k <- 8
```
---
### `7.` mahalanobis distance mitopaint data (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
pastel_cols <- lighten(c("#440154FF", "#238A8DFF"), amount = 0.3)
avg_profile <- FALSE
post_hoc <- "bonferroni"
lmme_batch <- TRUE
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
pastel_cols <- lighten(c("#440154FF", "#238A8DFF"), amount = 0.3)
avg_profile <- FALSE
post_hoc <- "bonferroni"
lmme_batch <- TRUE
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
pastel_cols <- lighten(c("#440154FF", "#238A8DFF"), amount = 0.3)
avg_profile <- FALSE
post_hoc <- "bonferroni"
lmme_batch <- TRUE
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
pastel_cols <- lighten(c("#440154FF", "#238A8DFF"), amount = 0.3)
avg_profile <- TRUE
post_hoc <- "BH"
lmme_batch <- FALSE
```
- for mPaintDR2 (N2_FOV_WELL1) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL1"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
pastel_cols <- lighten(c("#440154FF", "#238A8DFF"), amount = 0.3)
avg_profile <- FALSE
post_hoc <- "bonferroni"
lmme_batch <- TRUE
```
- for mPaintDR2 (N2_FOV_WELL2) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL2"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
pastel_cols <- lighten(c("#440154FF", "#238A8DFF"), amount = 0.3)
avg_profile <- FALSE
post_hoc <- "bonferroni"
lmme_batch <- TRUE
```
- for mPaintDR2 (N2_FOV_WELL3) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL3"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
pastel_cols <- lighten(c("#440154FF", "#238A8DFF"), amount = 0.3)
avg_profile <- FALSE
post_hoc <- "bonferroni"
lmme_batch <- TRUE
```
- for mPaintDR2 (N2_FOV_WELL4) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL4"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
pastel_cols <- lighten(c("#440154FF", "#238A8DFF"), amount = 0.3)
avg_profile <- FALSE
post_hoc <- "bonferroni"
lmme_batch <- TRUE
```
- for mPaintDR2 (N2_FOV_WELL6) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL6"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
pastel_cols <- lighten(c("#440154FF", "#238A8DFF"), amount = 0.3)
avg_profile <- FALSE
post_hoc <- "bonferroni"
lmme_batch <- TRUE
```
- for mPaintDR2 (N2_FOV_WELL11) use the following variables
```
file_name <- "mPaintDR2_N2_FOV_WELL11"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
pastel_cols <- lighten(c("#440154FF", "#238A8DFF"), amount = 0.3)
avg_profile <- FALSE
post_hoc <- "bonferroni"
lmme_batch <- TRUE
```
---
### `7.1` dr- mahalanobis distance classic readouts vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
md_file_name <- "mPaintDR2_N2_N3_N4_mahal_lmme_p_PC10"
classic_file_name <- "mPaintDR2_Classic_N2_N3_N4"
integrate_state <- "integrated"
plot_feats <- c("Intensity Cytoplasm CellRox Mean",
                "Intensity Cytoplasm TMRM Mean",
                "Mitochondria Selected Ratio Width to Length",
                "Number of Selected Spots/ Selected Cell")
y_lab <- c("Cytoplasm ROS Intensity",
           "Cytoplasm MMP Intensity",
           "Mitochondria Width:Length",
           "Mitophagy Spots")
plot_cond <- c("CCCP", "ROT")
pastel_cols <- lighten(c("#238A8DFF", "#FDE725FF"), amount = 0.3)
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
md_file_name <- "mPaintSpace2_N1_N2_N3_mahal_lmme_p_PC10"
classic_file_name <- "mPaintSpace2_N1_N2_N3_Classic"
integrate_state <- "integrated"
plot_feats <- c("Intensity Cytoplasm CellRox Deep Red test Mean",
                "Intensity Cytoplasm TMRM test Mean",
                "mkeima ph7 mitochondria Ratio Width to Length",
                "Number of Mitophagy Spots Selected- per Cell")
y_lab <- c("Cytoplasm ROS Intensity",
           "Cytoplasm MMP Intensity",
           "Mitochondria Width:Length",
           "Mitophagy Spots")
plot_cond <- c("CCCP", "ROT", "Nigericin", "Oligomycin", "Rapamycin", "Valinomycin", "Cyclosporin A", "CQ", "BAM15", "MitoQ", "Nocodazole",  "Cytochalasin D")
pastel_cols <- c(lighten(c("#238A8DFF", "#FDE725FF"), amount = 0.3), scales::hue_pal()(10))
```
---
### `7.2` hits- mahalanobis distance mitopaint vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
grid_width <- 2
plot_width <- 5
plot_height <- 2.5
avg_profile <- FALSE
chi_height <- 5.5
lmme_height <- 5.5
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
grid_width <- 6
plot_width <- 12
plot_height <- 10
avg_profile <- FALSE
chi_height <- 12
lmme_height <- 5.5
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
grid_width <- 6
plot_width <- 12
plot_height <- 10
avg_profile <- FALSE
chi_height <- 12
lmme_height <- 5.5
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
integrate_state <- "integrated"
redu_state <- "redu"
pc_use <- 10
grid_width <- 2
plot_width <- 5
plot_height <- 2.5
avg_profile <- TRUE
chi_height <- 20
lmme_height <- 6
```
---
### `7.3` library meta- merge library and hits metadata (mean per well)
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
meta_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8_mahal_summary_PC10"
library_name <- "SF250909_mPaintFDA_Library"
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8_meta_summary"
```
---
### `8.` similarity heatmap mitopaint vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
integrate_state <- "integrated"
redu_state <- "redu"
compound_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
batch_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
annot_feats_disc <- c("Compound", "Batch")
annot_feats_cont <- c("Concentration")
col_scale <- c("blue", "white", "red")
agg_well <- TRUE
plot_width <- 7.4
plot_height <- 6
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
redu_state <- "redu"
annot_feats_disc <- c("Compound", "Batch")
compound_cols <- c(lighten("#440154FF", amount = 0.3), scales::hue_pal()(32))
batch_cols <- lighten(c(viridis(6)), amount = 0.3)
annot_feats_cont <- c("Concentration")
col_scale <- c("blue", "white", "red")
agg_well <- TRUE
plot_width <- 12
plot_height <- 9
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
redu_state <- "redu"
annot_feats_disc <- c("Compound", "Batch")
compound_cols <- c(lighten("#440154FF", amount = 0.3), scales::hue_pal()(32))
batch_cols <- lighten(c(viridis(6)), amount = 0.3)
annot_feats_cont <- c("Concentration")
col_scale <- c("blue", "white", "red")
agg_well <- TRUE
plot_width <- 12
plot_height <- 9
```
---
### `8.1` profile heatmap mitopaint vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name <- "mPaintDR2_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
plot_cond <- c("DMSO_0", "CCCP_30", "ROT_10")
plot_ann_meta <- c("Compound", "Batch")
plot_ann_cols <- list(
  Compound = c(
    "DMSO" = pastel_cols[1],
    "CCCP" = pastel_cols[2],
    "ROT"  = pastel_cols[3]
  ),
  Batch = c(
    "N1" = pastel_cols[1],
    "N2" = pastel_cols[2],
    "N3" = pastel_cols[3]
  )
)
plot_height <- 3
plot_width <- 2.6
visible_legend <- FALSE
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "mPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
plot_cond <- c("DMSO_0", "CCCP_20", "ROT_3", "Nigericin_3", "Oligomycin_10",
               "Rapamycin_10", "Valinomycin_5", "Cyclosporin A_10", "CQ_10",
               "BAM15_10", "MitoQ_3", "Nocodazole_10", "Cytochalasin D_5")
plot_ann_meta <- c("Compound", "Batch")
plot_ann_cols <- list(
  Compound = c(
    "DMSO" = lighten("#440154FF", amount = 0.3),
    "CCCP" = lighten("#238A8DFF", amount = 0.3),
    "ROT"  = lighten("#FDE725FF", amount = 0.3),
    "Nigericin" = scales::hue_pal()(10)[1],
    "Oligomycin" = scales::hue_pal()(10)[2],
    "Rapamycin" = scales::hue_pal()(10)[3],
    "Valinomycin"  = scales::hue_pal()(10)[4],
    "Cyclosporin A" = scales::hue_pal()(10)[5],
    "CQ" = scales::hue_pal()(10)[6], 
    "BAM15" = scales::hue_pal()(10)[7],  
    "MitoQ" = scales::hue_pal()(10)[8],   
    "Nocodazole" = scales::hue_pal()(10)[9],  
    "Cytochalasin D" = scales::hue_pal()(10)[10]
  ),
  Batch = c(
    "N1A" = lighten(viridis(6), amount = 0.3)[1],
    "N1B" = lighten(viridis(6), amount = 0.3)[2],
    "N2A" = lighten(viridis(6), amount = 0.3)[3],
    "N2B" = lighten(viridis(6), amount = 0.3)[4],
    "N3A" = lighten(viridis(6), amount = 0.3)[5],
    "N3B" = lighten(viridis(6), amount = 0.3)[6]
  )
)
plot_height <- 4.5
plot_width <- 8
visible_legend <- TRUE
```
- for cPaintSpace2_N1_N2_N3 use the following variables
```
file_name <- "cPaintSpace2_N1_N2_N3"
redu_state <- "redu"
integrate_state <- "integrated"
plot_cond <- c("DMSO_0", "CCCP_20", "ROT_3", "Nigericin_3", "Oligomycin_10",
               "Rapamycin_10", "Valinomycin_5", "Cyclosporin A_10", "CQ_10",
               "BAM15_10", "MitoQ_3", "Nocodazole_10", "Cytochalasin D_5")
plot_ann_meta <- c("Compound", "Batch")
plot_ann_cols <- list(
  Compound = c(
    "DMSO" = lighten("#440154FF", amount = 0.3),
    "CCCP" = lighten("#238A8DFF", amount = 0.3),
    "ROT"  = lighten("#FDE725FF", amount = 0.3),
    "Nigericin" = scales::hue_pal()(10)[1],
    "Oligomycin" = scales::hue_pal()(10)[2],
    "Rapamycin" = scales::hue_pal()(10)[3],
    "Valinomycin"  = scales::hue_pal()(10)[4],
    "Cyclosporin A" = scales::hue_pal()(10)[5],
    "CQ" = scales::hue_pal()(10)[6], 
    "BAM15" = scales::hue_pal()(10)[7],  
    "MitoQ" = scales::hue_pal()(10)[8],   
    "Nocodazole" = scales::hue_pal()(10)[9],  
    "Cytochalasin D" = scales::hue_pal()(10)[10]
  ),
  Batch = c(
    "N1A" = lighten(viridis(6), amount = 0.3)[1],
    "N1B" = lighten(viridis(6), amount = 0.3)[2],
    "N2A" = lighten(viridis(6), amount = 0.3)[3],
    "N2B" = lighten(viridis(6), amount = 0.3)[4],
    "N3A" = lighten(viridis(6), amount = 0.3)[5],
    "N3B" = lighten(viridis(6), amount = 0.3)[6]
  )
)
plot_height <- 4.5
plot_width <- 8
visible_legend <- TRUE
```
---
### `8.2` similarity heatmap mitopaint vis - NN (mean per well) 
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
integrate_state <- "integrated"
redu_state <- "redu"
annot_feats_disc <- c("PCA_NN", "UMAP_NN", "Batch", "Compound_ID")
pca_nn_cols <- scales::hue_pal()(11)
umap_nn_cols <- scales::hue_pal()(18)
batch_cols <- lighten(c(viridis(8)), amount = 0.3)
comp_id_cols <- c(Library = "lightgrey", setNames(scales::hue_pal()(10),pos_ctrls))
col_scale <- c("blue", "white", "red")
plot_width <- 20
plot_height <- 15
avg_profile <- TRUE
incl_dmso <- FALSE
pos_ctrls <- c("SodiumArsenite", "ROT", "Oligomycin", "Nocodazole", "MLN4924",
               "MitoQ", "CytochalasinD", "Chloroquine", "CCCP", "AntimycinA")
```
---
### `9.` classic readouts mitopaint data (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF240627_mPaintDR2_N2_Classic",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9"),
    batch_name = "N1"
  ),
  N2 = list(
    file_name = "SF240704_mPaintDR2_N3_Classic",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9"),
    batch_name = "N2"
  ),
  N3 = list(
    file_name = "SF240711_mPaintDR2_N4_Classic",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9"),
    batch_name = "N3"
  )
)
nuc_count <- "Non-border cells Selected - Number of Objects"
meta_cols <- c("Row",
              "Column",
              "Compound",	
              "Concentration")
file_name <- "mPaintDR2_Classic_N2_N3_N4"
plot_cond <- c("DMSO_0", "CCCP_30", "ROT_10")
plot_lab <- c("DMSO", "CCCP", "ROT")
plot_feats <- c("Intensity Cytoplasm CellRox Mean",
                "Intensity Cytoplasm TMRM Mean",
                "Mitochondria Selected Ratio Width to Length",
                "Number of Selected Spots/ Selected Cell")
y_lab <- c("Cytoplasm ROS Intensity (a.u.)",
           "Cytoplasm MMP Intensity (a.u.)",
           "Mitochondria Width:Length (a.u.)",
           "Mitophagy Spots (a.u.)")
x_lab <- "Compound"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
point_size <- 3
size_annot <- 6
size_axis <- 12
plot_width <- 3
plot_height <- 4
min_nuc <- 100
```
- for mPaintSpace2_N1_N2_N3 use the following variables
```
batches_info <- list(
  N1A = list(
    file_name = "SF260604_mPaintSpace2_N1A_Classic",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9"),
    batch_name = "N1A"
  ),
  N1B = list(
    file_name = "SF260604_mPaintSpace2_N1B_Classic",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9"),
    batch_name = "N1B"
  ),
  N2A = list(
    file_name = "SF260604_mPaintSpace2_N2A_Classic",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9"),
    batch_name = "N2A"
  ),
  N2B = list(
    file_name = "SF260604_mPaintSpace2_N2B_Classic",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9"),
    batch_name = "N2B"
  ),
  N3A = list(
    file_name = "SF260701_mPaintSpace2_N3A_Classic",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9"),
    batch_name = "N3A"
  ),
  N3B = list(
    file_name = "SF260701_mPaintSpace2_N3B_Classic",
    dmso_wells = c("2_2","3_9","4_2","5_9","6_2",
                   "7_9","8_2","9_9","10_2","11_9",
                   "12_2","13_9","14_2","15_9",
                   "16_2","17_9","18_2","19_9",
                   "20_2","21_9","22_2","23_9"),
    batch_name = "N3B"
  )
)
nuc_count <- "Non-border cells Selected - Number of Objects"
meta_cols <- c("Row",
              "Column",
              "Compound",	
              "Concentration")
file_name <- "mPaintSpace2_N1_N2_N3_Classic"
plot_cond <- c("DMSO_0", "CCCP_20", "ROT_3", "Nigericin_3", "Oligomycin_10",
               "Rapamycin_10", "Valinomycin_5", "Cyclosporin A_10", "CQ_10",
               "BAM15_10", "MitoQ_3", "Nocodazole_10", "Cytochalasin D_5")
plot_lab <- c("DMSO", "CCCP", "ROT", "NIG", "OLI", "RAP", "VAL", "CYC", "CQ",
              "BAM15", "MITOQ", "NOC", "CYT")
plot_feats <- c("Intensity Cytoplasm CellRox Deep Red test Mean",
                "Intensity Cytoplasm TMRM test Mean",
                "mkeima ph7 mitochondria Ratio Width to Length",
                "Number of Mitophagy Spots Selected- per Cell")
y_lab <- c("Cytoplasm ROS Intensity (a.u.)",
           "Cytoplasm MMP Intensity (a.u.)",
           "Mitochondria Width:Length (a.u.)",
           "Mitophagy Spots (a.u.)")
x_lab <- "Compound"
pastel_cols <- c(lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3), scales::hue_pal()(10))
point_size <- 3
size_annot <- 6
size_axis <- 12
plot_width <- 9
plot_height <- 3
min_nuc <- 100
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF250813_mPaintFDA_1_Classic",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9"),
    batch_name = "N1"
  ),
  N2 = list(
    file_name = "SF250813_mPaintFDA_2_Classic",
    dmso_wells = c("2_8","4_8","6_8","8_8","10_8","12_8",
                   "14_8","16_8","18_8","20_8","22_8",
                   "3_15","5_15","7_15","9_15","11_15",
                   "13_15","15_15","17_15","19_15","21_15","23_15"),
    batch_name = "N2"
  ),
  N3 = list(
    file_name = "SF250813_mPaintFDA_3_Classic",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9"),
    batch_name = "N3"
  ),
  N4 = list(
    file_name = "SF250813_mPaintFDA_4_Classic",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9"),
    batch_name = "N4"
  ),
  N5 = list(
    file_name = "SF250813_mPaintFDA_5_Classic",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9"),
    batch_name = "N5"
  ),
  N6 = list(
    file_name = "SF250813_mPaintFDA_6_Classic",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9"),
    batch_name = "N6"
  ),
  N7 = list(
    file_name = "SF250813_mPaintFDA_7_Classic",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9"),
    batch_name = "N7"
  ),
  N8 = list(
    file_name = "SF250813_mPaintFDA_8_Classic",
    dmso_wells = c("2_2","4_2","6_2","8_2","10_2","12_2",
                   "14_2","16_2","18_2","20_2","22_2",
                   "3_9","5_9","7_9","9_9","11_9","13_9",
                   "15_9","17_9","19_9","21_9","23_9"),
    batch_name = "N8"
  )
)
nuc_count <- "Non-border cells Selected - Number of Objects"
meta_cols <- c("Row",
              "Column",
              "Compound",	
              "Concentration")

file_name <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8_Classic"

plot_cond <- c("DMSO_0","CCCP_30","ROT_4","AntimycinA_0.01","Oligomycin_0.03",
               "MitoQ_3","Nocodazole_0.1","SodiumArsenite_1","CytochalasinD_0.5",
               "Chloroquine_20","MLN4924_0.1")
plot_lab <- c("DMSO", "CCCP", "ROT", "ANTA","OLI","MITOQ","NOC","SA","CYTD",
              "CQ","MLN")
plot_feats <- c("Intensity Cytoplasm CellRox Deep Red test Mean",
                "Intensity Cytoplasm TMRM test Mean",
                "mkeima ph7 mitochondria Ratio Width to Length",
                "Number of Mitophagy Spots Selected- per Cell")
y_lab <- c("Cytoplasm ROS Intensity (a.u.)",
           "Cytoplasm MMP Intensity (a.u.)",
           "Mitochondria Width:Length (a.u.)",
           "Mitophagy Spots (a.u.)")
x_lab <- "Compound"
pastel_cols <- c(lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3), scales::hue_pal()(8))
point_size <- 3
size_annot <- 6
size_axis <- 12
plot_width <- 9
plot_height <- 3
min_nuc <- 100
```
- for mPaint2DR2 (N1) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF261028_mPaint2DR2_N1_Classic",
    dmso_wells = c(
      "2_9","2_2","3_2","3_9","4_9","5_2","5_9","6_9","6_2","7_2","7_9","8_9",
      "8_2","9_2","9_9","10_9","10_2","11_2","11_9","12_9","12_2","13_2","13_9",
      "14_9","14_2","15_2","15_9","16_9","16_2","17_2","17_9","18_9","18_2",
      "19_2","19_9","20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9"
    ),
    batch_name = "N1"
  )
)
nuc_count <- "Percentage Cells Selected"
meta_cols <- c("Row",
               "Column",
               "Compound",	
               "Concentration")
file_name <- "mPaint2DR2_Classic_N1"
plot_cond <- c("DMSO_0", "CCCP_30", "ROT_10")
plot_lab <- c("DMSO", "CCCP", "ROT")
plot_feats <- c("Intensity Cytoplasm CellROX 488 Calculated Mean",
                "Intensity Cytoplasm DilC15 647 Mean",
                "mt-Keima pH7 Region Ratio Width to Length- Mean per Cell",
                "Number of Mitophagy Spots Selected- per Cell")
y_lab <- c("Cytoplasm ROS Intensity (a.u.)",
           "Cytoplasm MMP Intensity (a.u.)",
           "Mitochondria Width:Length (a.u.)",
           "Mitophagy Spots (a.u.)")
x_lab <- "Compound"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
point_size <- 3
size_annot <- 6
size_axis <- 12
plot_width <- 3
plot_height <- 3.5
min_nuc <- 50
```
- for mPaint2DR2 (N2) use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF261109_mPaint2DR2_N2_Classic",
    dmso_wells = c(
      "2_15","2_8","3_8","3_15","4_15","4_8","5_8","5_15","6_8","7_8","7_15",
      "8_15","8_8","9_8","9_15","10_15","10_8","11_8","11_15","12_15","12_8",
      "13_8","13_15","14_15","14_8","15_8","15_15","16_15","16_8","17_8",
      "17_15","18_15","18_8","19_8","19_15","20_15","20_8","21_8","22_15",
      "22_8","23_8","23_15"
    ),
    batch_name = "N2"
  )
)
nuc_count <- "Percentage Cells Selected"
meta_cols <- c("Row",
               "Column",
               "Compound",	
               "Concentration")
file_name <- "mPaint2DR2_Classic_N2"
plot_cond <- c("DMSO_0", "CCCP_30", "ROT_10")
plot_lab <- c("DMSO", "CCCP", "ROT")
plot_feats <- c("Intensity Cytoplasm CellROX 488 Calculated Mean",
                "Intensity Cytoplasm DilC15 647 Mean",
                "mt-Keima pH7 Region Ratio Width to Length- Mean per Cell",
                "Number of Mitophagy Spots Selected- per Cell")
y_lab <- c("Cytoplasm ROS Intensity (a.u.)",
           "Cytoplasm MMP Intensity (a.u.)",
           "Mitochondria Width:Length (a.u.)",
           "Mitophagy Spots (a.u.)")
x_lab <- "Compound"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF", "#FDE725FF"), amount = 0.3)
point_size <- 3
size_annot <- 6
size_axis <- 12
plot_width <- 3
plot_height <- 3.5
min_nuc <- 50
```
---
### `9.1` classic readouts pca vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name_paint <- "mPaintDR2_N2_N3_N4"
file_name_classic <- "mPaintDR2_Classic_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
plot_feats <- c("Intensity Cytoplasm TMRM Mean",
                "Intensity Cytoplasm CellRox Mean",
                "Number of Selected Spots/ Selected Cell",
                "Mitochondria Selected Ratio Width to Length")
avg_profile <- FALSE
```
- for mPaintSpace2_N1_N2_N3 use the following variables                
```
file_name_paint <- "mPaintSpace2_N1_N2_N3"
file_name_classic <- "mPaintSpace2_N1_N2_N3_Classic"
redu_state <- "redu"
integrate_state <- "integrated"
plot_feats <- c("Intensity Cytoplasm TMRM test Mean",
                "Intensity Cytoplasm CellRox Deep Red test Mean",
                "Number of Mitophagy Spots Selected- per Cell",
                "mkeima ph7 mitochondria Ratio Width to Length")
avg_profile <- FALSE
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
```
file_name_paint <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8"
file_name_classic <- "mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8_Classic"
redu_state <- "redu"
integrate_state <- "integrated"
plot_feats <- c("Intensity Cytoplasm TMRM test Mean",
                "Intensity Cytoplasm CellRox Deep Red test Mean",
                "Number of Mitophagy Spots Selected- per Cell",
                "mkeima ph7 mitochondria Ratio Width to Length")
avg_profile <- TRUE
```
---
### `9.1.2` classic readouts pca pearson corr heatmap vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
classic_file_name <- "mPaintDR2_Classic_N2_N3_N4"
file_name <- "mPaintDR2_N2_N3_N4"
integrate_state <- "integrated"
redu_state <- "redu"
meta_cols <- c("Row", "Column", "Compound", "Concentration", "Well", "Batch", "Condition")
feature_patterns <- c(
  MMP = "tmrm",
  ROS = "cellrox",
  Morph = "mitochondria",
  Spots = "spots|mkeima")
annot_colors <- list(
  Feature = c(
    ROS = "#DC267F",
    MMP = "#FFB000",
    Morph = "#23CC86",
    Spots = "#FE6100",
    Other = "grey"))
col_scale <- c("blue", "white", "red")
dims_plot <- c("PC_1", "PC_2")
avg_profile <- FALSE
```
- for mPaintSpace2_N1_N2_N3 use the following variables    
```
classic_file_name <- "mPaintSpace2_N1_N2_N3_Classic"
file_name <- "mPaintSpace2_N1_N2_N3"
integrate_state <- "integrated"
redu_state <- "redu"
meta_cols <- c("Row", "Column", "Compound", "Concentration", "Well", "Batch", "Condition")
feature_patterns <- c(
  MMP = "tmrm",
  ROS = "cellrox",
  Morph = "mitochondria",
  Spots = "spots|mt-keima|ph4/ph7|spot")
annot_colors <- list(
  Feature = c(
    ROS = "#DC267F",
    MMP = "#FFB000",
    Morph = "#23CC86",
    Spots = "#FE6100",
    Other = "grey"))
col_scale <- c("blue", "white", "red")
dims_plot <- c("PC_1", "PC_2")
avg_profile <- FALSE
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
---
### `9.2` channel corrected spot count mitopaint data (mean per well) 
- for mPaintDR2_N2 use the following variables
```
batches_info <- list(
  N1 = list(
    file_name = "SF240627_mPaintDR2_N2_SpotComparison",
    dmso_wells = c("2_9","2_2","3_2","3_9","4_9","4_2","5_2","5_9","6_9","6_2",
                   "7_2","7_9","8_9","8_2","9_2","9_9","10_9","10_2","11_2","11_9",
                   "12_9","12_2","13_2","13_9","14_9","14_2","15_2","15_9",
                   "16_9","16_2","17_2","17_9","18_9","18_2","19_2","19_9",
                   "20_9","20_2","21_2","21_9","22_9","22_2","23_2","23_9"),
    batch_name = "N1"
  )
)
nuc_count = "Non-border cells Selected - Number of Objects"
meta_cols = c("Row",
              "Column",
              "Compound",	
              "Concentration")
file_name <- "mPaintDR2_SpotComparison"
plot_cond <- c("DMSO_0", "CCCP_30")
plot_lab <- c("DMSO", "CCCP")
plot_feats <- c("Number of Selected Spots/ Selected Cell",
                "Number of Raw pH4 Spots/ Selected Cell"
                )
y_lab <- c("Selected Spots/ Cell",
           "Raw pH4 Spots/ Cell"
           )
x_lab <- "Compound"
pastel_cols <- lighten(c("#440154FF", "#238A8DFF"), amount = 0.3)
point_size <- 3
size_axis <- 10
```
---
### `9.3` classic readouts umap vis (mean per well) 
- for mPaintDR2_N2_N3_N4 use the following variables
```
file_name_paint <- "mPaintDR2_N2_N3_N4"
file_name_classic <- "mPaintDR2_Classic_N2_N3_N4"
redu_state <- "redu"
integrate_state <- "integrated"
plot_feats <- c("Intensity Cytoplasm TMRM Mean",
                "Intensity Cytoplasm CellRox Mean",
                "Number of Selected Spots/ Selected Cell",
                "Mitochondria Selected Ratio Width to Length")
avg_profile <- FALSE
```
- for mPaintSpace2_N1_N2_N3 use the following variables   
```
file_name_paint <- "mPaintSpace2_N1_N2_N3"
file_name_classic <- "mPaintSpace2_N1_N2_N3_Classic"
redu_state <- "redu"
integrate_state <- "integrated"
plot_feats <- c("Intensity Cytoplasm TMRM test Mean",
                "Intensity Cytoplasm CellRox Deep Red test Mean",
                "Number of Mitophagy Spots Selected- per Cell",
                "mkeima ph7 mitochondria Ratio Width to Length")
avg_profile <- FALSE
```
- for mPaintFDA_N1_N2_N3_N4_N5_N6_N7_N8 use the following variables
