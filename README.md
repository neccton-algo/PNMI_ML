# PNMI_ML, Plankton Diversity Analysis Pipeline
WP9 study case on the Parc Naturel Marin d'Iroise

This pipeline computes diversity metrics for plankton communities and explores their relationships with environmental variables from CMEMS. The analysis progresses from basic diversity index calculations through correlation analysis to advanced machine learning models (XGBoost and Boosted Regression Trees) for predicting diversity patterns based on oceanographic conditions.

## Data source

**PNMI Plankton Data**<br/>
Long-term monitoring dataset (2010–2023) from the Parc Naturel Marin d'Iroise, including:<br/>
• Zooplankton abundance and morphological characteristics (UVP5 imaging data, ~650 samples with >655,000 individual organism images)<br/>
• Phytoplankton abundance at species and genus levels (~785 samples)<br/>
• Environmental variables: temperature, salinity, and other water column properties<br/>
The data can be found [here](https://www.seanoe.org/data/00943/105465/) and should be renamed after downloading according to their name on the website. It was presented in this [data paper](https://essd.copernicus.org/preprints/essd-2025-207/).

**CMEMS Data**: Copernicus Marine Environmental Monitoring Service oceanographic variables (reanalysis/analysis products):<br/>
• [Physical](https://data.marine.copernicus.eu/product/IBI_MULTIYEAR_PHY_005_002/services): surface temperature, surface salinity, mixed layer thickness<br/>
• [Chemical](https://data.marine.copernicus.eu/product/IBI_MULTIYEAR_BGC_005_003/description): nutrients (PO₄, Si, NO₃, NH₄), dissolved oxygen (O₂), dissolved inorganic carbon (DIC), pH<br/>
• [Biological](https://data.marine.copernicus.eu/product/IBI_MULTIYEAR_BGC_005_003/description): chlorophyll, phytoplankton biomass, zooplankton biomass, net primary productivity<br/>

## Validation metrics

### Machine Learning Model Validation:
Regression Metrics (for diversity/biomass prediction):<br/>
• Mean Absolute Error (MAE)<br/>
• Root Mean Square Error (RMSE)<br/>
• R² coefficient of determination<br/>
• Cross-validation (5-fold CV)<br/>


### Classification Metrics (if applicable):

• Precision, recall, F1-score<br/>
• Area Under the Receiver Operating Characteristic Curve (AUC-ROC)<br/>

## Dependencies

### Core data manipulation & visualization
tidyverse (2.0.0)         # ggplot2, dplyr, tidyr, ggplot2<br/>
lubridate (1.9.4)          # Date handling<br/>
reshape2 (1.4.4)           # Data reshaping<br/>
patchwork (1.2.0)          # Combining plots<br/>
ggpubr (0.6.0)             # Publication-ready plots<br/>
RColorBrewer (1.1.3)       # Color palettes<br/>
data.table (1.17.0)       # Fast file reading<br/>

### Statistical & diversity analysis
vegan (2.6.6.1)              # Diversity indices & multivariate statistics<br/>
caret (7.0.1)             # Machine learning framework<br/>
MLmetrics (1.1.3)          # Model performance metrics<br/>

### Visualization
corrplot (0.92)            # Correlation matrix visualization<br/>

### Machine learning
randomForest (4.7.1.2)     # Random forest models<br/>
xgboost (1.7.9.1)            # Gradient boosting<br/>

## File organization

• 0_setup.R<br/>
Common settings, packages, and utility functions used across all scripts.<br/>

• 8_Diversity_indices-1_1_Computation_zooplankton.R<br/>
Compute diversity indices for zooplankton communities and analyze temporal patterns.<br/>

• 8_Diversity_indices-1_2_Computation_phytoplankton.R<br/>
Compute diversity indices for phytoplankton at multiple taxonomic levels and depths.<br/>

• 8_Diversity_indices-2_1_Correlation_Plankton_PNMI_VS_CMEMS.R<br/>
Explore correlations between plankton diversity and CMEMS oceanographic variables.<br/>

• 8_Diversity_indices-2_2_BRT_Plankton_PNMI_VS_CMEMS.R<br/>
Predictive modeling of plankton diversity using machine learning (XGBoost and Boosted Regression Trees).<br/>

