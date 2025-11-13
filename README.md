# m6APrediction

## Overview

`m6APrediction` is an R package for predicting N6-methyladenosine (m6A) methylation sites in RNA sequences using a machine learning approach. The package utilizes a pre-trained random forest model that integrates multiple genomic and sequence features to accurately identify potential m6A modification sites.

m6A is the most prevalent internal modification in eukaryotic mRNA and plays crucial roles in RNA metabolism, including RNA stability, splicing, translation, and localization. This tool provides researchers with a fast and reliable method to predict m6A sites, facilitating studies in epitranscriptomics and RNA biology.

## Features

- **Single sequence prediction**: Predict m6A status for individual RNA sequences
- **Batch prediction**: Process multiple sequences simultaneously for high-throughput analysis
- **Feature encoding**: Automatic conversion of DNA 5-mer sequences into model-ready format
- **Flexible thresholding**: Customizable probability threshold for classification
- **Comprehensive input**: Incorporates multiple features including GC content, RNA type, RNA region, exon length, distance to junction, and evolutionary conservation

## Installation

You can install the development version of `m6APrediction` from GitHub using either `devtools` or `remotes`:

### Using devtools
```r
# Install devtools if you haven't already
install.packages("devtools")

# Install m6APrediction from GitHub
devtools::install_github("wenqian0506/m6APrediction")
```

### Using remotes
```r
# Install remotes if you haven't already
install.packages("remotes")

# Install m6APrediction from GitHub
remotes::install_github("wenqian0506/m6APrediction")
```

## Usage

### Load the package and model

```r
library(m6APrediction)

# Load the pre-trained random forest model
model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
```

### Example 1: Single Sequence Prediction

Use `prediction_single()` to predict m6A methylation status for a single RNA sequence:

```r
# Define input features for a single sequence
result <- prediction_single(
  ml_fit = model,
  gc_content = 0.45,
  RNA_type = "mRNA",
  RNA_region = "CDS",
  exon_length = 1200,
  distance_to_junction = 50,
  evolutionary_conservation = 0.9,
  DNA_5mer = "ATGCG",
  positive_threshold = 0.5
)

# View prediction results
print(result)
#  predicted_m6A_prob predicted_m6A_status 
#              0.7234             "Positive"
```

### Example 2: Multiple Sequences Prediction

Use `prediction_multiple()` for batch prediction of multiple RNA sequences:

```r
# Load example input data
test_data <- read.csv(system.file("extdata", "m6A_input_example.csv", 
                                  package = "m6APrediction"))

# Perform batch prediction
predictions <- prediction_multiple(
  ml_fit = model,
  feature_df = test_data,
  positive_threshold = 0.5
)

# View the first few predictions
head(predictions)
#   gc_content RNA_type RNA_region exon_length distance_to_junction ... predicted_m6A_prob predicted_m6A_status
# 1       0.45     mRNA        CDS        1200                   50 ...              0.723             Positive
# 2       0.38  lincRNA      3'UTR         800                   30 ...              0.412             Negative
# ...
```

### Input Features Description

The prediction functions require the following input features:

| Feature | Type | Description | Example Values |
|---------|------|-------------|----------------|
| `gc_content` | Numeric | GC content of the sequence | 0.45 (45%) |
| `RNA_type` | Factor | Type of RNA | "mRNA", "lincRNA", "lncRNA", "pseudogene" |
| `RNA_region` | Factor | Region of RNA | "CDS", "intron", "3'UTR", "5'UTR" |
| `exon_length` | Numeric | Length of the exon | 1200 |
| `distance_to_junction` | Numeric | Distance to exon junction | 50 |
| `evolutionary_conservation` | Numeric | Conservation score | 0.9 (highly conserved) |
| `DNA_5mer` | Character | 5-nucleotide DNA sequence | "ATGCG" |
| `positive_threshold` | Numeric | Probability threshold for classification | 0.5 (default) |

## Model Performance

The random forest model demonstrates strong predictive performance for m6A site identification:

### ROC Curve
<!-- ![ROC Curve](figures/ROC.png) -->


### Precision-Recall Curve
<!-- ![PRC Curve](figures/PRC.png) -->


These performance metrics validate the reliability of the model for m6A methylation site prediction in diverse RNA contexts.

## Output

Both prediction functions return results with the following columns:

- **predicted_m6A_prob**: Probability score (0-1) indicating the likelihood of m6A methylation
- **predicted_m6A_status**: Binary classification ("Positive" or "Negative") based on the threshold

Higher probability scores indicate greater confidence in m6A methylation prediction.

## Citation

If you use `m6APrediction` in your research, please cite:

```
Wenqian
```

## License

This package is released under the MIT License.

## Contact

For questions, bug reports, or feature requests, please open an issue on the [GitHub repository](https://github.com/wenqian0506/m6APrediction).

## Acknowledgments

This package was developed as part of the BIO215 course project. Special thanks to the instructors and contributors who supported this work.
