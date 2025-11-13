#' @title Encode DNA sequences into feature matrix
#' @description Convert DNA 5-mer sequences into a numeric feature matrix
#' that can be used as input for machine learning models.
#'
#' @param dna_strings A character vector containing one or more DNA sequences (e.g., "ATCGA").
#'
#' @return A data frame where each column represents a nucleotide position (A, T, C, G factors).
#'
#' @examples
#' dna_encoding(c("ATCGA", "TTGCA"))
#'
#' @export
dna_encoding <- function(dna_strings){
  nn <- nchar( dna_strings[1] )
  seq_m <- matrix( unlist( strsplit(dna_strings, "") ), ncol = nn, byrow = TRUE)
  colnames(seq_m) <- paste0("nt_pos", 1:nn)
  seq_df <- as.data.frame(seq_m)
  seq_df[] <- lapply(seq_df, factor, levels = c("A", "T", "C", "G"))
  return(seq_df)
}


#' @title Predict m6A site for a single RNA sequence
#' @description Use a pre-trained random forest model to predict whether a single RNA
#' sequence is methylated (m6A site).
#'
#' @param ml_fit A fitted random forest model object (e.g., loaded from rf_fit.rds).
#' @param gc_content GC content of the sequence (numeric).
#' @param RNA_type The RNA type ("mRNA", "lincRNA", "lncRNA", or "pseudogene").
#' @param RNA_region The RNA region ("CDS", "intron", "3'UTR", or "5'UTR").
#' @param exon_length Numeric value representing exon length.
#' @param distance_to_junction Numeric value representing distance to exon junction.
#' @param evolutionary_conservation Numeric score for conservation.
#' @param DNA_5mer Character string representing a 5-mer DNA sequence (e.g., "ATCGA").
#' @param positive_threshold Probability threshold for classification (default = 0.5).
#'
#' @return A named numeric vector containing:
#' \itemize{
#'   \item predicted_m6A_prob: probability of being methylated.
#'   \item predicted_m6A_status: "Positive" or "Negative".
#' }
#'
#' @examples
#' model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' result <- prediction_single(model, 0.45, "mRNA", "CDS", 1200, 50, 0.9, "ATGCG")
#' print(result)
#'
#' @export
prediction_single <- function(ml_fit, gc_content, RNA_type, RNA_region,
                              exon_length, distance_to_junction, evolutionary_conservation,
                              DNA_5mer, positive_threshold = 0.5){
  RNA_type <- factor(RNA_type, levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene"))
  RNA_region <- factor(RNA_region, levels = c("CDS", "intron", "3'UTR", "5'UTR"))

  single_df <- data.frame(
    gc_content = gc_content,
    RNA_type = RNA_type,
    RNA_region = RNA_region,
    exon_length = exon_length,
    distance_to_junction = distance_to_junction,
    evolutionary_conservation = evolutionary_conservation,
    DNA_5mer = DNA_5mer
  )

  result_df <- prediction_multiple(ml_fit, single_df, positive_threshold)

  returned_vector <- c(
    predicted_m6A_prob = result_df$predicted_m6A_prob[1],
    predicted_m6A_status = result_df$predicted_m6A_status[1]
  )
  return(returned_vector)
}



#' @title Predict m6A sites for multiple RNA sequences
#' @description Perform m6A methylation prediction on a batch of RNA sequences
#' using a pre-trained random forest model.
#'
#' @param ml_fit A fitted random forest model object (e.g., loaded from rf_fit.rds).
#' @param feature_df A data frame containing the input features for prediction.
#' Must include the following columns:
#' "gc_content", "RNA_type", "RNA_region", "exon_length",
#' "distance_to_junction", "evolutionary_conservation", and "DNA_5mer".
#' @param positive_threshold A numeric value (default = 0.5) used to classify
#' predicted probabilities into "Positive" or "Negative".
#'
#' @return A data frame containing the original features, plus two additional columns:
#' \itemize{
#'   \item predicted_m6A_prob: numeric probability values.
#'   \item predicted_m6A_status: "Positive" or "Negative" classification.
#' }
#'
#' @examples
#' model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' test <- read.csv(system.file("extdata", "m6A_input_example.csv", package = "m6APrediction"))
#' head(prediction_multiple(model, test))
#'
#' @import randomForest
#' @importFrom stats predict
#' @export
prediction_multiple <- function(ml_fit, feature_df, positive_threshold = 0.5){
  stopifnot(all(c("gc_content", "RNA_type", "RNA_region", "exon_length",
                  "distance_to_junction", "evolutionary_conservation", "DNA_5mer") %in%
                  colnames(feature_df)))

  feature_df <- cbind(feature_df, dna_encoding(feature_df$DNA_5mer))

  feature_df$RNA_type <- factor(feature_df$RNA_type,
                                levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene"))
  feature_df$RNA_region <- factor(feature_df$RNA_region,
                                  levels = c("CDS", "intron", "3'UTR", "5'UTR"))

  pred_prob <- predict(ml_fit, feature_df, type = "prob")[, "Positive"]
  pred_status <- ifelse(pred_prob > positive_threshold, "Positive", "Negative")

  feature_df$predicted_m6A_prob <- pred_prob
  feature_df$predicted_m6A_status <- pred_status

  return(feature_df)
}
