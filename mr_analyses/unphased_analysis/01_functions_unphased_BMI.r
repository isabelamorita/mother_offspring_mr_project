# ------------------------------------------------------------------
# R version - 4.4.0
# File name: 01_functions_unphased_BMI 
# Description: Functions to (1) load and preprocess the data and (2) perform MR analysis 
# ------------------------------------------------------------------
library(data.table)

freadf <- function(df){return(as.data.frame(fread(df)))} 

# Function to load phenotype data with PRS and PCs data 
read_sscore <- function(f, who) {
  s <- fread(f)
  setnames(s, sub("^#", "", names(s)))                 # "#IID"/"#FID" -> "IID"/"FID"
  score_col <- if ("SCORE1_SUM" %in% names(s)) "SCORE1_SUM" else "SCORE1_AVG"
  out <- data.frame(IID = s$IID, SCORE = as.numeric(scale(s[[score_col]])))
  names(out) <- c(paste0("IID_", who), paste0("SCORE_", who))
  out
}

load_pheno_with_prs <- function(model) {
  prs_dir <- '/home/imorita/links/scratch/mother_offspring_project/data/BMI/ukbb_prs'
  mom_file   <- file.path(prs_dir, sprintf('prs_ukbb_mom_model%d.sscore', model))
  child_file <- file.path(prs_dir, sprintf('prs_ukbb_child_model%d.sscore', model))

  processed_pheno <- readRDS('/home/imorita/links/scratch/mother_offspring_project/data/BMI/processed_pheno_updated.rds')  # check path

  PRS_mom   <- read_sscore(mom_file,   "mom")
  PRS_child <- read_sscore(child_file, "child")

  pheno_prs <- merge(processed_pheno, PRS_mom,   by = "IID_mom")
  pheno_prs <- merge(pheno_prs,       PRS_child, by = "IID_child")

  message(sprintf("Model %d: %d pheno rows -> %d with both PRS",
                  model, nrow(processed_pheno), nrow(pheno_prs)))
  pheno_prs
}

# TSLS: MR analysis for continuous outcomes 
tsls <- function(data, instruments, first_covs, second_covs, outcome_var){

    # First stage
    first_formula <- as.formula(paste("prepreg_bmi ~", paste(c(instruments, first_covs), collapse = " + ")))
    first_stage <- lm(first_formula, data = data)
    data$bmi_fitted <- fitted(first_stage)
    
    # Second stage
    second_formula <- as.formula(
    paste(outcome_var, "~ bmi_fitted",
        if (length(second_covs) > 0)
        paste("+", paste(second_covs, collapse = " + "))
        else "")
    )
    
    second_stage <- lm(second_formula, data = data)
    
    return(second_stage)
}

# TSRI: MR analysis for binary outcomes 
tsri <- function(data, indices, instruments, first_covs, second_covs, outcome_var){
    d <- data[indices, ]
    
    first_formula <- as.formula(paste("prepreg_bmi ~", paste(c(instruments, first_covs), collapse = " + ")))
    first_stage <- lm(first_formula, data = d)
    d$bmi_fitted <- fitted(first_stage)
    
    d$res <- residuals(first_stage)
          
    # Second stage with residual inclusion, logistic regression
    second_formula<- paste(outcome_var, "~ prepreg_bmi + res", if(length(second_covs) > 0) paste("+", paste(second_covs, collapse = " + ")) else "")
    second_stage <- glm(as.formula(second_formula), data = d, family = binomial(link = "logit"))
    
    return(coef(second_stage)["prepreg_bmi"])

}

# TSLS: MR analysis for continuous outcomes 
# puberty_all = for not sex stratified otherwise do puberty_female and puberty_male
tsls_mvmr <- function(data, instrument_bmi, instrument_puberty, first_covs_bmi, first_covs_puberty, second_covs, outcome_var){

    # First stage (exposure: BMI)
    first_formula_bmi <- as.formula(paste("prepreg_bmi ~", paste(c(instrument_bmi, first_covs_bmi), collapse = " + ")))
    first_stage_bmi <- lm(first_formula_bmi, data = data)
    data$bmi_fitted <- fitted(first_stage_bmi)
    
    # First stage (exposure: puberty)
    first_formula_puberty <- as.formula(paste("puberty ~", paste(c(instrument_puberty, first_covs_puberty), collapse = " + ")))
    first_stage_puberty <- lm(first_formula_puberty, data = data)
    data$puberty_fitted <- fitted(first_stage_puberty)
    
    # Second stage
    second_formula <- as.formula(
    paste(outcome_var, "~ bmi_fitted + puberty_fitted",
        if (length(second_covs) > 0)
        paste("+", paste(second_covs, collapse = " + "))
        else "")
    )
    
    second_stage <- lm(second_formula, data = data)
    
    return(second_stage)
}

# TSRI: MR analysis for binary outcomes 
tsri_mvmr <- function(data, indices, instrument_bmi, instrument_puberty, first_covs_bmi, first_covs_puberty, second_covs, outcome_var){
    d <- data[indices, ]
    
    # First stage (exposure: BMI)
    first_formula_bmi <- as.formula(paste("prepreg_bmi ~", paste(c(instrument_bmi, first_covs_bmi), collapse = " + ")))
    first_stage_bmi <- lm(first_formula_bmi, data = d)
    
    # First stage (exposure: puberty)
    first_formula_puberty <- as.formula(paste("puberty ~", paste(c(instrument_puberty, first_covs_puberty), collapse = " + ")))
    first_stage_puberty <- lm(first_formula_puberty, data = d)
    
    d$res_bmi <- residuals(first_stage_bmi)
    d$res_puberty <- residuals(first_stage_puberty)
          
    # Second stage with residual inclusion, logistic regression
    second_formula<- paste(outcome_var, "~ prepreg_bmi + puberty + res_bmi + res_puberty", if(length(second_covs) > 0) paste("+", paste(second_covs, collapse = " + ")) else "")
    second_stage <- glm(as.formula(second_formula), data = d, family = binomial(link = "logit"))
    
    return(coef(second_stage)[c("prepreg_bmi", "puberty")])

}


