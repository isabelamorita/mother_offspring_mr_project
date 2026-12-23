# ------------------------------------------------------------------
# R version - 4.4.0
# File name: 01_functions_phased_BMI 
# Description: Functions to (1) load and preprocess the data and (2) perform MR analysis 
# ------------------------------------------------------------------

library(haven)
library(data.table)

freadf <- function(df){return(as.data.frame(fread(df)))} 

# Function to load phenotype data with mother's PRS
load_pheno_with_prs <- function(model) {
  prs_dir  <- '/home/imorita/links/scratch/mother_offspring_project/data/BMI/ukbb_prs'
  mom_file <- file.path(prs_dir, sprintf('prs_nt_ukbb_model%d.txt', model))
  if (!file.exists(mom_file)) stop("PRS file not found: ", mom_file)

  processed_pheno <- readRDS('/home/imorita/links/scratch/mother_offspring_project/data/BMI/processed_pheno_updated.rds')

  # Works for PLINK 1.9 (.profile, SCORE) and plink2 (.sscore, #IID / SCORE1_*) output
  prs <- fread(mom_file)
  setnames(prs, sub("^#", "", names(prs)))

  PRS_mom <- data.frame(IID_mom   = prs$IID,
                      SCORE_mom = as.numeric(scale(prs$SCORE)))

  pheno_prs <- merge(processed_pheno, PRS_mom, by = "IID_mom")
  message(sprintf("Model %d: %d of %d phenotype rows matched a mother PRS",
                  model, nrow(pheno_prs), nrow(processed_pheno)))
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