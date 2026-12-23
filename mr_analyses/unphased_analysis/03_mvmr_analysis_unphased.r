# ------------------------------------------------------------------
# R version - 4.4.0
# File name: 03_mvmr_analysis_unphased_BMI 
# Description: TSLS and TSRI with fixed covariates in a MVMR framework
#              first stage: AgeDelivery_Mom, top 3 pcs 
#              second stage: sex
#              sensitivity analysis: adjusting SCORE_child (and the child top 3 PCs)
# ------------------------------------------------------------------

library(boot)
source("01_functions_unphased_BMI.r") 

# All outcomes and timepoints  
sex_stratified <- FALSE  
outcomes <- c("zfglucose_", "zfinsulin_", "zhomair_", "zhomab_", "bmi_", "impedance_", "dysglycemie_", "InsulinResistance_")
time_points <- c("F7", "F15", "F18", "F24")
instrument_bmi <- c("SCORE_mom")
instrument_puberty <- c("puberty_prs")

prefix_labels <- list(
  zfglucose_ = "Fasting Glucose",
  zfinsulin_ = "Fasting Insulin",
  zhomair_ = "HOMA-IR",
  bmi_ = "BMI",
  impedance_ = "Impedance",
  zhomab_ = "HOMA-B",
  dysglycemie_ = "Dysglycaemia",
  InsulinResistance_ = "Insulin Resistance"
)

top3_pc_mom <- c("PC1_mom", "PC2_mom", "PC3_mom") # Mother PCs 
top3_pc_child <- c("PC1_child", "PC2_child", "PC3_child") # Child PCs 
first_covs_bmi <- c("AgeDelivery_Mom", top3_pc_mom)  # covariates in first stage 
first_covs_puberty <- c(top3_pc_child, "sex")
second_covs <- c("sex") # covariates in second stage 
if (sex_stratified) {
  second_covs <- setdiff(second_covs, "sex")
  first_covs_puberty <- setdiff(first_covs_puberty, "sex")
}


# Data frame to store results 
results_table <- data.frame(
  Sex = character(),
  OffspringBMI_adjusted = character(),
  Outcome = character(),
  Age = character(),
  pval = numeric(),
  beta = numeric(),
  OR = numeric(),
  SE = numeric(),
  ci_combined = character(),
  pval_puberty = numeric(),
  beta_puberty = numeric(),
  OR_puberty = numeric(),
  SE_puberty = numeric(),
  ci_combined_puberty = character(),
  N = character(),
  stringsAsFactors = FALSE
)

model <- 1 # model number 
pheno_prs <- load_pheno_with_prs(model)
sex_labels <- c("1" = "Male", "2" = "Female")
if (sex_stratified) {
  sex_levels <- sort(unique(as.character(na.omit(pheno_prs$sex))))
} else {
  sex_levels <- "All"
}

for (sex_level in sex_levels) {
  if (sex_stratified) {
    pheno_stratum <- pheno_prs[!is.na(pheno_prs$sex) & as.character(pheno_prs$sex) == sex_level, ]
  } else {
    pheno_stratum <- pheno_prs
  }

  for (bmi_adj in c(FALSE, TRUE)) {
    
    # Temporary variables 
    instrument_bmi_tmp <- instrument_bmi
    instrument_puberty_tmp <- instrument_puberty
    first_covs_bmi_tmp <- first_covs_bmi
    first_covs_puberty_tmp <- first_covs_puberty
    second_covs_tmp <- second_covs

    # When adjusting for offspring BMI PRS, add it as a covariate 
    if (bmi_adj) {
      instrument_bmi_tmp <- c(instrument_bmi, "SCORE_child")
      second_covs_tmp <- c("SCORE_child", second_covs, top3_pc_child)
      first_covs_bmi_tmp <- c(first_covs_bmi, top3_pc_child)
    }

    # Iterate through each outcome 
    for (selected_outcome in outcomes) {
      
      # Retrieve the display label for the selected outcome
      outcome_label <- prefix_labels[[selected_outcome]]

      # Iterate through each time point 
      for (tp in time_points) {

        outcome_var <- paste0(selected_outcome , tp)
        age_label <- tp 

        if (!outcome_var %in% names(pheno_stratum)) {
          message("Skipping ", outcome_var, ": column not found")
          next
        }

        # Retain participants with complete data for the exposure, outcome,
        # genetic instruments, and covariates required for the analysis.
        all_vars <- c("prepreg_bmi", "puberty", outcome_var, instrument_bmi_tmp, instrument_puberty_tmp, second_covs_tmp, first_covs_bmi_tmp, first_covs_puberty_tmp)
        valid <- complete.cases(pheno_stratum[, all_vars])
        pheno_valid <- pheno_stratum[valid, ]

        # Perform TSLS or TSRI, depending whether the outcome is binary or continuous 
        if (selected_outcome == "dysglycemie_" | selected_outcome == "InsulinResistance_") {
          # Bootstrap 
          set.seed(42) # For reproducibility
          boot_tsri <- boot(
            data = pheno_valid,
            statistic = tsri_mvmr,
            instrument_bmi = instrument_bmi_tmp,
            instrument_puberty = instrument_puberty_tmp,
            first_covs_bmi = first_covs_bmi_tmp,
            first_covs_puberty = first_covs_puberty_tmp,
            second_covs = second_covs_tmp,
            outcome_var = outcome_var,
            R = 1000
          )

          # BMI
          beta_bmi <- boot_tsri$t0[1]
          se_bmi   <- sd(boot_tsri$t[, 1])
          ci_bmi   <- beta_bmi + c(-1, 1) * qnorm(0.975) * se_bmi # Wald 95% CI (log-OR scale), consistent with the p-value
          pval     <- 2 * pnorm(-abs(beta_bmi / se_bmi))
          or_bmi   <- exp(beta_bmi)
          ci_combined <- paste0("[", sprintf("%.2f", exp(ci_bmi[1])), ", ", sprintf("%.2f", exp(ci_bmi[2])), "]")
          
          # Puberty
          beta_pub <- boot_tsri$t0[2]
          se_pub   <- sd(boot_tsri$t[, 2])
          ci_pub   <- beta_pub + c(-1, 1) * qnorm(0.975) * se_pub # Wald 95% CI (log-OR scale), consistent with the p-value
          pval_pub <- 2 * pnorm(-abs(beta_pub / se_pub))
          or_pub   <- exp(beta_pub)
          ci_combined_pub <- paste0("[", sprintf("%.2f", exp(ci_pub[1])), ", ", sprintf("%.2f", exp(ci_pub[2])), "]")

          # number of cases 
          counts <- table(pheno_valid[[outcome_var]])
          n_cases <- counts["1"]

        } else {
          # Continuous outcomes 
          second_stage <- tsls_mvmr(data = pheno_valid,
            instrument_bmi = instrument_bmi_tmp,
            instrument_puberty = instrument_puberty_tmp,
            first_covs_bmi = first_covs_bmi_tmp,
            first_covs_puberty = first_covs_puberty_tmp,
            second_covs = second_covs_tmp,
            outcome_var = outcome_var
          )

          # BMI
          summary_model <- summary(second_stage)
          beta_bmi <- summary_model$coefficients["bmi_fitted", 1]
          se_bmi <- summary_model$coefficients["bmi_fitted", 2]
          pval <- summary_model$coefficients["bmi_fitted", 4]
          ci_bmi <- confint(second_stage)["bmi_fitted", ]
          or_bmi <- NA
          ci_combined <- paste0( "[", sprintf("%.2f", ci_bmi[1]), ", ", sprintf("%.2f", ci_bmi[2]), "]")
          n_cases <- NA 
          
          # Puberty
          beta_pub <- summary_model$coefficients["puberty_fitted", 1]
          se_pub   <- summary_model$coefficients["puberty_fitted", 2]
          pval_pub <- summary_model$coefficients["puberty_fitted", 4]
          ci_pub   <- confint(second_stage)["puberty_fitted", ]
          or_pub   <- NA
          ci_combined_pub <- paste0("[", sprintf("%.2f", ci_pub[1]), ", ", sprintf("%.2f", ci_pub[2]), "]")
        }

        N <- nrow(pheno_valid)  # total sample size
        if (!is.na(n_cases)) { N_display <- paste0(N, " (", n_cases, ")") } else { N_display <- as.character(N) } # formatting N to include n_cases if outcome is binary 
    
        # Append to results table
        results_table <- rbind(results_table, data.frame(
          Sex = ifelse(sex_level == "All", "All", sex_labels[[sex_level]]),
          OffspringBMI_adjusted = ifelse(bmi_adj, "Yes", "No"),
          Outcome = outcome_label,
          Age = age_label,
          pval = pval,
          beta = beta_bmi,
          OR = or_bmi,
          SE = se_bmi,
          ci_combined = ci_combined,
          pval_puberty = pval_pub,
          beta_puberty = beta_pub,
          OR_puberty = or_pub,
          SE_puberty = se_pub,
          ci_combined_puberty = ci_combined_pub,
          N = N_display,
          stringsAsFactors = FALSE
        ))
      }
    }
  }
}

print(results_table)

out_suffix <- if (sex_stratified) "_sex_stratified" else ""
write.csv(results_table,
          file = paste0("model", model, "_mvmr_unphased", out_suffix, ".csv"),
          row.names = FALSE)
