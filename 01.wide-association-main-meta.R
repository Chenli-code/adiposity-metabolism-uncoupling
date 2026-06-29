# =============================================================================
# Metabolome-wide association (MWAS) of NMR metabolites with the adiposity (AAS)
# and metabolic (MAS) axes.
#
# Each metabolite-axis association is fitted under both orientations:
#   Model A:  trait       ~ metabolite + covariates   (metabolite as predictor)
#   Model B:  metabolite  ~ trait      + covariates   (trait      as predictor)
# Each axis is mutually adjusted for the other (AAS models adjust MAS; MAS
# models adjust AAS). Models are run in all participants and within the
# metabolic-health / adiposity strata, and repeated in a low-inflammation
# (CRP <= 3 mg/L) subset.
#
# Input data are UK Biobank-derived and cannot be shared (see Data availability);
# data loading and merging are therefore not included here.
# =============================================================================
library(dplyr); library(parallel)

# --- Input data frame `df` (keyed on f.eid) is assumed to contain: -----------
#   * 13 covariates: Age, Gender, Region, Ethnicity, Education, RegularPA,
#     SMK_Status, ALC_Status, SleepDuration, Veg_intake, Fruit_intake,
#     Townsend_index_cat, MET (missing values imputed by random-forest mice);
#   * z-standardised NMR metabolites (columns named X<coding>.0.0);
#   * adiposity / metabolic traits and composite scores: BMI_z0, WHR_z0, BF_z0,
#     SBP_z0, TG_log_z0, HDL_neg_z0, Glu_z0, HbA1c_z0, AAS_zsum0, MAS_zsum0;
#   * metabolic-health status (Metabolic_Status0/1) and low-CRP flag (CRP_low0).

covars  <- c("Age","Gender","Region","Ethnicity","Education","RegularPA",
             "SMK_Status","ALC_Status","SleepDuration","Veg_intake",
             "Fruit_intake","Townsend_index_cat","MET")

groups <- list(
  "all participants"            = quote(TRUE),
  "Healthy+MHO"                 = quote(Metabolic_Status0 %in% c("Healthy","MHO")                | Metabolic_Status1 %in% c("Healthy","MHO")),
  "MHO+MUO"                     = quote(Metabolic_Status0 %in% c("MHO","MUO")                    | Metabolic_Status1 %in% c("MHO","MUO")),
  "Healthy+MetAbn_NormalWeight" = quote(Metabolic_Status0 %in% c("Healthy","MetAbn_NormalWeight")| Metabolic_Status1 %in% c("Healthy","MetAbn_NormalWeight")),
  "MetAbn_NormalWeight+MUO"     = quote(Metabolic_Status0 %in% c("MetAbn_NormalWeight","MUO")    | Metabolic_Status1 %in% c("MetAbn_NormalWeight","MUO")))
subsets <- list("all" = quote(TRUE), "CRP<=3" = quote(CRP_low0 == 1))

molecules <- grep("^X\\d+", colnames(df), value = TRUE)   # NMR metabolite columns

# Model A: trait ~ molecule + covariates  -> coefficient of the molecule
fit_A <- function(mol, outcome, cov, d) {
  m <- tryCatch(lm(reformulate(c(mol, cov), outcome), d), error = function(e) NULL)
  s <- if (!is.null(m) && mol %in% rownames(summary(m)$coefficients))
         summary(m)$coefficients[mol, ] else rep(NA_real_, 4)
  data.frame(exposure = mol, outcome = outcome, beta = s[1], se = s[2],
             t_value = s[3], p_value = s[4], stringsAsFactors = FALSE)
}
# Model B: molecule ~ trait + covariates  -> coefficient of the trait
fit_B <- function(mol, trait, cov, d) {
  m <- tryCatch(lm(reformulate(c(trait, cov), mol), d), error = function(e) NULL)
  s <- if (!is.null(m) && trait %in% rownames(summary(m)$coefficients))
         summary(m)$coefficients[trait, ] else rep(NA_real_, 4)
  data.frame(exposure = trait, outcome = mol, beta = s[1], se = s[2],
             t_value = s[3], p_value = s[4], stringsAsFactors = FALSE)
}

# Run one axis (both orientations) over traits x strata x subset
run_axis <- function(traits, adjust, file_A, file_B) {
  cov <- c(covars, adjust)
  cl  <- makeCluster(max(1, detectCores() - 1)); on.exit(stopCluster(cl))
  A <- B <- data.frame()
  for (tr in traits) for (g in names(groups)) for (s in names(subsets)) {
    d <- df %>% filter(!!groups[[g]]) %>% filter(!!subsets[[s]])
    if (nrow(d) == 0) next
    a <- do.call(rbind, parLapply(cl, molecules, fit_A, outcome = tr, cov = cov, d = d))
    b <- do.call(rbind, parLapply(cl, molecules, fit_B, trait   = tr, cov = cov, d = d))
    a$group <- b$group <- g; a$suffix <- b$suffix <- s; a$n <- b$n <- nrow(d)
    A <- bind_rows(A, a); B <- bind_rows(B, b)
  }
  write.csv(A, file_A, row.names = FALSE)
  write.csv(B, file_B, row.names = FALSE)
}

dir.create("Results_wide_association_meta", showWarnings = FALSE)
# Adiposity axis (AAS), mutually adjusted for MAS
run_axis(c("BMI_z0","BMI0","WHR","WHR_z0","BF_pct","BF_z0","AAS_zsum0"), "MAS_zsum0",
         "Results_wide_association_meta/01.BMI.A.csv",
         "Results_wide_association_meta/01.BMI.B.csv")
# Metabolic axis (MAS), mutually adjusted for AAS
run_axis(c("SBP_z0","TG_log_z0","HDL_neg_z0","Glu_z0","HbA1c_z0","MAS_zsum0"), "AAS_zsum0",
         "Results_wide_association_meta/01.MAS.A.csv",
         "Results_wide_association_meta/01.MAS.B.csv")
