## This script will run the statistical analyses##
# Author: Johanne H. Pettersen

#packages
library(dplyr)
library(lme4)
library(sandwich)
library(lmerTest)
library(lmtest)
library(mice)
library(haven)

imp <- readRDS("imputed_data_2002_2009_v2.rds")

# RS-DBD cut-offs: 90th and 95th percentile, averaged across imputed datasets
rs_p90 <- mean(sapply(1:imp$m, function(i)
  quantile(complete(imp, i)$rsdbd_adhd_c_8yr, .90, na.rm = TRUE)))
rs_p95 <- mean(sapply(1:imp$m, function(i)
  quantile(complete(imp, i)$rsdbd_adhd_c_8yr, .95, na.rm = TRUE)))
rs_p90; rs_p95 # report in raw points

long <- complete(imp, "long", include = TRUE)
long <- long %>% mutate(
  birth_yr_f = factor(birth_yr_c),
  scq_c11 = scq_8yr - 11, # Model 6: SCQ centred at 11
  rsdbd_cut = rsdbd_adhd_c_8yr - rs_p95, # Model 6: RS-DBD centred at 95th percentile
  scq_high11 = as.numeric(scq_8yr >= 11),
  scq_high15 = as.numeric(scq_8yr >= 15),
  rsdbd_high90 = as.numeric(rsdbd_adhd_c_8yr >= rs_p90),
  rsdbd_high95 = as.numeric(rsdbd_adhd_c_8yr >= rs_p95))
imp <- as.mids(long)

# Non-imputed data (original data inside imp, incl. derived variables)
dat  <- complete(imp, 0)
resp <- dat %>% filter(!is.na(q8_age_yrs_c))   # age-8 questionnaire respondents

ses <- " + income_decile_y_plus8 + edu_m + edu_f"

#### Functions ####

# Imputed data: fit in each dataset with cluster-robust SEs, pool with Rubin's rules
pool_robust_manual <- function(formula, data, family = NULL, cluster_col = "m_id") {
  M <- data$m
  
  fits <- lapply(seq_len(M), function(i) {
    d <- complete(data, i)
    d <- d[complete.cases(d[, c(all.vars(as.formula(formula)), cluster_col)]), ]
    m <- if (is.null(family)) lm(as.formula(formula), data = d)
    else glm(as.formula(formula), data = d, family = family)
    list(b = coef(m), V = vcovCL(m, cluster = d[[cluster_col]]))
  })
  
  B_mat <- sapply(fits, `[[`, "b")
  qbar  <- rowMeans(B_mat)
  W     <- Reduce(`+`, lapply(fits, `[[`, "V")) / M
  B     <- cov(t(B_mat))
  Tm    <- W + (1 + 1/M) * B
  r     <- (1 + 1/M) * diag(B) / diag(W)
  df    <- (M - 1) * (1 + 1/r)^2
  se    <- sqrt(diag(Tm))
  
  out <- data.frame(
    term = names(qbar),
    estimate = qbar,
    std.error = se,
    statistic = qbar / se,
    df = df,
    p.value = 2 * pt(abs(qbar / se), df, lower.tail = FALSE),
    `2.5 %` = qbar - qt(.975, df) * se,
    `97.5 %` = qbar + qt(.975, df) * se,
    check.names = FALSE, row.names = NULL)
  attr(out, "V") <- Tm
  out
}


pool_robust_glm <- function(formula, imp) pool_robust_manual(formula, imp, family = binomial())
pool_robust_lm  <- function(formula, imp) pool_robust_manual(formula, imp)

# Non-imputed data: same output columns, plus N
robust_ni <- function(formula, data, type = "glm", cluster_col = "m_id") {
  f <- as.formula(formula)
  d <- data[complete.cases(data[, c(all.vars(f), cluster_col)]), ]
  m <- if (type == "glm") glm(f, data = d, family = binomial) else lm(f, data = d)
  V  <- vcovCL(m, cluster = d[[cluster_col]])
  b  <- coef(m)
  se <- sqrt(diag(V))
  out <- data.frame(
    term = names(b),
    estimate = b,
    std.error = se,
    statistic = b / se,
    p.value = 2 * pnorm(-abs(b / se)),
    `2.5 %` = b - 1.96 * se,
    `97.5 %` = b + 1.96 * se,
    N = nobs(m),
    check.names = FALSE, row.names = NULL)
  attr(out, "V") <- V
  out
}

## Sex stratified analyses
imp_boys <- filter(imp, sex_birth == 0)  
imp_girls <- filter(imp, sex_birth == 1)

###################### MAIN MODELS #############################################

## H1/H4 birth year differences in diagnoses
#Autism
ASD_m1 <- pool_robust_glm("ASD_diag ~ birth_yr_c + sex_birth", imp)
ASD_m1_sex <- pool_robust_glm("ASD_diag ~ birth_yr_c * sex_birth", imp)

#ADHD
ADHD_m1 <- pool_robust_glm("ADHD_diag ~ birth_yr_c + sex_birth", imp)
ADHD_m1_sex <- pool_robust_glm("ADHD_diag ~ birth_yr_c * sex_birth", imp)

## H2/H4. Birth year differences in ASD and ADHD traits and sex differences
#Autism
ASD_m2 <- pool_robust_lm("scq_8yr ~ birth_yr_c + sex_birth", imp)
ASD_m2_sex <- pool_robust_lm("scq_8yr ~ birth_yr_c * sex_birth", imp)

#ADHD
ADHD_m2 <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c + sex_birth", imp)
ADHD_m2_sex <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c * sex_birth", imp)

## H3/H4. Birth year differences in functional difficulties, label use, and referral (with and without conditioned on traits)

func_m3 <- pool_robust_glm("func_diff_any ~ birth_yr_c + sex_birth", imp)
func_m3_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c * sex_birth", imp)

#Autism
ASD_m3_traits <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr + sex_birth", imp)
ASD_m3_traits_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr + sex_birth + birth_yr_c * sex_birth", imp)

ASD_m4 <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + sex_birth", imp)
ASD_m4_sex <- pool_robust_glm("ASD_label_8 ~ birth_yr_c * sex_birth", imp)
ASD_m4_traits <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr + sex_birth", imp)
ASD_m4_traits_sex <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr + sex_birth + birth_yr_c * sex_birth", imp)

# Referral for any condition: common measure (unadjusted once, like func_m3)
ref_m5 <- pool_robust_glm("ref_any_8 ~ birth_yr_c + sex_birth", imp)
ref_m5_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c * sex_birth", imp)

ASD_m5_traits <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr + sex_birth", imp)
ASD_m5_traits_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr + sex_birth + birth_yr_c * sex_birth", imp)

#ADHD
ADHD_m3_traits <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth", imp)
ADHD_m3_traits_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth + birth_yr_c * sex_birth", imp)

#hyp - adjusted for subscales
ADHD_m4_hyp <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + sex_birth", imp)
ADHD_m4_hyp_sex <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c * sex_birth", imp)
ADHD_m4_hyp_traits <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + sex_birth", imp)
ADHD_m4_hyp_traits_sex <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + sex_birth + birth_yr_c * sex_birth", imp)

#ina - adjusted for subscales
ADHD_m4_ina <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + sex_birth", imp)
ADHD_m4_ina_sex <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c * sex_birth", imp)
ADHD_m4_ina_traits <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + sex_birth", imp)
ADHD_m4_ina_traits_sex <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + sex_birth + birth_yr_c * sex_birth", imp)

ADHD_m5_traits <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth", imp)
ADHD_m5_traits_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth + birth_yr_c * sex_birth", imp)

## Association between traits and diagnosis
ASD_trait_diag <- pool_robust_glm("ASD_diag ~ scq_8yr + sex_birth", imp)
ASD_trait_diag_boys <- pool_robust_glm("ASD_diag ~ scq_8yr", imp_boys)
ASD_trait_diag_girls <- pool_robust_glm("ASD_diag ~ scq_8yr", imp_girls)

ADHD_trait_diag <- pool_robust_glm("ADHD_diag ~ rsdbd_adhd_c_8yr + sex_birth", imp)
ADHD_trait_diag_boys <- pool_robust_glm("ADHD_diag ~ rsdbd_adhd_c_8yr", imp_boys)
ADHD_trait_diag_girls <- pool_robust_glm("ADHD_diag ~ rsdbd_adhd_c_8yr", imp_girls)

## Diagnosis at a given trait level (centered at cut-off)
ASD_m6  <- pool_robust_glm("ASD_diag ~ birth_yr_c * scq_c11 + sex_birth", imp)
ADHD_m6 <- pool_robust_glm("ADHD_diag ~ birth_yr_c * rsdbd_cut + sex_birth", imp)

ASD_m6_boys <- pool_robust_glm("ASD_diag ~ birth_yr_c * scq_c11", imp_boys)
ASD_m6_girls <- pool_robust_glm("ASD_diag ~ birth_yr_c * scq_c11", imp_girls)
ADHD_m6_boys <- pool_robust_glm("ADHD_diag ~ birth_yr_c * rsdbd_cut", imp_boys)
ADHD_m6_girls <- pool_robust_glm("ADHD_diag ~ birth_yr_c * rsdbd_cut", imp_girls)

## Tail analyses. Proportion above cut-offs
ASD_tail11 <- pool_robust_glm("scq_high11 ~ birth_yr_c + sex_birth", imp)
ASD_tail15 <- pool_robust_glm("scq_high15 ~ birth_yr_c + sex_birth", imp)
ADHD_tail90 <- pool_robust_glm("rsdbd_high90 ~ birth_yr_c + sex_birth", imp)
ADHD_tail95 <- pool_robust_glm("rsdbd_high95 ~ birth_yr_c + sex_birth", imp)

ASD_tail11_boys <- pool_robust_glm("scq_high11 ~ birth_yr_c", imp_boys)
ASD_tail11_girls <- pool_robust_glm("scq_high11 ~ birth_yr_c", imp_girls)
ASD_tail15_boys <- pool_robust_glm("scq_high15 ~ birth_yr_c", imp_boys)
ASD_tail15_girls <- pool_robust_glm("scq_high15 ~ birth_yr_c", imp_girls)
ADHD_tail90_boys <- pool_robust_glm("rsdbd_high90 ~ birth_yr_c", imp_boys)
ADHD_tail90_girls <- pool_robust_glm("rsdbd_high90 ~ birth_yr_c", imp_girls)
ADHD_tail95_boys <- pool_robust_glm("rsdbd_high95 ~ birth_yr_c", imp_boys)
ADHD_tail95_girls <- pool_robust_glm("rsdbd_high95 ~ birth_yr_c", imp_girls)

######## Linearity check ##########

# Birth year as factor (compare with continuous estimates)
#Autism
ASD_m1_f <- pool_robust_glm("ASD_diag ~ birth_yr_f + sex_birth", imp)
ASD_m2_f <- pool_robust_lm("scq_8yr ~ birth_yr_f + sex_birth", imp)
func_m3_f <- pool_robust_glm("func_diff_any ~ birth_yr_f + sex_birth", imp)
ASD_m3_traits_f <- pool_robust_glm("func_diff_any ~ birth_yr_f + scq_8yr + sex_birth", imp)
ASD_m4_traits_f <- pool_robust_glm("ASD_label_8 ~ birth_yr_f + scq_8yr + sex_birth", imp)

#ADHD
ADHD_m1_f <- pool_robust_glm("ADHD_diag ~ birth_yr_f + sex_birth", imp)
ADHD_m2_f <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_f + sex_birth", imp)
ADHD_m3_traits_f <- pool_robust_glm("func_diff_any ~ birth_yr_f + rsdbd_adhd_c_8yr + sex_birth", imp)
ADHD_m4_hyp_traits_f <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_f + rsdbd_hyp_c_8yr + sex_birth", imp)
ADHD_m4_ina_traits_f <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_f + rsdbd_ina_c_8yr + sex_birth", imp)

ref_m5_f <- pool_robust_glm("ref_any_8 ~ birth_yr_f + sex_birth", imp)
ASD_m5_traits_f <- pool_robust_glm("ref_any_8 ~ birth_yr_f + scq_8yr + sex_birth", imp)
ADHD_m5_traits_f <- pool_robust_glm("ref_any_8 ~ birth_yr_f + rsdbd_adhd_c_8yr + sex_birth", imp)

# Preregistered LRT for diagnosis (no missing data, so non-imputed data)
lin_ASD_m1 <- anova(glm(ASD_diag ~ birth_yr_c + sex_birth, binomial, dat),
                    glm(ASD_diag ~ birth_yr_f + sex_birth, binomial, dat), test = "LRT")
lin_ADHD_m1 <- anova(glm(ADHD_diag ~ birth_yr_c + sex_birth, binomial, dat),
                     glm(ADHD_diag ~ birth_yr_f + sex_birth, binomial, dat), test = "LRT")

# ###################### SENSITIVITY ANALYSES ####################################

## Full sample 1999-2009, diagnosis only (non-imputed, preregistered sample)
load("data_full_notimputed.Rdata")

ASD_full_m1 <- robust_ni("ASD_diag ~ birth_yr_c + sex_birth", data_full)
ASD_full_m1_sex  <- robust_ni("ASD_diag ~ birth_yr_c * sex_birth", data_full)
ADHD_full_m1 <- robust_ni("ADHD_diag ~ birth_yr_c + sex_birth", data_full)
ADHD_full_m1_sex <- robust_ni("ADHD_diag ~ birth_yr_c * sex_birth", data_full)

# Diag 2x 
#Autism
ASD_m1_2x <- pool_robust_glm("ASD_diag2x ~ birth_yr_c + sex_birth", imp)
ASD_m1_sex_2x <- pool_robust_glm("ASD_diag2x ~ birth_yr_c + sex_birth + birth_yr_c * sex_birth", imp)
ASD_m1_SES_2x <- pool_robust_glm("ASD_diag2x ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_m1_SES_sex_2x <- pool_robust_glm("ASD_diag2x ~ birth_yr_c + sex_birth + birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

#ADHD
ADHD_m1_2x <- pool_robust_glm("ADHD_diag2x ~ birth_yr_c + sex_birth", imp)
ADHD_m1_sex_2x <- pool_robust_glm("ADHD_diag2x ~ birth_yr_c + sex_birth + birth_yr_c * sex_birth", imp)
ADHD_m1_SES_2x <- pool_robust_glm("ADHD_diag2x ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m1_SES_sex_2x <- pool_robust_glm("ADHD_diag2x ~ birth_yr_c + sex_birth + birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

## Income and EDU adjusted models
func_m3_SES <- pool_robust_glm("func_diff_any ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
func_m3_SES_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

#Autism
ASD_m1_SES <- pool_robust_glm("ASD_diag ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_m1_SES_sex <- pool_robust_glm("ASD_diag ~ birth_yr_c + sex_birth + birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

ASD_m2_SES <- pool_robust_lm("scq_8yr ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_m2_SES_sex <- pool_robust_lm("scq_8yr ~ birth_yr_c + sex_birth + birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

ASD_m3_traits_SES <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_m3_traits_SES_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f + birth_yr_c * sex_birth", imp)

ASD_m4_SES <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_m4_SES_sex <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f + birth_yr_c * sex_birth", imp)
ASD_m4_traits_SES <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_m4_traits_SES_sex <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f + birth_yr_c * sex_birth", imp)

# Referral for any condition: unadjusted SES models once (common measure)
ref_m5_SES <- pool_robust_glm("ref_any_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ref_m5_SES_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f + birth_yr_c * sex_birth", imp)

ASD_m5_traits_SES <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_m5_traits_SES_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f + birth_yr_c * sex_birth", imp)

#ADHD
ADHD_m1_SES <- pool_robust_glm("ADHD_diag ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m1_SES_sex <- pool_robust_glm("ADHD_diag ~ birth_yr_c + sex_birth + birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

ADHD_m2_SES <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m2_SES_sex <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c + sex_birth + birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

ADHD_m3_traits_SES <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m3_traits_SES_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f + birth_yr_c * sex_birth", imp)

#hyp
ADHD_m4_hyp_SES <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m4_hyp_SES_sex <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f + birth_yr_c * sex_birth", imp)
ADHD_m4_hyp_traits_SES <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m4_hyp_traits_SES_sex <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f + birth_yr_c * sex_birth", imp)

#ina
ADHD_m4_ina_SES <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m4_ina_SES_sex <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f + birth_yr_c * sex_birth", imp)
ADHD_m4_ina_traits_SES <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m4_ina_traits_SES_sex <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f + birth_yr_c * sex_birth", imp)

ADHD_m5_traits_SES <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m5_traits_SES_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f + birth_yr_c * sex_birth", imp)

####
region_birth <- readRDS("region_birth.rds")

dat_reg <- dat %>%
  left_join(region_birth, by = "ind_id") %>%
  filter(!is.na(region_birth)) %>%
  droplevels()

nrow(dat) - nrow(dat_reg)   # number excluded with unknown county

# Same sample with and without county
ASD_reg_m1 <- robust_ni("ASD_diag ~ birth_yr_c + sex_birth", dat_reg)
ASD_reg_m1_region  <- robust_ni("ASD_diag ~ birth_yr_c + sex_birth + region_birth", dat_reg)
ASD_reg_m1_sex <- robust_ni("ASD_diag ~ birth_yr_c * sex_birth", dat_reg)
ASD_reg_m1_sex_reg <- robust_ni("ASD_diag ~ birth_yr_c * sex_birth + region_birth", dat_reg)

ADHD_reg_m1 <- robust_ni("ADHD_diag ~ birth_yr_c + sex_birth", dat_reg)
ADHD_reg_m1_region  <- robust_ni("ADHD_diag ~ birth_yr_c + sex_birth + region_birth", dat_reg)
ADHD_reg_m1_sex  <- robust_ni("ADHD_diag ~ birth_yr_c * sex_birth", dat_reg)
ADHD_reg_m1_sex_reg <- robust_ni("ADHD_diag ~ birth_yr_c * sex_birth + region_birth", dat_reg)

# functional difficultues (same for both conditions)
func_m3_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c", imp_boys)
func_m3_SES_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_boys)
func_m3_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c", imp_girls)
func_m3_SES_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

# Referral for any condition (same for both conditions)
ref_m5_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c", imp_boys)
ref_m5_SES_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_boys)
ref_m5_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c", imp_girls)
ref_m5_SES_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

# Autism - boys
ASD_m1_boys <- pool_robust_glm("ASD_diag ~ birth_yr_c", imp_boys)
ASD_m1_boys_SES <- pool_robust_glm("ASD_diag ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

ASD_m2_boys <- pool_robust_lm("scq_8yr ~ birth_yr_c", imp_boys)
ASD_m2_SES_boys <- pool_robust_lm("scq_8yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

ASD_m3_traits_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr", imp_boys)
ASD_m3_traits_SES_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

ASD_m4_boys <- pool_robust_glm("ASD_label_8 ~ birth_yr_c", imp_boys)
ASD_m4_SES_boys <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_boys)
ASD_m4_traits_boys <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr", imp_boys)
ASD_m4_traits_SES_boys <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

ASD_m5_traits_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr", imp_boys)
ASD_m5_traits_SES_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

# Autism - girls
ASD_m1_girls <- pool_robust_glm("ASD_diag ~ birth_yr_c", imp_girls)
ASD_m1_girls_SES <- pool_robust_glm("ASD_diag ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

ASD_m2_girls <- pool_robust_lm("scq_8yr ~ birth_yr_c", imp_girls)
ASD_m2_SES_girls <- pool_robust_lm("scq_8yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

ASD_m3_traits_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr", imp_girls)
ASD_m3_traits_SES_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

ASD_m4_girls <- pool_robust_glm("ASD_label_8 ~ birth_yr_c", imp_girls)
ASD_m4_SES_girls <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_girls)
ASD_m4_traits_girls <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr", imp_girls)
ASD_m4_traits_SES_girls <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

ASD_m5_traits_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr", imp_girls)
ASD_m5_traits_SES_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

#ADHD - boys
ADHD_m1_boys <- pool_robust_glm("ADHD_diag ~ birth_yr_c", imp_boys)
ADHD_m1_boys_SES <- pool_robust_glm("ADHD_diag ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

ADHD_m2_boys <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c", imp_boys)
ADHD_m2_SES_boys <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

ADHD_m3_traits_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr", imp_boys)
ADHD_m3_traits_SES_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

#hyp
ADHD_m4_hyp_boys <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c", imp_boys)
ADHD_m4_hyp_SES_boys <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_boys)
ADHD_m4_hyp_traits_boys <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr", imp_boys)
ADHD_m4_hyp_traits_SES_boys <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

#ina
ADHD_m4_ina_boys <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c", imp_boys)
ADHD_m4_ina_SES_boys <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_boys)
ADHD_m4_ina_traits_boys <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr", imp_boys)
ADHD_m4_ina_traits_SES_boys <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

ADHD_m5_traits_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr", imp_boys)
ADHD_m5_traits_SES_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

#ADHD - girls
ADHD_m1_girls <- pool_robust_glm("ADHD_diag ~ birth_yr_c", imp_girls)
ADHD_m1_girls_SES <- pool_robust_glm("ADHD_diag ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

ADHD_m2_girls <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c", imp_girls)
ADHD_m2_SES_girls <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

ADHD_m3_traits_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr", imp_girls)
ADHD_m3_traits_SES_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

#hyp
ADHD_m4_hyp_girls <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c", imp_girls)
ADHD_m4_hyp_SES_girls <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_girls)
ADHD_m4_hyp_traits_girls <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr", imp_girls)
ADHD_m4_hyp_traits_SES_girls <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

#ina
ADHD_m4_ina_girls <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c", imp_girls)
ADHD_m4_ina_SES_girls <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_girls)
ADHD_m4_ina_traits_girls <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr", imp_girls)
ADHD_m4_ina_traits_SES_girls <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

ADHD_m5_traits_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr", imp_girls)
ADHD_m5_traits_SES_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

## Respondents only (non-imputed), with and without age at return
#Autism
ASD_ni_m2 <- robust_ni("scq_8yr ~ birth_yr_c + sex_birth", resp, "lm")
ASD_ni_m2_age <- robust_ni("scq_8yr ~ birth_yr_c + sex_birth + q8_age_yrs_c", resp, "lm")
ASD_ni_m3_traits <- robust_ni("func_diff_any ~ birth_yr_c + scq_8yr + sex_birth", resp)
ASD_ni_m3_traits_age <- robust_ni("func_diff_any ~ birth_yr_c + scq_8yr + sex_birth + q8_age_yrs_c", resp)
ASD_ni_m4_traits <- robust_ni("ASD_label_8 ~ birth_yr_c + scq_8yr + sex_birth", resp)
ASD_ni_m4_traits_age <- robust_ni("ASD_label_8 ~ birth_yr_c + scq_8yr + sex_birth + q8_age_yrs_c", resp)
ASD_ni_m5_traits <- robust_ni("ref_any_8 ~ birth_yr_c + scq_8yr + sex_birth", resp)
ASD_ni_m5_traits_age <- robust_ni("ref_any_8 ~ birth_yr_c + scq_8yr + sex_birth + q8_age_yrs_c", resp)
ASD_ni_trait_diag <- robust_ni("ASD_diag ~ scq_8yr + sex_birth", resp)
ASD_ni_m6 <- robust_ni("ASD_diag ~ birth_yr_c * scq_c11 + sex_birth", resp)
ASD_ni_m6_age <- robust_ni("ASD_diag ~ birth_yr_c * scq_c11 + sex_birth + q8_age_yrs_c", resp)
ASD_ni_tail11 <- robust_ni("scq_high11 ~ birth_yr_c + sex_birth", resp)
ASD_ni_tail11_age <- robust_ni("scq_high11 ~ birth_yr_c + sex_birth + q8_age_yrs_c", resp)
ASD_ni_tail15 <- robust_ni("scq_high15 ~ birth_yr_c + sex_birth", resp)
ASD_ni_tail15_age <- robust_ni("scq_high15 ~ birth_yr_c + sex_birth + q8_age_yrs_c", resp)


#ADHD
ADHD_ni_m2 <- robust_ni("rsdbd_adhd_c_8yr ~ birth_yr_c + sex_birth", resp, "lm")
ADHD_ni_m2_age <- robust_ni("rsdbd_adhd_c_8yr ~ birth_yr_c + sex_birth + q8_age_yrs_c", resp, "lm")
ADHD_ni_m3_traits <- robust_ni("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth", resp)
ADHD_ni_m3_traits_age <- robust_ni("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth + q8_age_yrs_c", resp)
#hyp
ADHD_ni_m4_hyp_traits <- robust_ni("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + sex_birth", resp)
ADHD_ni_m4_hyp_traits_age <- robust_ni("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + sex_birth + q8_age_yrs_c", resp)
#ina
ADHD_ni_m4_ina_traits <- robust_ni("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + sex_birth", resp)
ADHD_ni_m4_ina_traits_age <- robust_ni("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + sex_birth + q8_age_yrs_c", resp)

ADHD_ni_m5_traits <- robust_ni("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth", resp)
ADHD_ni_m5_traits_age <- robust_ni("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth + q8_age_yrs_c", resp)
ADHD_ni_trait_diag <- robust_ni("ADHD_diag ~ rsdbd_adhd_c_8yr + sex_birth", resp)
ADHD_ni_m6 <- robust_ni("ADHD_diag ~ birth_yr_c * rsdbd_cut + sex_birth", resp)
ADHD_ni_m6_age <- robust_ni("ADHD_diag ~ birth_yr_c * rsdbd_cut + sex_birth + q8_age_yrs_c", resp)
ADHD_ni_tail90 <- robust_ni("rsdbd_high90 ~ birth_yr_c + sex_birth", resp)
ADHD_ni_tail90_age <- robust_ni("rsdbd_high90 ~ birth_yr_c + sex_birth + q8_age_yrs_c", resp)
ADHD_ni_tail95 <- robust_ni("rsdbd_high95 ~ birth_yr_c + sex_birth", resp)
ADHD_ni_tail95_age <- robust_ni("rsdbd_high95 ~ birth_yr_c + sex_birth + q8_age_yrs_c", resp)

## Age at return + SES (imputed data; rows without age at return are dropped, so respondents only)
#Autism
ASD_m2_age_SES <- pool_robust_lm("scq_8yr ~ birth_yr_c + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_m3_traits_age_SES <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_m4_traits_age_SES <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_m5_traits_age_SES <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_m6_age_SES <- pool_robust_glm("ASD_diag ~ birth_yr_c * scq_c11 + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_tail11_age_SES <- pool_robust_glm("scq_high11 ~ birth_yr_c + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
ASD_tail15_age_SES <- pool_robust_glm("scq_high15 ~ birth_yr_c + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)


#ADHD
ADHD_m2_age_SES <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m3_traits_age_SES <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
#hyp
ADHD_m4_hyp_traits_age_SES <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
#ina
ADHD_m4_ina_traits_age_SES <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m5_traits_age_SES <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m6_age_SES <- pool_robust_glm("ADHD_diag ~ birth_yr_c * rsdbd_cut + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_tail90_age_SES <- pool_robust_glm("rsdbd_high90 ~ birth_yr_c + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_tail95_age_SES <- pool_robust_glm("rsdbd_high95 ~ birth_yr_c + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp)

## ADHD subscales - Model 2 (only ADHD)
#combined hyperactivity
ADHD_m2_hyp <- pool_robust_lm("rsdbd_hyp_c_8yr ~ birth_yr_c + sex_birth", imp)
ADHD_m2_hyp_SES <- pool_robust_lm("rsdbd_hyp_c_8yr ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m2_hyp_SES_sex <- pool_robust_lm("rsdbd_hyp_c_8yr ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

#boys hyperactivity
ADHD_m2_hyp_boys <- pool_robust_lm("rsdbd_hyp_c_8yr ~ birth_yr_c", imp_boys)
ADHD_m2_hyp_SES_boys <- pool_robust_lm("rsdbd_hyp_c_8yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

#girls hyperactivity
ADHD_m2_hyp_girls <- pool_robust_lm("rsdbd_hyp_c_8yr ~ birth_yr_c", imp_girls)
ADHD_m2_hyp_SES_girls <- pool_robust_lm("rsdbd_hyp_c_8yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

#combined inattention
ADHD_m2_ina <- pool_robust_lm("rsdbd_ina_c_8yr ~ birth_yr_c + sex_birth", imp)
ADHD_m2_ina_SES <- pool_robust_lm("rsdbd_ina_c_8yr ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_m2_ina_SES_sex <- pool_robust_lm("rsdbd_ina_c_8yr ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

#boys inattention
ADHD_m2_ina_boys <- pool_robust_lm("rsdbd_ina_c_8yr ~ birth_yr_c", imp_boys)
ADHD_m2_ina_SES_boys <- pool_robust_lm("rsdbd_ina_c_8yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_boys)

#girls inattention
ADHD_m2_ina_girls <- pool_robust_lm("rsdbd_ina_c_8yr ~ birth_yr_c", imp_girls)
ADHD_m2_ina_SES_girls <- pool_robust_lm("rsdbd_ina_c_8yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

###################### EXPLORATORY ANALYSES ####################################

## Among diagnosed children: traits, functional difficulties, maternal endorsement, referral
## Unadjusted and trait-adjusted (mirroring the main analyses), with and without SES

imp_diag_ASD <- filter(imp, ASD_diag == 1)
imp_diag_ADHD <- filter(imp, ADHD_diag == 1)

imp_diag_ASD_boys <- filter(imp, ASD_diag == 1 & sex_birth == 0)
imp_diag_ASD_girls <- filter(imp, ASD_diag == 1 & sex_birth == 1)
imp_diag_ADHD_boys <- filter(imp, ADHD_diag == 1 & sex_birth == 0)
imp_diag_ADHD_girls <- filter(imp, ADHD_diag == 1 & sex_birth == 1)

################################################################################
#Autism

# Model 2: SCQ
ASD_diag_m2 <- pool_robust_lm("scq_8yr ~ birth_yr_c + sex_birth", imp_diag_ASD)
ASD_diag_m2_sex <- pool_robust_lm("scq_8yr ~ birth_yr_c * sex_birth", imp_diag_ASD)
ASD_diag_m2_SES <- pool_robust_lm("scq_8yr ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)
ASD_diag_m2_SES_sex <- pool_robust_lm("scq_8yr ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)

# Model 3: functional difficulties
ASD_diag_m3 <- pool_robust_glm("func_diff_any ~ birth_yr_c + sex_birth", imp_diag_ASD)
ASD_diag_m3_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c * sex_birth", imp_diag_ASD)
ASD_diag_m3_SES <- pool_robust_glm("func_diff_any ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)
ASD_diag_m3_SES_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)
ASD_diag_m3_traits <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr + sex_birth", imp_diag_ASD)
ASD_diag_m3_traits_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c * sex_birth + scq_8yr", imp_diag_ASD)
ASD_diag_m3_traits_SES <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)
ASD_diag_m3_traits_SES_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c * sex_birth + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)

# Model 4: maternal endorsement of autism
ASD_diag_m4 <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + sex_birth", imp_diag_ASD)
ASD_diag_m4_sex <- pool_robust_glm("ASD_label_8 ~ birth_yr_c * sex_birth", imp_diag_ASD)
ASD_diag_m4_SES <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)
ASD_diag_m4_SES_sex <- pool_robust_glm("ASD_label_8 ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)
ASD_diag_m4_traits <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr + sex_birth", imp_diag_ASD)
ASD_diag_m4_traits_sex <- pool_robust_glm("ASD_label_8 ~ birth_yr_c * sex_birth + scq_8yr", imp_diag_ASD)
ASD_diag_m4_traits_SES <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)
ASD_diag_m4_traits_SES_sex <- pool_robust_glm("ASD_label_8 ~ birth_yr_c * sex_birth + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)

# Model 5: referral for any condition
ASD_diag_m5 <- pool_robust_glm("ref_any_8 ~ birth_yr_c + sex_birth", imp_diag_ASD)
ASD_diag_m5_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c * sex_birth", imp_diag_ASD)
ASD_diag_m5_SES <- pool_robust_glm("ref_any_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)
ASD_diag_m5_SES_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)
ASD_diag_m5_traits <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr + sex_birth", imp_diag_ASD)
ASD_diag_m5_traits_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c * sex_birth + scq_8yr", imp_diag_ASD)
ASD_diag_m5_traits_SES <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)
ASD_diag_m5_traits_SES_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c * sex_birth + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)

#Autism - boys
ASD_diag_m2_boys <- pool_robust_lm("scq_8yr ~ birth_yr_c", imp_diag_ASD_boys)
ASD_diag_m2_SES_boys <- pool_robust_lm("scq_8yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_boys)
ASD_diag_m3_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c", imp_diag_ASD_boys)
ASD_diag_m3_SES_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_boys)
ASD_diag_m3_traits_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr", imp_diag_ASD_boys)
ASD_diag_m3_traits_SES_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_boys)
ASD_diag_m4_boys <- pool_robust_glm("ASD_label_8 ~ birth_yr_c", imp_diag_ASD_boys)
ASD_diag_m4_SES_boys <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_boys)
ASD_diag_m4_traits_boys <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr", imp_diag_ASD_boys)
ASD_diag_m4_traits_SES_boys <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_boys)
ASD_diag_m5_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c", imp_diag_ASD_boys)
ASD_diag_m5_SES_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_boys)
ASD_diag_m5_traits_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr", imp_diag_ASD_boys)
ASD_diag_m5_traits_SES_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_boys)

#Autism - girls
ASD_diag_m2_girls <- pool_robust_lm("scq_8yr ~ birth_yr_c", imp_diag_ASD_girls)
ASD_diag_m2_SES_girls <- pool_robust_lm("scq_8yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_girls)
ASD_diag_m3_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c", imp_diag_ASD_girls)
ASD_diag_m3_SES_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_girls)
ASD_diag_m3_traits_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr", imp_diag_ASD_girls)
ASD_diag_m3_traits_SES_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_girls)
ASD_diag_m4_girls <- pool_robust_glm("ASD_label_8 ~ birth_yr_c", imp_diag_ASD_girls)
ASD_diag_m4_SES_girls <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_girls)
ASD_diag_m4_traits_girls <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr", imp_diag_ASD_girls)
ASD_diag_m4_traits_SES_girls <- pool_robust_glm("ASD_label_8 ~ birth_yr_c + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_girls)
ASD_diag_m5_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c", imp_diag_ASD_girls)
ASD_diag_m5_SES_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_girls)
ASD_diag_m5_traits_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr", imp_diag_ASD_girls)
ASD_diag_m5_traits_SES_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c + scq_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD_girls)

################################################################################
#ADHD

# Model 2: RS-DBD
ADHD_diag_m2 <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c + sex_birth", imp_diag_ADHD)
ADHD_diag_m2_sex <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c * sex_birth", imp_diag_ADHD)
ADHD_diag_m2_SES <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m2_SES_sex <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)

# Model 3: functional difficulties
ADHD_diag_m3 <- pool_robust_glm("func_diff_any ~ birth_yr_c + sex_birth", imp_diag_ADHD)
ADHD_diag_m3_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c * sex_birth", imp_diag_ADHD)
ADHD_diag_m3_SES <- pool_robust_glm("func_diff_any ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m3_SES_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m3_traits <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth", imp_diag_ADHD)
ADHD_diag_m3_traits_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c * sex_birth + rsdbd_adhd_c_8yr", imp_diag_ADHD)
ADHD_diag_m3_traits_SES <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m3_traits_SES_sex <- pool_robust_glm("func_diff_any ~ birth_yr_c * sex_birth + rsdbd_adhd_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)

#hyp - Model 4: maternal endorsement of hyperactivity
ADHD_diag_m4_hyp <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + sex_birth", imp_diag_ADHD)
ADHD_diag_m4_hyp_sex <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c * sex_birth", imp_diag_ADHD)
ADHD_diag_m4_hyp_SES <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m4_hyp_SES_sex <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m4_hyp_traits <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + sex_birth", imp_diag_ADHD)
ADHD_diag_m4_hyp_traits_sex <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c * sex_birth + rsdbd_hyp_c_8yr", imp_diag_ADHD)
ADHD_diag_m4_hyp_traits_SES <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m4_hyp_traits_SES_sex <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c * sex_birth + rsdbd_hyp_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)

#ina - Model 4: maternal endorsement of concentration/attention difficulties
ADHD_diag_m4_ina <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + sex_birth", imp_diag_ADHD)
ADHD_diag_m4_ina_sex <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c * sex_birth", imp_diag_ADHD)
ADHD_diag_m4_ina_SES <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m4_ina_SES_sex <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m4_ina_traits <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + sex_birth", imp_diag_ADHD)
ADHD_diag_m4_ina_traits_sex <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c * sex_birth + rsdbd_ina_c_8yr", imp_diag_ADHD)
ADHD_diag_m4_ina_traits_SES <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m4_ina_traits_SES_sex <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c * sex_birth + rsdbd_ina_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)

# Model 5: referral for any condition
ADHD_diag_m5 <- pool_robust_glm("ref_any_8 ~ birth_yr_c + sex_birth", imp_diag_ADHD)
ADHD_diag_m5_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c * sex_birth", imp_diag_ADHD)
ADHD_diag_m5_SES <- pool_robust_glm("ref_any_8 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m5_SES_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m5_traits <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth", imp_diag_ADHD)
ADHD_diag_m5_traits_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c * sex_birth + rsdbd_adhd_c_8yr", imp_diag_ADHD)
ADHD_diag_m5_traits_SES <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m5_traits_SES_sex <- pool_robust_glm("ref_any_8 ~ birth_yr_c * sex_birth + rsdbd_adhd_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)

#ADHD - boys
ADHD_diag_m2_boys <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c", imp_diag_ADHD_boys)
ADHD_diag_m2_SES_boys <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_boys)
ADHD_diag_m3_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c", imp_diag_ADHD_boys)
ADHD_diag_m3_SES_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_boys)
ADHD_diag_m3_traits_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr", imp_diag_ADHD_boys)
ADHD_diag_m3_traits_SES_boys <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_boys)
ADHD_diag_m4_hyp_boys <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c", imp_diag_ADHD_boys)
ADHD_diag_m4_hyp_SES_boys <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_boys)
ADHD_diag_m4_hyp_traits_boys <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr", imp_diag_ADHD_boys)
ADHD_diag_m4_hyp_traits_SES_boys <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_boys)
ADHD_diag_m4_ina_boys <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c", imp_diag_ADHD_boys)
ADHD_diag_m4_ina_SES_boys <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_boys)
ADHD_diag_m4_ina_traits_boys <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr", imp_diag_ADHD_boys)
ADHD_diag_m4_ina_traits_SES_boys <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_boys)
ADHD_diag_m5_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c", imp_diag_ADHD_boys)
ADHD_diag_m5_SES_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_boys)
ADHD_diag_m5_traits_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr", imp_diag_ADHD_boys)
ADHD_diag_m5_traits_SES_boys <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_boys)

#ADHD - girls
ADHD_diag_m2_girls <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c", imp_diag_ADHD_girls)
ADHD_diag_m2_SES_girls <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_girls)
ADHD_diag_m3_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c", imp_diag_ADHD_girls)
ADHD_diag_m3_SES_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_girls)
ADHD_diag_m3_traits_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr", imp_diag_ADHD_girls)
ADHD_diag_m3_traits_SES_girls <- pool_robust_glm("func_diff_any ~ birth_yr_c + rsdbd_adhd_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_girls)
ADHD_diag_m4_hyp_girls <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c", imp_diag_ADHD_girls)
ADHD_diag_m4_hyp_SES_girls <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_girls)
ADHD_diag_m4_hyp_traits_girls <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr", imp_diag_ADHD_girls)
ADHD_diag_m4_hyp_traits_SES_girls <- pool_robust_glm("ADHD_label_hyp_8 ~ birth_yr_c + rsdbd_hyp_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_girls)
ADHD_diag_m4_ina_girls <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c", imp_diag_ADHD_girls)
ADHD_diag_m4_ina_SES_girls <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_girls)
ADHD_diag_m4_ina_traits_girls <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr", imp_diag_ADHD_girls)
ADHD_diag_m4_ina_traits_SES_girls <- pool_robust_glm("ADHD_label_ina_8 ~ birth_yr_c + rsdbd_ina_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_girls)
ADHD_diag_m5_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c", imp_diag_ADHD_girls)
ADHD_diag_m5_SES_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_girls)
ADHD_diag_m5_traits_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr", imp_diag_ADHD_girls)
ADHD_diag_m5_traits_SES_girls <- pool_robust_glm("ref_any_8 ~ birth_yr_c + rsdbd_adhd_c_8yr + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD_girls)

## Diagnosed respondents, age-adjusted (non-imputed)
resp_diag_ASD <- resp %>% filter(ASD_diag == 1)
resp_diag_ADHD <- resp %>% filter(ADHD_diag == 1)

ASD_diag_ni_m2_age <- robust_ni("scq_8yr ~ birth_yr_c + sex_birth + q8_age_yrs_c", resp_diag_ASD, "lm")
ASD_diag_ni_m2_sex_age <- robust_ni("scq_8yr ~ birth_yr_c * sex_birth + q8_age_yrs_c", resp_diag_ASD, "lm")
ADHD_diag_ni_m2_age <- robust_ni("rsdbd_adhd_c_8yr ~ birth_yr_c + sex_birth + q8_age_yrs_c", resp_diag_ADHD, "lm")
ADHD_diag_ni_m2_sex_age <- robust_ni("rsdbd_adhd_c_8yr ~ birth_yr_c * sex_birth + q8_age_yrs_c", resp_diag_ADHD, "lm")

## Diagnosed respondents, age- and SES-adjusted (imputed data, respondents only)
ASD_diag_m2_age_SES <- pool_robust_lm("scq_8yr ~ birth_yr_c + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)
ASD_diag_m2_sex_age_SES <- pool_robust_lm("scq_8yr ~ birth_yr_c * sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ASD)
ADHD_diag_m2_age_SES <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c + sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)
ADHD_diag_m2_sex_age_SES <- pool_robust_lm("rsdbd_adhd_c_8yr ~ birth_yr_c * sex_birth + q8_age_yrs_c + income_decile_y_plus8 + edu_m + edu_f", imp_diag_ADHD)

## Trait measures at other ages
#Autism
ASD_MCHAT_18m <- pool_robust_lm("mchat_full_c_18m ~ birth_yr_c + sex_birth", imp)
ASD_MCHAT_18m_SES <- pool_robust_lm("mchat_full_c_18m ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

ASD_SCQ_3yr <- pool_robust_lm("scq_3yr ~ birth_yr_c + sex_birth", imp)
ASD_SCQ_3yr_SES <- pool_robust_lm("scq_3yr ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

#ADHD
ADHD_CBCL_18m <- pool_robust_lm("cbcl_adhd_c_18m ~ birth_yr_c + sex_birth", imp)
ADHD_CBCL_18m_SES <- pool_robust_lm("cbcl_adhd_c_18m ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_CBCL_18m_SES_sex <- pool_robust_lm("cbcl_adhd_c_18m ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

ADHD_CBCL_3yr <- pool_robust_lm("cbcl_adhd_c_3yr ~ birth_yr_c + sex_birth", imp)
ADHD_CBCL_3yr_SES <- pool_robust_lm("cbcl_adhd_c_3yr ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_CBCL_3yr_SES_sex <- pool_robust_lm("cbcl_adhd_c_3yr ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

# CBCL 5 years: 2004-2009 births only
ADHD_CBCL_5yr <- pool_robust_lm("cbcl_adhd_c_5yr ~ birth_yr_c + sex_birth", imp)
ADHD_CBCL_5yr_SES <- pool_robust_lm("cbcl_adhd_c_5yr ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
ADHD_CBCL_5yr_SES_sex <- pool_robust_lm("cbcl_adhd_c_5yr ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

## Birth years 2003-2009 (14-year measures: only 7% coverage in 2002)
imp_0309 <- filter(imp, birth_yr_c >= -2)
imp_0309_boys <- filter(imp, birth_yr_c >= -2 & sex_birth == 0)
imp_0309_girls <- filter(imp, birth_yr_c >= -2 & sex_birth == 1)

# RS-DBD at age 14
ADHD_RSDBD_14 <- pool_robust_lm("rsdbd14 ~ birth_yr_c + sex_birth", imp_0309)
ADHD_RSDBD_14_sex <- pool_robust_lm("rsdbd14 ~ birth_yr_c * sex_birth", imp_0309)
ADHD_RSDBD_14_SES <- pool_robust_lm("rsdbd14 ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_0309)
ADHD_RSDBD_14_SES_sex <- pool_robust_lm("rsdbd14 ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_0309)

ADHD_RSDBD_14_boys <- pool_robust_lm("rsdbd14 ~ birth_yr_c", imp_0309_boys)
ADHD_RSDBD_14_SES_boys <- pool_robust_lm("rsdbd14 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_0309_boys)
ADHD_RSDBD_14_girls <- pool_robust_lm("rsdbd14 ~ birth_yr_c", imp_0309_girls)
ADHD_RSDBD_14_SES_girls <- pool_robust_lm("rsdbd14 ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_0309_girls)

# RS-DBD at age 14, respondents with age at return
ADHD_ni_RSDBD_14_age <- robust_ni("rsdbd14 ~ birth_yr_c + sex_birth + age_q14", dat, "lm")
ADHD_RSDBD_14_age_SES <- pool_robust_lm("rsdbd14 ~ birth_yr_c + sex_birth + age_q14 + income_decile_y_plus8 + edu_m + edu_f", imp)

## prosocial behavior (whole sample)
#3yr
prosocial_3yr <- pool_robust_lm("sdq_prosocial_c_3yr ~ birth_yr_c + sex_birth", imp)
prosocial_3yr_sex <- pool_robust_lm("sdq_prosocial_c_3yr ~ birth_yr_c * sex_birth", imp)
prosocial_3yr_SES <- pool_robust_lm("sdq_prosocial_c_3yr ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)
prosocial_3yr_SES_sex <- pool_robust_lm("sdq_prosocial_c_3yr ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp)

prosocial_3yr_boys <- pool_robust_lm("sdq_prosocial_c_3yr ~ birth_yr_c", imp_boys)
prosocial_3yr_SES_boys <- pool_robust_lm("sdq_prosocial_c_3yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_boys)
prosocial_3yr_girls <- pool_robust_lm("sdq_prosocial_c_3yr ~ birth_yr_c", imp_girls)
prosocial_3yr_SES_girls <- pool_robust_lm("sdq_prosocial_c_3yr ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_girls)

#14yr (2003-2009)
prosocial_14yr <- pool_robust_lm("sdq_prosocial_c_14m ~ birth_yr_c + sex_birth", imp_0309)
prosocial_14yr_sex <- pool_robust_lm("sdq_prosocial_c_14m ~  birth_yr_c * sex_birth", imp_0309)
prosocial_14yr_SES <- pool_robust_lm("sdq_prosocial_c_14m ~ birth_yr_c + sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_0309)
prosocial_14yr_SES_sex <- pool_robust_lm("sdq_prosocial_c_14m ~ birth_yr_c * sex_birth + income_decile_y_plus8 + edu_m + edu_f", imp_0309)

prosocial_14yr_boys <- pool_robust_lm("sdq_prosocial_c_14m ~ birth_yr_c", imp_0309_boys)
prosocial_14yr_SES_boys <- pool_robust_lm("sdq_prosocial_c_14m ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_0309_boys)
prosocial_14yr_girls <- pool_robust_lm("sdq_prosocial_c_14m ~ birth_yr_c", imp_0309_girls)
prosocial_14yr_SES_girls <- pool_robust_lm("sdq_prosocial_c_14m ~ birth_yr_c + income_decile_y_plus8 + edu_m + edu_f", imp_0309_girls)

#################### FDR ADJUSTMENT BY HYPOTHESIS FAMILY ####################

get_p <- function(res, term) res$p.value[res$term == term]

make_fdr <- function(models_h3, models_h4) {
  p_h3 <- sapply(models_h3, get_p, term = "birth_yr_c")
  p_h4 <- sapply(models_h4, get_p, term = "birth_yr_c:sex_birth")
  list(
    h3 = data.frame(model = names(models_h3), p_raw = p_h3, p_fdr = p.adjust(p_h3, "BH")),
    h4 = data.frame(model = names(models_h4), p_raw = p_h4, p_fdr = p.adjust(p_h4, "BH")))
}

fdr_results <- list(
  ASD = c(
    list(h1 = data.frame(model = "m1", p_raw = get_p(ASD_m1, "birth_yr_c"), p_fdr = get_p(ASD_m1, "birth_yr_c")),
         h2 = data.frame(model = "m2", p_raw = get_p(ASD_m2, "birth_yr_c"), p_fdr = get_p(ASD_m2, "birth_yr_c"))),
    make_fdr(
      models_h3 = list(m3_traits = ASD_m3_traits, m4_traits = ASD_m4_traits, m5_traits = ASD_m5_traits),
      models_h4 = list(m1_sex = ASD_m1_sex, m2_sex = ASD_m2_sex,
                       m3_traits_sex = ASD_m3_traits_sex, m4_traits_sex = ASD_m4_traits_sex,
                       m5_traits_sex = ASD_m5_traits_sex))),
  ADHD = c(
    list(h1 = data.frame(model = "m1", p_raw = get_p(ADHD_m1, "birth_yr_c"), p_fdr = get_p(ADHD_m1, "birth_yr_c")),
         h2 = data.frame(model = "m2", p_raw = get_p(ADHD_m2, "birth_yr_c"), p_fdr = get_p(ADHD_m2, "birth_yr_c"))),
    make_fdr(
      models_h3 = list(m3_traits = ADHD_m3_traits, m4_hyp_traits = ADHD_m4_hyp_traits,
                       m4_ina_traits = ADHD_m4_ina_traits, m5_traits = ADHD_m5_traits),
      models_h4 = list(m1_sex = ADHD_m1_sex, m2_sex = ADHD_m2_sex,
                       m3_traits_sex = ADHD_m3_traits_sex, m4_hyp_traits_sex = ADHD_m4_hyp_traits_sex,
                       m4_ina_traits_sex = ADHD_m4_ina_traits_sex, m5_traits_sex = ADHD_m5_traits_sex))))

fdr_results

saveRDS(
  list(
    models = mget(ls(pattern = "^(ASD|ADHD|func|ref|prosocial)_")),
    linearity = list(ASD = lin_ASD_m1, ADHD = lin_ADHD_m1),
    rs_p90 = rs_p90,
    rs_p95 = rs_p95,
    fdr = fdr_results),
  file = "output/model_results.rds")