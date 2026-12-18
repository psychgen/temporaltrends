## This script will prepare the dataset for analyses ##
# Author: Johanne H. Pettersen

library(tidyverse)

# combine dignosis, pred_med and covs datasets

load("file_path/diagnosis.Rdata")
load("file_path/covs.Rdata")
load("file_path/pred_fullsample.Rdata")

# prep dataset for imputation
covariates <- covariates%>%
  mutate(edu_m = case_when(
           edu_group_m == "Low education" ~ 0,
           edu_group_m == "Medium education" ~ 1,
           edu_group_m == "High education" ~ 2),
         edu_f = case_when(
           edu_group_f == "Low education" ~ 0,
           edu_group_f == "Medium education" ~ 1,
           edu_group_f == "High education" ~ 2),
         sex_birth = case_when(
           sex_birth == 1 ~ 0,
           sex_birth == 2 ~ 1),
         income_decile_y_plus8 = na_if(income_decile_y_plus8, NaN)) %>%
  select(ID, year_birth, sex_birth, m_id, f_id, mothers_age, edu_m, edu_f, income_decile_y_plus8)

# merge together datasets
data <- dataset_pred %>%
  left_join(covariates)%>%
  left_join(diagnosis)%>%
  filter(!is.na(sex_birth)) # remove those missing sex

# rescale and recode variables (full birth year range)
data_prep <- data %>%
  mutate(birth_yr_c = year_birth - 2005,                    # centered
         birth_yr_f = factor(year_birth),
         q8_age_yrs_c = (AGE_RETURN_MTHS_Q8AAR - 96) / 12) %>% # centered at age 8
  mutate(age_q14 = case_when(
    age_years == 14 ~ 0L,
    age_years == 15 ~ 1L,
    age_years >= 16 ~ 2L))

# diagnosis = 1 only if first diagnosis by the end of the calendar year the child turns 16
# (age = diagnosis year - birth year; NPR ends 2025, so the 2009 cohort is fully covered);
# later diagnoses coded 0. Everyone is kept in one sample.

data_prep <- data_prep %>%
  mutate(ASD_diag = if_else(ASD_diag == 1 & childageyrs_first_dx_ASD_npr <= 16, 1L, 0L, missing = 0L),
         ADHD_diag = if_else(ADHD_diag == 1 & childageyrs_first_dx_ADHD_npr <= 16, 1L, 0L, missing = 0L))%>%
  mutate(ASD_diag2x  = if_else(ASD_diag  == 1 & ASD_diag2x  == 1, 1L, 0L),
         ADHD_diag2x = if_else(ADHD_diag == 1 & ADHD_diag2x == 1, 1L, 0L))

# full sample (1999-2009): non-imputed sensitivity analysis of diagnosis models
data_full <- data_prep
save(data_full, file = "data/data_full_notimputed.Rdata")

# primary sample (2002-2009): goes into the imputation
data_toimpute <- data_prep %>% filter(year_birth %in% 2002:2009)
save(data_toimpute, file = "data/data_toimpute.Rdata")

