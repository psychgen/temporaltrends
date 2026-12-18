## Multiple imputation script ##
# Author: Johanne H. Pettersen

library(tidyverse)
library(mice)

load("file_path/data_toimpute.Rdata")

##### CHECK DATA ##############################################################

## Overview: classes, sample, duplicates
glimpse(data_toimpute)
table(data_toimpute$year_birth, useNA = "ifany")        
table(data_toimpute$sex_birth, useNA = "ifany")          
sum(duplicated(data_toimpute$ind_id))                    

## Missingness per variable (overall and by birth year)
data_toimpute %>% summarise(across(everything(), ~ round(mean(is.na(.x)) * 100, 1))) %>%
  pivot_longer(everything(), names_to = "var", values_to = "pct_missing") %>%
  arrange(desc(pct_missing)) %>% print(n = Inf)

data_toimpute %>% group_by(year_birth) %>%
  summarise(across(everything(), ~ round(mean(is.na(.x)) * 100))) %>% View()

scales <- c("cbcl_adhd_c_18m", "cbcl_adhd_c_3yr", "cbcl_adhd_c_5yr",
            "rsdbd_adhd_c_8yr", "rsdbd_ina_c_8yr", "rsdbd_hyp_c_8yr",
            "rsdbd14","rsdbd_ina_c_14m", "rsdbd_hyp_c_14m",
            "scq_3yr", "scq_8yr", 
            "sdq_prosocial_c_3yr", "sdq_prosocial_c_14m",
            "mchat_full_c_18m",
            "func_diff_any", "func_diff_alot",
            "ASD_label_8", "ADHD_label_hyp_8", "ADHD_label_ina_8", "ref_any_8")

data_toimpute %>%
  group_by(year_birth) %>%
  summarise(n = n(), across(all_of(scales), ~ round(mean(!is.na(.x)) * 100))) %>%
  pivot_longer(-c(year_birth, n), names_to = "scale", values_to = "pct_observed") %>%
  pivot_wider(names_from = year_birth, values_from = pct_observed) %>%
  print(n = Inf)

## Score ranges
data_toimpute %>%
  select(where(is.numeric), -any_of(c("m_id", "ind_id", "year_birth", "birth_yr_c"))) %>%
  summary()

## Diagnoses: complete and consistent
table(data_toimpute$ASD_diag, useNA = "ifany")
table(data_toimpute$ADHD_diag, useNA = "ifany")
table(data_toimpute$ASD_diag2x, data_toimpute$ASD_diag, useNA = "ifany")    # 2x = 1 only if diag = 1
table(data_toimpute$ADHD_diag2x, data_toimpute$ADHD_diag, useNA = "ifany")

## Nested variables consistent before imputation
with(data_toimpute, table(func_diff_any, func_diff_alot, useNA = "ifany")) # alot = 1 -> any = 1
with(data_toimpute, table(ASD_label_8, ref_any_8, useNA = "ifany")) # overlap, not nested

## sparse categories per stratum
data_toimpute <- data_toimpute %>%
  mutate(stratum = interaction(
    sex_birth,
    case_when(year_birth %in% 2002:2003 ~ "2002-03",
              year_birth %in% 2008:2009 ~ "2008-09",
              TRUE ~ as.character(year_birth)),
    drop = TRUE))

bin_vars <- c("ASD_label_8", "ADHD_label_hyp_8", "ADHD_label_ina_8", "ref_any_8",
              "func_diff_any", "func_diff_alot")

data_toimpute %>%
  group_by(stratum) %>%
  summarise(across(all_of(bin_vars), ~ sum(.x == 1, na.rm = TRUE))) %>%
  print(n = Inf)

## Prepare data for imputation

impute_data <- data_toimpute %>%
  select(-c(dx_recipient, date_first_dx_ASD_npr, date_first_dx_ADHD_npr,
            f_id, NN365_raw, NN365))

impute_data <- impute_data %>%
  mutate(across(c(func_diff_any, func_diff_alot,
                  ASD_label_8, ADHD_label_hyp_8, ADHD_label_ina_8, ref_any_8),
                ~ factor(.)))

impute_data <- impute_data %>%
  mutate(
    edu_m = factor(edu_m, ordered = TRUE),
    edu_f = factor(edu_f, ordered = TRUE))

save(impute_data, file = "data/impute_data.RData")
