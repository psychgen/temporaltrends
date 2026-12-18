## This script will prepare the predictor and other variables ##
# Author: Johanne H. Pettersen

# load in relevant packages
library(phenotools)
library(dplyr)
library(haven)
library(foreign)
library(stringr)
library(tidyverse)
library(foreign)

phenovars <- available_variables(source = c("moba"))

phenotools_data <- curate_dataset(variables_required=c("scq_full_c_3yr","scq_full_c_8yr","mchat_full_c_18m","rsdbd_adhd_c_8yr", "rsdbd_ina_c_8yr", "rsdbd_hyp_c_8yr","cbcl_adhd_c_18m", 
                                                       "cbcl_adhd_c_3yr","cbcl_adhd_c_5yr", "sdq_prosocial_c_3yr","sdq_prosocial_c_14m","rsdbd_ina_c_14m",
                                                       "rsdbd_hyp_c_14m","NN365"),
                         return_items = T, out_format="list") 

phenotools_data_moba <- phenotools_data$moba

traits_scales <- phenotools_data_moba$scales

traits <- traits_scales %>%
  left_join(traits_items)

###############################################################################################################################
# 3 year questionnaire: SCQ 
## SCQ - calculated based on scoring manual

Q3yr <- read.spss("file_path", to.data.frame = TRUE)%>%
  select(ID, GG255:GG294)

item_vars <- c(paste0("GG", 257:274), # items 2-19
               "GG256",               # item 20
               paste0("GG", 275:294)) # items 21-40
names(item_vars) <- paste0("item", 2:40)

items_2_40 <- unname(item_vars)
items_8_40 <- unname(item_vars[paste0("item", 8:40)])
yes_scores <- unname(item_vars[paste0("item", c(3:8, 10:18))]) # GG258-GG263, GG265-GG273

# Step 1: score each item 0/1 ("More than 1 check box filled in" becomes NA)

score_item <- function(x, yes_is_1) {
  x <- as.character(x)
  case_when(
    x == "Yes" & yes_is_1 ~ 1,
    x == "No" & yes_is_1 ~ 0,
    x == "Yes" & !yes_is_1 ~ 0,
    x == "No" & !yes_is_1 ~ 1,
    TRUE ~ NA_real_)
}

scq3 <- Q3yr %>%
  mutate(across(all_of(items_2_40), ~ score_item(.x, cur_column() %in% yes_scores)))

# Step 2: phrase speech from item 1 (missing = treated as having phrase speech)
scq3 <- scq3 %>%
  mutate(phrase_speech = case_when(
    as.character(GG255) == "No" ~ FALSE,
    TRUE ~ TRUE))

# Step 3: number of answered items and mean score over the applicable items
scq3 <- scq3 %>%
  mutate(
    n_answered_39 = rowSums(!is.na(across(all_of(items_2_40)))),
    n_answered_33 = rowSums(!is.na(across(all_of(items_8_40)))),
    mean_39 = rowMeans(across(all_of(items_2_40)), na.rm = TRUE),
    mean_33 = rowMeans(across(all_of(items_8_40)), na.rm = TRUE))

# Step 4: prorated score if at least half of the applicable items are answered

scq3 <- scq3 %>%
  mutate(scq_3yr = case_when(
    phrase_speech & n_answered_39 >= 0.5 * 39 ~ mean_39 * 39, # range 0-39
    !phrase_speech & n_answered_33 >= 0.5 * 33 ~ mean_33 * 33, # range 0-33
    TRUE ~ NA_real_)) %>%
  select(PREG_ID_2306, BARN_NR, phrase_speech, scq_3yr)

###############################################################################################################################
# 8 year questionnaire: 

Q8yrs <- read.spss("file_path", to.data.frame = TRUE)%>%
  select(ID, age_return ,NN365,NN150:NN189 ,NN388:NN396, NN36:NN63)

## SCQ - calculated based on scoring manual
# Item numbers: NN150 = item 1, NN151 = item 2, ..., NN189 = item 40
items_2_40 <- paste0("NN", 151:189) # 39 items, children with phrase speech
items_8_40 <- paste0("NN", 157:189) # 33 items, children without phrase speech

# Items where "Yes" scores 1 (items 3-8 and 10-18); for all other items, "No" scores 1
yes_scores <- paste0("NN", c(152:157, 159:167))

# Step 1: score each item 0/1 ("More than 1 check box filled in" becomes NA)
score_item <- function(x, yes_is_1) {
  x <- as.character(x)
  case_when(
    x == "Yes" & yes_is_1 ~ 1,
    x == "No" & yes_is_1 ~ 0,
    x == "Yes" & !yes_is_1 ~ 0,
    x == "No" & !yes_is_1 ~ 1,
    TRUE ~ NA_real_)
}

scq <- Q8yrs %>%
  select(PREG_ID_2306, BARN_NR,NN150:NN189)%>%
  mutate(across(all_of(items_2_40), ~ score_item(.x, cur_column() %in% yes_scores)))

# Step 2: phrase speech from item 1 (missing = treated as having phrase speech)

scq <- scq %>%
  mutate(phrase_speech = case_when(
    as.character(NN150) == "No" ~ FALSE,
    TRUE ~ TRUE)) # "Yes", missing or multiple boxes ticked

################################################################################
# Step 3: number of answered items and mean score over the applicable items

scq <- scq %>%
  mutate(
    n_answered_39 = rowSums(!is.na(across(all_of(items_2_40)))),
    n_answered_33 = rowSums(!is.na(across(all_of(items_8_40)))),
    mean_39 = rowMeans(across(all_of(items_2_40)), na.rm = TRUE),
    mean_33 = rowMeans(across(all_of(items_8_40)), na.rm = TRUE))

################################################################################
# Step 4: prorated score if enough items are answered

scq8 <- scq %>%
  mutate(scq_8yr = case_when(
    phrase_speech & n_answered_39 >= 20 ~ mean_39 * 39, # range 0-39
    !phrase_speech & n_answered_33 >= 17 ~ mean_33 * 33, # range 0-33
    TRUE ~ NA_real_)) %>%
  select(PREG_ID_2306, BARN_NR, phrase_speech, scq_8yr)

################################################################################
# Checks

table(Q8yrs$NN150, useNA = "always") # phrase speech answers, incl. missing
table(scq8$phrase_speech) # verbal vs nonverbal after scoring
summary(scq8$scq_8yr) # range and missing
sum(is.na(scq8$scq_8yr)) # children without a valid score
mean(scq8$scq_8yr >= 11, na.rm = TRUE) # share at or above 11
mean(scq8$scq_8yr >= 15, na.rm = TRUE) # share at or above 15

scq8 <- scq8 %>%
  select(-phrase_speech)

## Functional impairment (8 years)
## Items adapted from the SDQ impact supplement (only in questionnaire version C)

problem_vars <- paste0("NN", 388:392)  # screener: concentration, behaviour, emotions, getting along, language
impact_vars  <- paste0("NN", 393:396)  # distress + impact at home, with friends, at school

functional_difficulties <- Q8yrs %>%
  select(ID, age_return,
         all_of(c(problem_vars, impact_vars))) %>%
  mutate(across(all_of(c(problem_vars, impact_vars)),
                ~ na_if(trimws(as.character(.x)), "More than 1 check box filled in")))%>%
  mutate(any_problem = case_when(
    if_any(all_of(problem_vars), ~ .x %in% "Yes") ~ 1L,
    if_all(all_of(problem_vars), ~ .x %in% "No")  ~ 0L,
    TRUE ~ NA_integer_),
    n_impact_answered = rowSums(across(all_of(impact_vars), ~ !is.na(.x))),
    
    # Version 1: at least "a little" distress or impact in any domain
    func_diff_any = case_when(
      any_problem == 0L ~ 0L,                                                  # SDQ: no difficulties -> 0
      if_any(all_of(impact_vars), ~ .x %in% c("Yes, a little", "Yes, a lot")) ~ 1L,
      any_problem == 1L & n_impact_answered == length(impact_vars)            ~ 0L,
      TRUE ~ NA_integer_),
    
    # Version 2: "a lot" of distress or impact in any domain (closer to SDQ scoring)
    func_diff_alot = case_when(
      any_problem == 0L                                                       ~ 0L,
      if_any(all_of(impact_vars), ~ .x %in% "Yes, a lot")                     ~ 1L,
      any_problem == 1L & n_impact_answered == length(impact_vars)            ~ 0L,
      TRUE ~ NA_integer_))

functional_difficulties <- functional_difficulties %>%
  select(ID, age_return,func_diff_any, func_diff_alot) 

# Autism and ADHD maternal endorsement and referral (8 yrs)

label_ref_8 <- Q8yrs %>%
  select(ID, NN36:NN63) %>%
  mutate(across(NN36:NN63, ~ na_if(as.character(.x), "More than 1 check box filled in"))) %>%
  mutate(
    # Maternal endorsement: 1 = yes currently or in the past, 0 = "No" ticked, else NA
    ASD_label_8 = case_when(NN53 == 1 | NN54 == 1 ~ 1L, NN52 == 1 ~ 0L),
    ADHD_label_hyp_8 = case_when(NN45 == 1 | NN46 == 1 ~ 1L, NN44 == 1 ~ 0L),
    ADHD_label_ina_8 = case_when(NN49 == 1 | NN50 == 1 ~ 1L, NN48 == 1 ~ 0L),
    
    # Referral per row: 1 = referred, 0 = any box ticked and not referred (missing referral = 0), NA = row blank
    ref_mot = case_when(NN39 == "Yes" ~ 1L, if_any(NN36:NN38, ~ .x == 1) ~ 0L),
    ref_lan = case_when(NN43 == "Yes" ~ 1L, if_any(NN40:NN42, ~ .x == 1) ~ 0L),
    ref_hyp = case_when(NN47 == "Yes" ~ 1L, if_any(NN44:NN46, ~ .x == 1) ~ 0L),
    ref_ina = case_when(NN51 == "Yes" ~ 1L, if_any(NN48:NN50, ~ .x == 1) ~ 0L),
    ref_asd = case_when(NN55 == "Yes" ~ 1L, if_any(NN52:NN54, ~ .x == 1) ~ 0L),
    ref_beh = case_when(NN59 == "Yes" ~ 1L, if_any(NN56:NN58, ~ .x == 1) ~ 0L),
    ref_emo = case_when(NN63 == "Yes" ~ 1L, if_any(NN60:NN62, ~ .x == 1) ~ 0L),
    
    # Referral for any of the 7 conditions
    ref_any_8 = case_when(if_any(starts_with("ref_"), ~ .x == 1) ~ 1L,
                          if_any(starts_with("ref_"), ~ .x == 0) ~ 0L)) %>%
  select(ID, ASD_label_8, ADHD_label_hyp_8, ADHD_label_ina_8, ref_any_8) 

# prosocial subscale (SDQ) - age 14 - mother report

Q14 <- read.spss("N:/durable/data/MoBaPhenoData/PDB2306_MoBa_v12/SPSS/PDB2306_Q14yM_v12.sav", to.data.frame = TRUE)%>%
  select(ID, M_ID, UM152:UM169, age_years)

# RSDBD age 14
RSDBD_14 <- Q14 %>%
  mutate(across(UM152:UM169,
                ~ case_when(
                  . == "ALDRI/SJELDEN" ~ 0, 
                  . == "NOEN GANGER" ~ 1,
                  . == "OFTE" ~ 2,
                  . == "VELDIG OFTE" ~ 3,
                  TRUE ~ NA),
                .names = "{.col}_recoded"),
         n_answered = rowSums(!is.na(across(UM152_recoded:UM169_recoded))),
         rsdbd14 = ifelse(n_answered >= 9, 
                            (rowSums(across(UM152_recoded:UM169_recoded), na.rm = TRUE) / n_answered) * 18, NA))%>%
  select(-(starts_with("UM")), -n_answered)

dataset_pred <- traits %>%
  left_join(scq3) %>%
  left_join(scq8) %>%
  left_join(functional_difficulties)%>%
  left_join(label_ref_8) %>%
  left_join(RSDBD_14)

save(dataset_pred, file = "data/pred_fullsample.Rdata")
