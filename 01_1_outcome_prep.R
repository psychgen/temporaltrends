## This script will prepare the outcome variable and birth year for neurodev trends paper ##
# Author: Johanne H. Pettersen

# load in relevant packages
library(phenotools)
library(dplyr)
library(readr)
library(haven)
library(tidyverse)

# retreive diagnoses from NPR using phenotools

phenovars <- available_variables(source = c("npr"))

# ASD children
#F-code: F840 F841 F843 F845 F848 F849
ASD <- curate_dataset(variables_required = list(npr=c("F840","F841","F843","F845","F848","F849")),
                      dx_recipient = "child",
                      return_items=T,
                      out_format = "merged_df",
                      exclusions = NULL,
                      recursive = F,
                      group_all = T,
                      dx_groupname = "ASD",
                      linkage_file_root_dir = "file_path")

diagnosis_ASD <- ASD %>%
  mutate(ASD_diag = case_when(
    received_dx_ASD_npr == "yes" ~ 1,
    TRUE ~ 0),
    ASD_diag2x = case_when(
      received_dx_2x_ASD_npr == "yes" ~ 1,
      TRUE ~ 0))%>%
  select(-c(received_dx_ASD_npr, received_dx_2x_ASD_npr))

# ADHD children
#F-code: F90.0 F90.1 F90.8 F90.9 (use 1x for main and 2x as a sensitivity check?)
ADHD <- curate_dataset(variables_required = list(npr=c("F900","F901","F908","F909")),
                       dx_recipient = "child",
                       return_items=T,
                       out_format = "merged_df",
                       exclusions = NULL,
                       recursive = F,
                       group_all = T,
                       dx_groupname = "ADHD",
                       linkage_file_root_dir = "file_path")

diagnosis_ADHD <- ADHD %>%
  mutate(ADHD_diag = case_when(
    received_dx_ADHD_npr == "yes" ~ 1,
    TRUE ~ 0),
         ADHD_diag2x = case_when(
      received_dx_2x_ADHD_npr == "yes" ~ 1,
      TRUE ~ 0))%>%
  select(-c(received_dx_ADHD_npr, received_dx_2x_ADHD_npr))

diagnosis <- diagnosis_ASD %>%
  full_join(diagnosis_ADHD)

save(diagnosis, file = "data/diagnosis.Rdata")




