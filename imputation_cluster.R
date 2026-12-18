## Multiple imputation script ##
# Author: Johanne H. Pettersen

library(mice)
library(dplyr)

#Load data
load("impute_data.RData")

impute_data <- select(impute_data, -any_of("birth_yr_f"))

##  Methods and predictors
ini  <- mice(impute_data, maxit = 0)
meth <- ini$method; meth[meth != ""] <- "pmm"; meth[c("edu_m", "edu_f")] <- "polr"
pred <- ini$predictorMatrix
pred[, "birth_yr_c"] <- 1; pred["birth_yr_c", ] <- 0          # separates cohorts within merged strata

## Not imputed, not predictors: IDs, sex (constant within strata), sensitivity-only, respondents-only
excl <- c("ind_id", "m_id", "sex_birth", "year_birth", "stratum",
          "ASD_diag2x", "ADHD_diag2x", "childageyrs_first_dx_ASD_npr", "childageyrs_first_dx_ADHD_npr",
          "q8_age_yrs_c", "age_q14")
meth[excl] <- ""; pred[, excl] <- 0; pred[excl, ] <- 0

## Nested or overlapping variables: no mutual prediction
endorse <- c("ASD_label_8", "ADHD_label_hyp_8", "ADHD_label_ina_8")
pred[endorse, "ref_any_8"] <- 0 # endorsement includes reported referral
pred["ref_any_8", endorse] <- 0
pred["func_diff_any", "func_diff_alot"] <- pred["func_diff_alot", "func_diff_any"] <- 0

## RS-DBD total and subscales: no mutual prediction (collinear)
pred["rsdbd_adhd_c_8yr", c("rsdbd_ina_c_8yr", "rsdbd_hyp_c_8yr")] <- 0
pred[c("rsdbd_ina_c_8yr", "rsdbd_hyp_c_8yr"), "rsdbd_adhd_c_8yr"] <- 0
pred["rsdbd14", c("rsdbd_ina_c_14m", "rsdbd_hyp_c_14m")] <- 0
pred[c("rsdbd_ina_c_14m", "rsdbd_hyp_c_14m"), "rsdbd14"] <- 0
pred[, c("rsdbd_adhd_c_8yr", "rsdbd14")] <- 0   # totals imputed, but not used as predictors 

## Strata and per-stratum setup
strata <- split(impute_data, impute_data$stratum, drop = TRUE)

setup_stratum <- function(d) {      # variables <5% observed in a stratum: not imputed, not predictors
  drop <- intersect(names(d)[colMeans(!is.na(d)) < 0.05], names(meth))
  m <- meth; p <- pred
  m[drop] <- ""; p[, drop] <- 0
  list(method = m, pred = p)
}

##  % incomplete cases on main analysis variables (basis for m)
main_vars <- c("scq_8yr", "rsdbd_ina_c_8yr", "rsdbd_hyp_c_8yr", "func_diff_any",
               "ASD_label_8", "ADHD_label_hyp_8", "ADHD_label_ina_8", "ref_any_8")
round(mean(!complete.cases(impute_data[, main_vars])) * 100) #  69%
round(range(sapply(impute_data[, main_vars], function(x) mean(is.na(x)))) * 100, 1)

##  Test: one stratum, m = 2, 2 iterations
# s <- setup_stratum(strata[["1.2002-03"]])
# test <- mice(strata[["1.2002-03"]], m = 2, maxit = 2, method = s$method,
#               predictorMatrix = s$pred, print = TRUE, seed = 1)
# test$loggedEvents; colSums(is.na(complete(test, 1)))[s$method != ""]
# 
# test2 <- lapply(c("1.2002-03", "0.2004"), function(s) {
#   st <- setup_stratum(strata[[s]])
#   mice(strata[[s]], m = 2, maxit = 2, method = st$method,
#        predictorMatrix = st$pred, print = FALSE, seed = 1)
# })
# test_imp <- Reduce(rbind, test2)
# table(complete(test_imp, "long")$.imp)   # 2 imputations, N = both strata combined

## Imputation: m = 70 (69% incomplete cases), 20 iterations
imp_list <- lapply(seq_along(strata), function(i) {
  s <- setup_stratum(strata[[i]])
  mice(strata[[i]], m = 70, maxit = 20, method = s$method,
       predictorMatrix = s$pred, print = FALSE, seed = 471 + i)
})
names(imp_list) <- names(strata)
saveRDS(imp_list, "imp_list_2002_2009_v2.rds")

##  Stack strata
imp <- Reduce(rbind, imp_list)
saveRDS(imp, "imputed_data_2002_2009_v2.rds")

