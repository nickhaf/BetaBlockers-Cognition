library(tidyverse)
library(psych)
library(DHARMa)
library(MASS)
library(papaja)
library(glmmTMB)
library(sjPlot)

source("functions.R")

## This preps the data and makes it available in this report:
source(here::here("scripts", "1_data_prep.R"))


predictors_1 <- c(
  "bb_patient",
  "Alter",
  "Geschlecht",
  "education",
  "meds",
  "DG1",
  "DG2",
  "DG1:DG2"
)
predictors_2 <- c(
  "bb_patient",
  "MMSE",
  "Alter",
  "Geschlecht",
  "education",
  "meds"
)
predictors_3 <- c(
  "lipophilicity",
  "b1_selectivity",
  "lipophilicity:b1_selectivity",
  "Alter",
  "Geschlecht",
  "education",
  "meds",
  "DG1",
  "DG2",
  "DG1:DG2"
)
predictors_3 <- c(
  "lipophilicity",
  "b1_selectivity",
  "lipophilicity:b1_selectivity",
  "Alter",
  "Geschlecht",
  "education",
  "meds",
  "DG1",
  "DG2",
  "DG1:DG2"
)
predictors_4 <- c(
  "lipophilicity",
  "b1_selectivity",
  "lipophilicity:b1_selectivity",
  "Alter",
  "Geschlecht",
  "education",
  "meds",
  "MMSE"
)

predictor_sets <- list(
  "Cognitive Diagnosis" = predictors_1,
  "MMSE" = predictors_2,
  "Beta-Blocker Properties Cognitive Diagnosis" = predictors_3,
  "Beta-Blocker Properties MMSE" = predictors_4
)

dat_beta_properties <- dat_prepped |>
  filter(bb_patient == "bb")

## TMT A
formula_lm <- reformulate(predictors_1, response = "tmt_a_time_log")
tmta_a_log_mod <- lm(formula_lm, dat_prepped)
plot_lm_diagnostics(tmta_a_log_mod)
## Heteroscedastic. Use HC3

## TMT B
formula_lm <- reformulate(predictors_1, response = "tmt_b_time_log")
tmta_b_log_mod <- lm(formula_lm, dat_prepped)
plot_lm_diagnostics(tmta_b_log_mod)

## beta-blocker properties MMSE
formula_lm_2 <- reformulate(predictors_4, response = "tmt_b_time_log")
tmta_b_log_mod_2 <- lm(formula_lm_2, dat_beta_properties)
plot_lm_diagnostics(tmta_b_log_mod_2)
summary(tmta_b_log_mod_2)
lmtest::coeftest(
      tmta_b_log_mod_2,
      vcov. = sandwich::vcovHC(tmta_b_log_mod_2, type = "HC3")
    )

## Fluency S-Words
formula_s_words <- reformulate(predictors_4, response = "fluency_s_words")
fluency_s_words_model <- lm(formula_s_words, dat_beta_properties)
plot_lm_diagnostics(fluency_s_words_model)

fluency_s_words_nb <- MASS::glm.nb(
        formula_s_words,
        data = dat_beta_properties
      )

summary(fluency_s_words_nb)
