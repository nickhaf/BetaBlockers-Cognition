library(tidyverse)
library(psych)

source("functions.R")

dat <- readxl::read_excel(here::here("data", "gs_data_v03.xlsx"))
str(dat)

describe(dat)


## TMT sensitivity analysis: code 999 ("Test nicht möglich") and times above
## the maximum are set to the maximum time. This has to happen before 999 is
## set to NA below. 999 lies above both maximum times, so capping covers it.
tmt_max_time <- c(tmt_a = 180, tmt_b = 300)

dat_na_removed <- dat %>%
  mutate(
    tmt_a_time_capped = pmin(as.numeric(`TMT-A, Zeit`), tmt_max_time[["tmt_a"]]),
    tmt_b_time_capped = pmin(as.numeric(`TMT-B, Zeit`), tmt_max_time[["tmt_b"]])
  ) %>%
  mutate(across(where(is.numeric), ~ na_if(.x, 999)))

dat_prepped <- dat_na_removed |>
  rename(
    education = `Bildung G`,
    meds = `Anzahl Medikamente`,
    cci_mod = `CCI MOD`
  ) |>
  mutate(
    bb_patient = factor(
      Hypertonie,
      levels = c(1, 2),
      labels = c("bb", "no_bb")
    ),
    tmt_a_time = as.numeric(`TMT-A, Zeit`),
    tmt_b_time = as.numeric(`TMT-B, Zeit`),
    tmt_a_time_log = log(tmt_a_time),
    tmt_b_time_log = log(tmt_b_time),
    tmt_a_time_capped_log = log(tmt_a_time_capped),
    tmt_b_time_capped_log = log(tmt_b_time_capped),
    lipophilicity = as.numeric(`BB lipophilicity`),
    ## per 10 units, so estimates and CIs are on the reported scale
    b1_selectivity_10 = as.numeric(`BB B1-selectivity`) / 10,
    DG2 = case_when(is.na(DG2) ~ "noDEP", TRUE ~ "DEP"),
    fluency_tiere = `Fluency Tiere = Tiere-15 + -30 + -45 + -60`,
    fluency_s_words = `Fluency S-Wörter S15+ -30 + -45 + -60`,
    boston_naming = `Boston Naming Test = Baum + alles bis einschließlich Dominosteine`,
    figuren_abrufen = `Figuren Abrufen = Kreis1 + alles bis Würfel4 (Spalten GT bis HD)`,
    wordlist_learn = `Wortliste lernen = Butter + alles bis einschließlich Brief (Spalte EZ vor Intru1)`,
    wordlist_recall = `Wortliste Abrufen = Butter + alles bis Motor (Spalten FO bis FX)`,
    wordlist_recognition = `Wortliste Rekognition = RN-Kirche + alles bis RP-Motor`,
    MMSE = `MMSE = Jahr + alles bis einschließlich Abzeichnen`,
    viso = `Visokonstruktion = Kreis1 + alles bis Würfel4`, 
  ) |>
  mutate(bb_patient = relevel(bb_patient, ref = "no_bb")) |> 
  ## Recode
  mutate(
    education = case_when(
      Pseudonym == 233 ~ 8,
      Pseudonym == 524 ~ 13,
      TRUE ~ education
    ), 
    meds = case_when(
      Pseudonym == 110 ~ 2, 
      TRUE ~ meds
    ),
    Antihypertensiva = case_when(
     Pseudonym == 143 ~ 3, 
     TRUE ~ Antihypertensiva  
    )
  )

describe(dat_prepped)
