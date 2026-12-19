## Model specifications and outcome definitions ------------------------------
##
## Each model spec defines one predictor set. `bb_only = TRUE` restricts the
## data to beta-blocker users (needed for the beta-blocker property models).
## The preregistered covariate set replaces `cci_mod` with the number of
## medications (`meds`).

swap_cci_for_meds <- function(preds) {
  replace(preds, preds == "cci_mod", "meds")
}

demographics <- c("Alter", "Geschlecht", "education")
antihypertensives <- c("Antihypertensiva")

## Main predictor sets (with CCImod)
preds_bb_A   <- c("bb_patient", demographics, "cci_mod", "DG1", "DG2")
preds_bb_B   <- c("bb_patient", "MMSE", demographics, "cci_mod", "DG2")
preds_bb_C   <- c("bb_patient", demographics, "cci_mod", "DG2")

preds_prop_A <- c("lipophilicity", "b1_selectivity_10", demographics, "cci_mod", "DG1", "DG2")
preds_prop_B <- c("lipophilicity", "b1_selectivity_10", demographics, "cci_mod", "MMSE", "DG2")
preds_prop_C <- c("lipophilicity", "b1_selectivity_10", demographics, "cci_mod", "DG2")

model_specs <- list(
  ## Beta-blocker users vs. non-users --------------------------------------
  bb_A_main   = list(label = "BB vs. no BB | A | Main",          preds = preds_bb_A,                          bb_only = FALSE),
  bb_A_prereg = list(label = "BB vs. no BB | A | Preregistered", preds = swap_cci_for_meds(preds_bb_A),       bb_only = FALSE),
  bb_A_sens   = list(label = "BB vs. no BB | A | Sensitivity",   preds = c(preds_bb_A, antihypertensives),    bb_only = FALSE),

  bb_B_main   = list(label = "BB vs. no BB | B | Main",          preds = preds_bb_B,                          bb_only = FALSE),
  bb_B_prereg = list(label = "BB vs. no BB | B | Preregistered", preds = swap_cci_for_meds(preds_bb_B),       bb_only = FALSE),
  bb_B_sens   = list(label = "BB vs. no BB | B | Sensitivity",   preds = c(preds_bb_B, antihypertensives),    bb_only = FALSE),

  bb_C_main   = list(label = "BB vs. no BB | C | Main",          preds = preds_bb_C,                          bb_only = FALSE),
  bb_C_prereg = list(label = "BB vs. no BB | C | Preregistered", preds = swap_cci_for_meds(preds_bb_C),       bb_only = FALSE),
  bb_C_sens   = list(label = "BB vs. no BB | C | Sensitivity",   preds = c(preds_bb_C, antihypertensives),    bb_only = FALSE),

  ## Beta-blocker properties among users -----------------------------------
  prop_A_main   = list(label = "BB properties | A | Main",          preds = preds_prop_A,                    bb_only = TRUE),
  prop_A_prereg = list(label = "BB properties | A | Preregistered", preds = swap_cci_for_meds(preds_prop_A), bb_only = TRUE),

  prop_B_main   = list(label = "BB properties | B | Main",          preds = preds_prop_B,                    bb_only = TRUE),
  prop_B_prereg = list(label = "BB properties | B | Preregistered", preds = swap_cci_for_meds(preds_prop_B), bb_only = TRUE),

  prop_C_main   = list(label = "BB properties | C | Main",          preds = preds_prop_C,                    bb_only = TRUE),
  prop_C_prereg = list(label = "BB properties | C | Preregistered", preds = swap_cci_for_meds(preds_prop_C), bb_only = TRUE)
)


## Outcomes ---------------------------------------------------------------

outcomes_cerad <- tibble::tribble(
  ~title                 , ~var                   , ~log_var         , ~models                  , ~max_score , ~final_model    ,
  "TMT A"                , "tmt_a_time"           , "tmt_a_time_log" , list(c("lm", "log_lm"))  , NA         , "log_lm_robust" ,
  "TMT B"                , "tmt_b_time"           , "tmt_b_time_log" , list(c("lm", "log_lm"))  , NA         , "log_lm_robust" ,
  "Fluency Tiere"        , "fluency_tiere"        , NA               , list(c("lm", "nb"))      , NA         , "nb"            ,
  "Fluency S-Words"      , "fluency_s_words"      , NA               , list(c("lm", "nb"))      , NA         , "nb"            ,
  "Boston Naming Test"   , "boston_naming"        , NA               , list(c("lm", "betabin")) ,         15 , "betabin"       ,
  "Figuren Abrufen"      , "figuren_abrufen"      , NA               , list(c("lm"))            , NA         , "lm"            ,
  "Wordlist Learning"    , "wordlist_learn"       , NA               , list(c("lm"))            , NA         , "lm"            ,
  "Wordlist Recall"      , "wordlist_recall"      , NA               , list(c("lm", "betabin")) ,         10 , "betabin"       ,
  "Wordlist Recognition" , "wordlist_recognition" , NA               , list(c("lm", "betabin")) ,         20 , "betabin"       ,
  "Visokonstruktion"     , "viso"                 , NA               , list(c("lm"))            ,         11 , "lm_robust"
)

outcomes_attention <- tibble::tribble(
  ~title,                 ~var,    ~log_var, ~models,          ~max_score,  ~final_model,
  "Digit Span forward",   "ZV",    NA,       list(c("lm")),    NA,          "lm",
  "Digit Span backward",  "ZR",    NA,       list(c("lm")),    NA,          "lm",
  "LPS50, Subtest 3",     "LPS3",  NA,       list(c("lm")),    NA,          "lm"
)

## Outcome domains as they appear under every model spec.
## `bh_family = TRUE` puts the domain's outcomes into the BH family of a model:
## within each model spec, p-values are BH-adjusted jointly over all outcomes
## of these domains (10 CERAD + Digit Span forward/backward + LPS3 = 13),
## separately for each predictor of interest (bb_patient; lipophilicity and
## b1_selectivity_10 each form their own family).
outcome_domains <- list(
  cerad     = list(title = "CERAD",                      outcomes = outcomes_cerad,     bh_family = TRUE),
  attention = list(title = "Additional Cognitive Tests", outcomes = outcomes_attention, bh_family = TRUE)
)


## Sensitivity analyses -----------------------------------------------------

## TMT: code 999 ("test not possible") and times above the maximum set to the
## maximum time (variables created in scripts/1_data_prep.R). Same model as the
## main analysis (log time, HC3). Only the capped TMT outcomes are rendered;
## for the BH correction their p-values replace the conventional TMT p-values
## of the main analysis (see chapters/5_sensitivity_tmt.qmd), so the family
## stays at 13 cognitive outcomes per model.

outcomes_tmt_capped <- tibble::tribble(
  ~title                    , ~var                , ~log_var                , ~models            , ~max_score , ~final_model    ,
  "TMT A (maximum 180 s)"   , "tmt_a_time_capped" , "tmt_a_time_capped_log" , list(c("log_lm")) , NA         , "log_lm_robust" ,
  "TMT B (maximum 300 s)"   , "tmt_b_time_capped" , "tmt_b_time_capped_log" , list(c("log_lm")) , NA         , "log_lm_robust"
)

sensitivity_domains <- list(
  tmt = list(title = "TMT with maximum times", outcomes = outcomes_tmt_capped, bh_family = FALSE)
)
