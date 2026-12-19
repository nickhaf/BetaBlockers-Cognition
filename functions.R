plot_lm_diagnostics <- function(model) {
  if (!inherits(model, "lm")) {
    stop("Model must be of class 'lm'")
  }

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))

  par(mfrow = c(2, 2))

  plot(model, which = 1)
  plot(model, which = 2)
  plot(model, which = 3)
  plot(model, which = 5)
}


extract_p_table <- function(model, term_pattern, robust = FALSE) {
  ## 95% CIs use the same standard errors and distribution as the test
  if (inherits(model, "glmmTMB")) {
    ## Wald CI
    tab <- broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE)
  } else if (robust && inherits(model, "lm")) {
    ## HC3 standard errors, t distribution
    vcov_hc3 <- sandwich::vcovHC(model, type = "HC3")
    ci <- lmtest::coefci(model, vcov. = vcov_hc3)
    tab <- lmtest::coeftest(model, vcov. = vcov_hc3) |>
      broom::tidy() |>
      dplyr::mutate(conf.low = unname(ci[term, 1]), conf.high = unname(ci[term, 2]))
  } else {
    ## t distribution for lm, Wald (z) for GLMs such as the negative binomial
    ci <- if (inherits(model, "glm")) stats::confint.default(model) else stats::confint(model)
    tab <- broom::tidy(model) |>
      dplyr::mutate(conf.low = unname(ci[term, 1]), conf.high = unname(ci[term, 2]))
  }

  tab |>
    dplyr::filter(grepl(term_pattern, term)) |>
    dplyr::select(
      term,
      estimate,
      std.error,
      statistic,
      p.value,
      conf.low,
      conf.high
    ) |>
    dplyr::rename(
      p_value = p.value
    )
}

render_outcome <- function(
  dat,
  preds,
  spec_name,
  title,
  var,
  log_var,
  models,
  max_score,
  final_model,
  level = 5
) {
  ## `level`: heading level of the outcome tab; model tabs are one level deeper.
  h_outcome <- strrep("#", level)
  h_model <- strrep("#", level + 1)

  cat("\n", h_outcome, " ", title, "\n\n", sep = "")
  cat("::: {.panel-tabset}\n\n")

  dat_mod <- dat
  result_model <- NULL

  if ("lm" %in% unlist(models)) {
    formula_lm <- reformulate(preds, response = var)

    cat(h_model, " Linear Regression\n\n", sep = "")
    print(formula_lm)

    mod_lm <- lm(formula_lm, data = dat_mod)

    if (final_model %in% c("lm", "lm_robust")) {
      result_model <- mod_lm
    }

    plot_lm_diagnostics(mod_lm)
    cat("\n\n")
  }

  if ("log_lm" %in% unlist(models) && !is.na(log_var)) {
    formula_lm_log <- reformulate(preds, response = log_var)

    cat(h_model, " Linear Regression log\n\n", sep = "")
    print(formula_lm_log)

    mod_lm_log <- lm(formula_lm_log, data = dat_mod)

    if (final_model %in% c("log_lm", "log_lm_robust")) {
      result_model <- mod_lm_log
    }

    plot_lm_diagnostics(mod_lm_log)
    cat("\n\n")
  }

  if ("gamma" %in% unlist(models)) {
    formula_gamma <- reformulate(preds, response = var)

    cat(h_model, " Gamma GLM\n\n", sep = "")
    print(formula_gamma)

    mod_gamma <- glm(
      formula_gamma,
      family = Gamma(link = "log"),
      data = dat_mod
    )

    if (final_model == "gamma") {
      result_model <- mod_gamma
    }

    simout <- DHARMa::simulateResiduals(mod_gamma, n = 250)
    plot(simout)
    cat("\n\n")
  }

  if ("nb" %in% unlist(models)) {
    formula_nb <- reformulate(preds, response = var)

    cat(h_model, " Negative Binomial\n\n", sep = "")
    print(formula_nb)

    mod_nb <- MASS::glm.nb(
      formula_nb,
      data = dat_mod
    )

    if (final_model == "nb") {
      result_model <- mod_nb
    }

    simout <- DHARMa::simulateResiduals(mod_nb, n = 250)
    plot(simout)
    cat("\n\n")
  }

  if ("binom" %in% unlist(models)) {
    form_binom <- as.formula(
      paste(
        "cbind(", var, ", ", max_score, " - ", var, ") ~ ",
        paste(preds, collapse = " + ")
      )
    )

    cat(h_model, " Binomial GLM\n\n", sep = "")
    print(form_binom)

    mod_binom <- glm(
      form_binom,
      family = binomial(link = "logit"),
      data = dat_mod
    )

    if (final_model == "binom") {
      result_model <- mod_binom
    }

    simout <- DHARMa::simulateResiduals(mod_binom, n = 250)
    plot(simout)
    cat("\n\n")
  }

  if ("betabin" %in% unlist(models)) {
    cat(h_model, " Beta-Binomial\n\n", sep = "")

    y_perc <- paste0("y_perc_", var)
    dat_mod[[y_perc]] <- dat_mod[[var]] / max_score

    formula_betabin <- reformulate(preds, response = y_perc)
    print(formula_betabin)

    mod_betabin <- glmmTMB::glmmTMB(
      formula_betabin,
      family = glmmTMB::betabinomial(link = "logit"),
      weights = rep(max_score, nrow(dat_mod)),
      data = dat_mod
    )

    if (final_model == "betabin") {
      result_model <- mod_betabin
    }

    simout <- DHARMa::simulateResiduals(mod_betabin, n = 250)
    plot(simout)
    cat("\n\n")
  }

  cat(h_model, " Result {.active}\n\n", sep = "")

  if (is.null(result_model)) {
    stop("No result_model selected. Check final_model for: ", title)
  }

  if (grepl("robust", final_model)) {
    cat(knitr::knit_print(
      sjPlot::tab_model(
        result_model,
        vcov.fun = "HC3",
        show.se = TRUE,
        digits = 3,
        title = paste0(final_model, " (robust SE: HC3)")
      )
    ))
  } else {
    cat(knitr::knit_print(
      sjPlot::tab_model(
        result_model,
        show.se = TRUE,
        show.ci = 0.95,
        digits = 3,
        show.stat = TRUE,
        show.p = TRUE,
        dv.labels = final_model
      )
    ))
  }

  bt <- back_transformation(final_model)

  p_results <- purrr::map_dfr(
    c("^bb_patient", "^lipophilicity$", "^b1_selectivity_10$"),
    ~ extract_p_table(
      model = result_model,
      term_pattern = .x,
      robust = grepl("robust", final_model)
    )
  ) |>
    dplyr::mutate(
      outcome = title,
      outcome_var = var,
      predictor_set = spec_name,
      final_model = final_model,
      transformation = bt$label,
      estimate_transformed = bt$fun(estimate),
      conf.low_transformed = bt$fun(conf.low),
      conf.high_transformed = bt$fun(conf.high),
      variable = dplyr::case_when(
        grepl("^bb_patient", term) ~ "bb_patient",
        grepl("^lipophilicity$", term) ~ "lipophilicity",
        grepl("^b1_selectivity_10$", term) ~ "b1_selectivity_10",
        TRUE ~ NA_character_
      ),
      .before = 1
    )

  cat("\n\n:::\n\n")

  p_results
}


## Back-transformation of a model's estimate and CI to an interpretable scale,
## by final model (shown in the adjusted p-value tables).
back_transformation <- function(final_model) {
  switch(
    final_model,
    log_lm = ,
    log_lm_robust = list(label = "% difference: 100 * (exp(b) - 1)", fun = \(b) 100 * (exp(b) - 1)),
    gamma = list(label = "Ratio of means: exp(b)", fun = exp),
    nb = list(label = "Rate ratio (IRR): exp(b)", fun = exp),
    binom = ,
    betabin = list(label = "Odds ratio: exp(b)", fun = exp),
    list(label = "None (original scale)", fun = identity)
  )
}


## BH-adjusted p-values within one model spec. `p_tab` holds the p-values of
## all outcomes of the BH-family domains (see `bh_family` in
## scripts/2_model_specs.R). Each predictor of interest (`variable`) is its own
## family, so lipophilicity and b1_selectivity_10 are adjusted separately.
adjust_p_bh <- function(p_tab) {
  p_tab |>
    dplyr::group_by(variable) |>
    dplyr::mutate(p_BH = p.adjust(p_value, method = "BH")) |>
    dplyr::ungroup()
}

## `show_outcomes`: outcomes (by `var`) listed in the tables. The adjustment
## always runs over all p-values in `p_tab`.
## `model_label`: model named in each table caption. In tabbed sections the
## table changes with the selected model tab, so the caption has to say which
## model it belongs to.
print_adjusted_p <- function(p_tab, domain_titles, level, show_outcomes = p_tab$outcome_var,
                             model_label = NULL) {
  if (nrow(p_tab) == 0) return(invisible(NULL))

  fmt_p <- function(p) {
    ifelse(is.na(p), NA_character_,
      ifelse(p < .05, paste0("**", sprintf("%.3f", p), "**"), sprintf("%.3f", p))
    )
  }

  p_adj <- adjust_p_bh(p_tab)

  cat("\n", strrep("#", level), " Adjusted p-values (cognitive outcomes)\n\n", sep = "")
  cat(
    "P-values are BH-adjusted within this model over all outcomes of ",
    paste(domain_titles, collapse = " and "),
    ", separately for each predictor. `estimate` is on the model scale; ",
    "`estimate_transformed` and its 95% CI are back-transformed as given in ",
    "`transformation`. The CIs use the same standard errors as the p-values ",
    "(HC3 for robust models).\n\n",
    sep = ""
  )

  for (v in unique(p_adj$variable)) {
    tab <- p_adj |>
      dplyr::filter(variable == v, outcome_var %in% show_outcomes) |>
      dplyr::mutate(
        p_value_fmt = fmt_p(p_value),
        p_BH = fmt_p(p_BH),
        estimate = sprintf("%.3f", estimate),
        estimate_transformed = sprintf("%.3f", estimate_transformed),
        ci95_transformed = sprintf("[%.3f, %.3f]", conf.low_transformed, conf.high_transformed)
      ) |>
      dplyr::select(
        domain, outcome, outcome_var, term, estimate,
        transformation, estimate_transformed, ci95_transformed,
        p_value = p_value_fmt, p_BH
      )

    k <- sum(!is.na(p_adj$p_value[p_adj$variable == v]))
    cat(
      paste(
        knitr::kable(
          tab,
          format = "pipe",
          escape = FALSE,
          caption = paste0(
            if (!is.null(model_label)) paste0("Model: ", model_label, "; "),
            "BH family: ", v, " (", k, " p-values)"
          )
        ),
        collapse = "\n"
      ),
      "\n\n"
    )
  }
}


## Renders all outcome domains for one model spec (see scripts/2_model_specs.R).
## `level`: heading level of the domain headings (CERAD, ...). Outcome tabs are
## level + 1, model tabs level + 2 (max. 6).
## `domain_list`: list of outcome domains to draw from (default: the main
## `outcome_domains`; e.g. `sensitivity_domains` for the TMT sensitivity analysis).
render_spec <- function(
  spec_id,
  dat = dat_prepped,
  domains = names(domain_list),
  level = 4,
  domain_list = outcome_domains
) {
  spec <- model_specs[[spec_id]]
  if (is.null(spec)) stop("Unknown model spec: ", spec_id)

  if (isTRUE(spec$bb_only)) {
    dat <- dplyr::filter(dat, bb_patient == "bb")
  }

  cat(
    "\nPredictors: `", paste(spec$preds, collapse = " + "), "`",
    if (isTRUE(spec$bb_only)) " (beta-blocker users only)" else "",
    "\n\n", sep = ""
  )

  p_all <- purrr::map_dfr(domains, function(d) {
    domain <- domain_list[[d]]

    cat("\n", strrep("#", level), " ", domain$title, "\n\n", sep = "")
    cat("::: {.panel-tabset}\n\n")

    p_dom <- purrr::pmap_dfr(
      domain$outcomes,
      render_outcome,
      dat = dat,
      preds = spec$preds,
      spec_name = spec$label,
      level = level + 1
    )

    cat(":::\n\n")

    dplyr::mutate(p_dom, domain = domain$title, .before = 1)
  })

  ## BH adjustment over all BH-family domains of this model. Only done when
  ## the complete family is rendered, otherwise the adjustment would silently
  ## run over a smaller set of outcomes.
  family <- names(domain_list)[purrr::map_lgl(domain_list, ~ isTRUE(.x$bh_family))]
  if (length(family) > 0 && all(family %in% domains)) {
    family_titles <- purrr::map_chr(domain_list[family], "title")
    print_adjusted_p(
      dplyr::filter(p_all, domain %in% family_titles),
      domain_titles = family_titles,
      level = level,
      model_label = spec$label
    )
  }

  invisible(p_all)
}


## Renders several model specs side by side as tabs (used for the
## exclusion sensitivity analyses). Spec tabs are at `level`.
render_spec_tabset <- function(
  spec_ids,
  dat = dat_prepped,
  domains = names(domain_list),
  level = 3,
  domain_list = outcome_domains
) {
  cat("::: {.panel-tabset}\n\n")
  for (id in spec_ids) {
    cat("\n", strrep("#", level), " ", model_specs[[id]]$label, "\n\n", sep = "")
    render_spec(
      id,
      dat = dat,
      domains = domains,
      level = level + 1,
      domain_list = domain_list
    )
  }
  cat(":::\n\n")
  invisible(NULL)
}
