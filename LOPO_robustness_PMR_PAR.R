
############################################################
## LEAVE-ONE-PARK-OUT (LOPO) ROBUSTNESS ANALYSIS
## Mental Restoration (PMR) and Active Recreation (PAR)
##
## PURPOSE
## 1) Evaluate out-of-sample predictive performance of the
##    FINAL four-predictor park-level models.
## 2) Test whether coefficients are stable when each park is
##    omitted in turn.
## 3) Re-run the ENTIRE candidate-model comparison inside
##    each leave-one-park-out training set to quantify
##    model-selection stability.
## 4) Check whether any single park is disproportionately
##    influential (Cook's distance).
##
## IMPORTANT
## - This script evaluates the PARK-LEVEL model, which is the
##   part questioned by the reviewer (n = 19 parks).
## - The response is the adjusted park-specific signal already
##   estimated from the first-stage mixed model.
## - The held-out park is NEVER used to fit the second-stage
##   park-level model that predicts it.
## - Model selection is NOT redefined: the same a priori
##   candidate variables, four-predictor model size,
##   correlation threshold (|r| <= 0.60), VIF threshold (<= 5),
##   and AICc criterion are used.
############################################################


## =========================================================
## 0. PACKAGES
## =========================================================

library(dplyr)
library(ggplot2)
library(car)


## =========================================================
## 1. REQUIRED OBJECTS
##
## Run the transparent model-selection script FIRST.
## It must create:
##   data_PMR_models
##   data_PAR_models
##
## Expected response columns:
##   PMR_park_effect
##   PAR_park_effect
## =========================================================

required_objects <- c("data_PMR_models", "data_PAR_models")

missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits = TRUE)
]

if (length(missing_objects) > 0) {
  stop(
    paste0(
      "Run the transparent model-selection script first. Missing object(s): ",
      paste(missing_objects, collapse = ", ")
    )
  )
}


## =========================================================
## 2. HELPER FUNCTIONS
## =========================================================

## ---------- AICc ----------
AICc_manual <- function(model) {
  n <- nobs(model)
  k <- attr(logLik(model), "df")

  if ((n - k - 1) <= 0) return(Inf)

  AIC(model) +
    (2 * k * (k + 1)) /
    (n - k - 1)
}


## ---------- maximum absolute pairwise correlation ----------
safe_max_correlation <- function(data, variables) {

  x <- data[, variables, drop = FALSE]

  ## If a predictor has zero variance in a training fold,
  ## that candidate model is not estimable/reliable.
  zero_var <- vapply(
    x,
    function(z) isTRUE(all.equal(sd(z, na.rm = TRUE), 0)),
    logical(1)
  )

  if (any(zero_var)) return(Inf)

  cm <- suppressWarnings(cor(x, use = "pairwise.complete.obs"))

  vals <- abs(cm[upper.tri(cm)])

  if (length(vals) == 0 || any(!is.finite(vals))) return(Inf)

  max(vals)
}


## ---------- maximum VIF ----------
safe_max_vif <- function(model) {

  out <- tryCatch(
    car::vif(model),
    error = function(e) NA
  )

  if (length(out) == 1 && is.na(out)) return(Inf)

  ## car::vif() can return a matrix for multi-df terms.
  ## Here all predictors are numeric/binary, but this keeps
  ## the function robust.
  if (is.matrix(out)) {
    if ("GVIF^(1/(2*Df))" %in% colnames(out)) {
      out <- out[, "GVIF^(1/(2*Df))"]
    } else if ("GVIF" %in% colnames(out)) {
      out <- out[, "GVIF"]
    }
  }

  out <- as.numeric(out)

  if (any(!is.finite(out))) return(Inf)

  max(out)
}


## ---------- compact model key ----------
model_key <- function(vars) {
  paste(sort(vars), collapse = " + ")
}


## ---------- fit all four-predictor candidate models ----------
rank_candidate_models <- function(data,
                                  response,
                                  candidate_vars,
                                  cor_threshold = 0.60,
                                  vif_threshold = 5) {

  combos <- combn(candidate_vars, 4, simplify = FALSE)

  rows <- lapply(seq_along(combos), function(j) {

    vars <- combos[[j]]

    form <- reformulate(
      termlabels = vars,
      response = response
    )

    fit <- tryCatch(
      lm(form, data = data, na.action = na.exclude),
      error = function(e) NULL
    )

    if (is.null(fit)) {
      return(
        data.frame(
          model_id = j,
          model_key = model_key(vars),
          variables = paste(vars, collapse = " + "),
          max_abs_correlation = Inf,
          max_VIF = Inf,
          AICc = Inf,
          admissible = FALSE,
          stringsAsFactors = FALSE
        )
      )
    }

    max_cor <- safe_max_correlation(data, vars)
    max_vif <- safe_max_vif(fit)
    aicc <- AICc_manual(fit)

    admissible <-
      is.finite(max_cor) &&
      is.finite(max_vif) &&
      is.finite(aicc) &&
      max_cor <= cor_threshold &&
      max_vif <= vif_threshold

    data.frame(
      model_id = j,
      model_key = model_key(vars),
      variables = paste(vars, collapse = " + "),
      max_abs_correlation = max_cor,
      max_VIF = max_vif,
      AICc = aicc,
      admissible = admissible,
      stringsAsFactors = FALSE
    )
  })

  out <- bind_rows(rows)

  if (sum(out$admissible) == 0) {
    out$delta_AICc <- NA_real_
    out$Akaike_weight <- NA_real_
    out$rank <- NA_integer_
    return(out)
  }

  admissible_idx <- which(out$admissible)

  temp <- out[admissible_idx, , drop = FALSE] %>%
    arrange(AICc) %>%
    mutate(
      delta_AICc = AICc - min(AICc),
      relative_likelihood = exp(-0.5 * delta_AICc),
      Akaike_weight =
        relative_likelihood / sum(relative_likelihood),
      rank = row_number()
    )

  out$delta_AICc <- NA_real_
  out$Akaike_weight <- NA_real_
  out$rank <- NA_integer_

  match_idx <- match(temp$model_key, out$model_key)

  out$delta_AICc[match_idx] <- temp$delta_AICc
  out$Akaike_weight[match_idx] <- temp$Akaike_weight
  out$rank[match_idx] <- temp$rank

  out
}


## ---------- LOPO for one service ----------
run_lopo <- function(data,
                     response,
                     final_vars,
                     candidate_vars,
                     service_name,
                     park_col = "park",
                     cor_threshold = 0.60,
                     vif_threshold = 5) {

  dat <- data %>%
    dplyr::select(
      all_of(c(park_col, response, candidate_vars))
    ) %>%
    filter(complete.cases(.))

  dat[[park_col]] <- as.character(dat[[park_col]])

  n <- nrow(dat)

  if (n < 8) {
    stop(service_name, ": too few complete park-level observations.")
  }

  final_formula <- reformulate(
    termlabels = final_vars,
    response = response
  )

  final_key <- model_key(final_vars)

  ## -------------------------------------------------------
  ## A. Full-data final model
  ## -------------------------------------------------------

  full_fit <- lm(
    final_formula,
    data = dat,
    na.action = na.exclude
  )

  full_coef <- coef(full_fit)

  ## -------------------------------------------------------
  ## B. Leave-one-park-out prediction + coefficient storage
  ## -------------------------------------------------------

  predictions <- vector("list", n)
  coef_rows <- vector("list", n)
  selection_rows <- vector("list", n)

  for (i in seq_len(n)) {

    train <- dat[-i, , drop = FALSE]
    test  <- dat[i, , drop = FALSE]

    ## ---- fixed FINAL model: true LOPO prediction ----
    fit_i <- lm(
      final_formula,
      data = train,
      na.action = na.exclude
    )

    pred_i <- as.numeric(
      predict(fit_i, newdata = test)
    )

    predictions[[i]] <- data.frame(
      service = service_name,
      held_out_park = test[[park_col]],
      observed = test[[response]],
      predicted_LOPO = pred_i,
      residual_LOPO = test[[response]] - pred_i,
      squared_error = (test[[response]] - pred_i)^2,
      absolute_error = abs(test[[response]] - pred_i),
      stringsAsFactors = FALSE
    )

    ## ---- coefficient stability ----
    cf <- coef(fit_i)

    coef_rows[[i]] <- data.frame(
      service = service_name,
      held_out_park = test[[park_col]],
      term = names(cf),
      estimate = as.numeric(cf),
      stringsAsFactors = FALSE
    )

    ## ---- model-selection stability ----
    ranked_i <- rank_candidate_models(
      data = train,
      response = response,
      candidate_vars = candidate_vars,
      cor_threshold = cor_threshold,
      vif_threshold = vif_threshold
    )

    admissible_i <- ranked_i %>%
      filter(admissible) %>%
      arrange(AICc)

    if (nrow(admissible_i) == 0) {

      selection_rows[[i]] <- data.frame(
        service = service_name,
        held_out_park = test[[park_col]],
        winning_model = NA_character_,
        winning_AICc = NA_real_,
        final_model_admissible = FALSE,
        final_model_rank = NA_integer_,
        final_model_delta_AICc = NA_real_,
        final_model_weight = NA_real_,
        final_model_won = FALSE,
        stringsAsFactors = FALSE
      )

    } else {

      final_row <- ranked_i[
        ranked_i$model_key == final_key,
        ,
        drop = FALSE
      ]

      selection_rows[[i]] <- data.frame(
        service = service_name,
        held_out_park = test[[park_col]],
        winning_model = admissible_i$model_key[1],
        winning_AICc = admissible_i$AICc[1],
        final_model_admissible =
          nrow(final_row) == 1 && isTRUE(final_row$admissible),
        final_model_rank =
          if (nrow(final_row) == 1) final_row$rank else NA_integer_,
        final_model_delta_AICc =
          if (nrow(final_row) == 1) final_row$delta_AICc else NA_real_,
        final_model_weight =
          if (nrow(final_row) == 1) final_row$Akaike_weight else NA_real_,
        final_model_won =
          identical(admissible_i$model_key[1], final_key),
        stringsAsFactors = FALSE
      )
    }
  }

  predictions <- bind_rows(predictions)
  coefficients <- bind_rows(coef_rows)
  selection_by_fold <- bind_rows(selection_rows)

  ## -------------------------------------------------------
  ## C. Predictive metrics
  ## -------------------------------------------------------

  y <- predictions$observed
  p <- predictions$predicted_LOPO

  rmse <- sqrt(mean((y - p)^2))
  mae  <- mean(abs(y - p))

  ## Cross-validated predictive R²:
  ## 1 - PRESS / TSS
  cv_r2 <- 1 -
    sum((y - p)^2) /
    sum((y - mean(y))^2)

  pearson <- suppressWarnings(
    cor(y, p, method = "pearson", use = "complete.obs")
  )

  spearman <- suppressWarnings(
    cor(y, p, method = "spearman", use = "complete.obs")
  )

  summary_metrics <- data.frame(
    service = service_name,
    n_parks = n,
    RMSE_LOPO = rmse,
    MAE_LOPO = mae,
    CV_R2_PRESS = cv_r2,
    Pearson_r = pearson,
    Spearman_rho = spearman,
    full_model_R2 = summary(full_fit)$r.squared,
    full_model_adj_R2 = summary(full_fit)$adj.r.squared,
    final_model_wins_n =
      sum(selection_by_fold$final_model_won, na.rm = TRUE),
    final_model_wins_prop =
      mean(selection_by_fold$final_model_won, na.rm = TRUE),
    final_model_admissible_prop =
      mean(selection_by_fold$final_model_admissible, na.rm = TRUE),
    mean_final_model_rank =
      mean(selection_by_fold$final_model_rank, na.rm = TRUE),
    median_final_model_rank =
      median(selection_by_fold$final_model_rank, na.rm = TRUE),
    mean_final_delta_AICc =
      mean(selection_by_fold$final_model_delta_AICc, na.rm = TRUE),
    max_final_delta_AICc =
      max(selection_by_fold$final_model_delta_AICc, na.rm = TRUE),
    stringsAsFactors = FALSE
  )

  ## -------------------------------------------------------
  ## D. Coefficient stability
  ## -------------------------------------------------------

  full_coef_df <- data.frame(
    term = names(full_coef),
    full_estimate = as.numeric(full_coef),
    stringsAsFactors = FALSE
  )

  coefficient_stability <- coefficients %>%
    group_by(service, term) %>%
    summarise(
      LOPO_mean = mean(estimate, na.rm = TRUE),
      LOPO_SD = sd(estimate, na.rm = TRUE),
      LOPO_min = min(estimate, na.rm = TRUE),
      LOPO_max = max(estimate, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    left_join(full_coef_df, by = "term") %>%
    mutate(
      sign_consistency =
        sapply(
          term,
          function(tt) {
            vals <- coefficients$estimate[
              coefficients$term == tt
            ]
            f <- full_coef_df$full_estimate[
              full_coef_df$term == tt
            ]

            if (length(f) != 1 || is.na(f) || f == 0) {
              return(NA_real_)
            }

            mean(sign(vals) == sign(f), na.rm = TRUE)
          }
        )
    )

  ## -------------------------------------------------------
  ## E. Which candidate model wins when each park is omitted?
  ## -------------------------------------------------------

  winner_frequency <- selection_by_fold %>%
    count(winning_model, sort = TRUE, name = "n_folds") %>%
    mutate(
      proportion = n_folds / n
    )

  ## -------------------------------------------------------
  ## F. Influence diagnostics on full final model
  ## -------------------------------------------------------

  cooks <- cooks.distance(full_fit)

  influence <- data.frame(
    service = service_name,
    park = dat[[park_col]],
    cooks_distance = as.numeric(cooks),
    threshold_4_over_n = 4 / n,
    flagged = as.numeric(cooks) > (4 / n),
    stringsAsFactors = FALSE
  ) %>%
    arrange(desc(cooks_distance))

  ## -------------------------------------------------------
  ## G. Plot: observed vs LOPO-predicted
  ## -------------------------------------------------------

  p_lopo <- ggplot(
    predictions,
    aes(x = predicted_LOPO, y = observed, label = held_out_park)
  ) +
    geom_point(size = 2.3) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed"
    ) +
    geom_smooth(
      method = "lm",
      se = FALSE,
      linewidth = 0.7
    ) +
    labs(
      x = paste0(service_name, " LOPO-predicted park effect"),
      y = paste0(service_name, " observed park effect"),
      title = paste0(service_name, " — leave-one-park-out validation"),
      subtitle = paste0(
        "RMSE = ", round(rmse, 3),
        " | CV R² = ", round(cv_r2, 3),
        " | Spearman ρ = ", round(spearman, 3)
      )
    ) +
    theme_bw()

  list(
    full_fit = full_fit,
    predictions = predictions,
    coefficients = coefficients,
    coefficient_stability = coefficient_stability,
    selection_by_fold = selection_by_fold,
    winner_frequency = winner_frequency,
    influence = influence,
    summary = summary_metrics,
    plot = p_lopo
  )
}


## =========================================================
## 3. DEFINE THE TWO FINAL MODELS AND THE A PRIORI
##    CANDIDATE POOLS
##
## These match the transparent model-selection script:
##
## PMR winner:
## circle + management + Shannon + tree contiguity
##
## PAR winner:
## circle + sports infrastructure + number of
## herbaceous-shrub patches + aquatic environment quality
## =========================================================

PMR_final_vars <- c(
  "circle_s",
  "Nota_manej_s",
  "shannon_s",
  "contig_tree_s"
)

PMR_candidate_vars <- c(
  "circle_s",
  "Nota_manej_s",
  "shannon_s",
  "contig_tree_s",
  "area_s",
  "pland_tree_s"
)


PAR_final_vars <- c(
  "circle_s",
  "Equip_espo_s",
  "np6_s",
  "Amb_aqua_s"
)

PAR_candidate_vars <- c(
  "circle_s",
  "Equip_espo_s",
  "np6_s",
  "pland6_s",
  "Amb_aqua_s",
  "area_agua_s",
  "presence_agua"
)


## =========================================================
## 4. RUN LOPO
## =========================================================

LOPO_PMR <- run_lopo(
  data = data_PMR_models,
  response = "PMR_park_effect",
  final_vars = PMR_final_vars,
  candidate_vars = PMR_candidate_vars,
  service_name = "PMR"
)

LOPO_PAR <- run_lopo(
  data = data_PAR_models,
  response = "PAR_park_effect",
  final_vars = PAR_final_vars,
  candidate_vars = PAR_candidate_vars,
  service_name = "PAR"
)


## =========================================================
## 5. PRINT THE MAIN RESULTS
## =========================================================

cat("\n\n=========================================================\n")
cat("PMR — LOPO SUMMARY\n")
cat("=========================================================\n")
print(LOPO_PMR$summary)

cat("\nPMR — COEFFICIENT STABILITY\n")
print(LOPO_PMR$coefficient_stability)

cat("\nPMR — MODEL-SELECTION STABILITY BY HELD-OUT PARK\n")
print(LOPO_PMR$selection_by_fold)

cat("\nPMR — WINNING MODEL FREQUENCY\n")
print(LOPO_PMR$winner_frequency)

cat("\nPMR — INFLUENCE (COOK'S DISTANCE)\n")
print(LOPO_PMR$influence)


cat("\n\n=========================================================\n")
cat("PAR — LOPO SUMMARY\n")
cat("=========================================================\n")
print(LOPO_PAR$summary)

cat("\nPAR — COEFFICIENT STABILITY\n")
print(LOPO_PAR$coefficient_stability)

cat("\nPAR — MODEL-SELECTION STABILITY BY HELD-OUT PARK\n")
print(LOPO_PAR$selection_by_fold)

cat("\nPAR — WINNING MODEL FREQUENCY\n")
print(LOPO_PAR$winner_frequency)

cat("\nPAR — INFLUENCE (COOK'S DISTANCE)\n")
print(LOPO_PAR$influence)


## =========================================================
## 6. COMBINED SUMMARY TABLE
## =========================================================

LOPO_summary_combined <- bind_rows(
  LOPO_PMR$summary,
  LOPO_PAR$summary
)

cat("\n\n=========================================================\n")
cat("COMBINED LOPO SUMMARY\n")
cat("=========================================================\n")
print(LOPO_summary_combined)


## =========================================================
## 7. EXPORT TABLES
## =========================================================

write.csv(
  LOPO_summary_combined,
  "LOPO_summary_combined.csv",
  row.names = FALSE
)

write.csv(
  LOPO_PMR$predictions,
  "LOPO_PMR_predictions.csv",
  row.names = FALSE
)

write.csv(
  LOPO_PAR$predictions,
  "LOPO_PAR_predictions.csv",
  row.names = FALSE
)

write.csv(
  LOPO_PMR$coefficient_stability,
  "LOPO_PMR_coefficient_stability.csv",
  row.names = FALSE
)

write.csv(
  LOPO_PAR$coefficient_stability,
  "LOPO_PAR_coefficient_stability.csv",
  row.names = FALSE
)

write.csv(
  LOPO_PMR$selection_by_fold,
  "LOPO_PMR_selection_by_fold.csv",
  row.names = FALSE
)

write.csv(
  LOPO_PAR$selection_by_fold,
  "LOPO_PAR_selection_by_fold.csv",
  row.names = FALSE
)

write.csv(
  LOPO_PMR$winner_frequency,
  "LOPO_PMR_winner_frequency.csv",
  row.names = FALSE
)

write.csv(
  LOPO_PAR$winner_frequency,
  "LOPO_PAR_winner_frequency.csv",
  row.names = FALSE
)

write.csv(
  LOPO_PMR$influence,
  "LOPO_PMR_influence_CooksD.csv",
  row.names = FALSE
)

write.csv(
  LOPO_PAR$influence,
  "LOPO_PAR_influence_CooksD.csv",
  row.names = FALSE
)


## =========================================================
## 8. EXPORT FIGURES
## =========================================================

ggsave(
  "LOPO_PMR_observed_vs_predicted.png",
  LOPO_PMR$plot,
  width = 7,
  height = 6,
  dpi = 300
)

ggsave(
  "LOPO_PAR_observed_vs_predicted.png",
  LOPO_PAR$plot,
  width = 7,
  height = 6,
  dpi = 300
)


## =========================================================
## 9. SIMPLE INTERPRETATION BLOCK
##
## DO NOT use arbitrary "pass/fail" thresholds.
## This prints the quantities that directly address the
## reviewer's concern:
##
## - true out-of-sample prediction (LOPO)
## - whether the selected model repeatedly wins/remains near
##   the top when one park is removed
## - whether coefficient directions remain stable
## - whether one park is disproportionately influential
## =========================================================

cat("\n\n=========================================================\n")
cat("INTERPRETATION GUIDE\n")
cat("=========================================================\n")

cat(
  "\n1) CV_R2_PRESS is the true leave-one-park-out predictive R².\n",
  "   Positive values mean the LOPO predictions outperform simply\n",
  "   predicting the overall mean park effect; larger is better.\n",
  sep = ""
)

cat(
  "\n2) final_model_wins_prop shows how often the originally selected\n",
  "   final model remains the AICc-best admissible model after omitting\n",
  "   one park. mean_final_model_rank and delta AICc show whether it\n",
  "   remains competitive even when it does not rank first.\n",
  sep = ""
)

cat(
  "\n3) sign_consistency shows the proportion of leave-one-park-out fits\n",
  "   in which each coefficient retains the same direction as in the\n",
  "   full-data final model.\n",
  sep = ""
)

cat(
  "\n4) Cook's distance identifies parks with comparatively strong\n",
  "   influence on the full final model. The 4/n rule is shown only as\n",
  "   a conventional diagnostic flag, not as an automatic exclusion rule.\n",
  sep = ""
)

cat(
  "\n5) These analyses assess robustness of the FINAL park-level models and\n",
  "   stability of the model-selection result. They do not delete parks,\n",
  "   re-engineer the hypotheses, or search for a new preferred model.\n"
)

############################################################
## END
############################################################
