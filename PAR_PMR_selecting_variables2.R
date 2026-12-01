############################################################
## TRANSPARENT MODEL SELECTION
## Mental Restoration (PMR) and Active Recreation (PAR)
##
## PRIMARY ANALYSIS
##
## Candidate variables are defined a priori from the
## hypotheses and Supplementary Table S3.
##
## IMPORTANT:
## - NO protected variables
## - NO automatic variable removal
## - EVERY candidate model is explicitly written below
## - Correlation and VIF remove problematic MODELS,
##   not variables from the candidate pool
############################################################


## =========================================================
## 0. PACKAGES
## =========================================================

library(dplyr)
library(lme4)
library(lmerTest)
library(car)


## =========================================================
## 1. READ DATA
## =========================================================

setwd("G:/Meu Drive/PESQUISA - Ecologia Urbana e Serviços Ecossistêmicos/Doutorado/Dados/CES_Parques/Statistical Analysis")

data_CES <- read.csv(
  "CES_parks_final_new.csv",
  stringsAsFactors = FALSE
)

data_CES$park <- as.factor(data_CES$pq_nome)

cat("Number of respondents:", nrow(data_CES), "\n")
cat("Number of parks:", length(unique(data_CES$park)), "\n")


## =========================================================
## 2. TWO VERY SIMPLE HELPERS
## =========================================================

## AICc
## k includes regression coefficients AND residual variance

AICc_manual <- function(model) {
  
  n <- nobs(model)
  
  k <- attr(
    logLik(model),
    "df"
  )
  
  AIC(model) +
    (2 * k * (k + 1)) /
    (n - k - 1)
}


## Maximum absolute pairwise correlation among predictors
## included in ONE model

max_correlation <- function(correlation_matrix, variables) {
  
  small_matrix <-
    correlation_matrix[
      variables,
      variables
    ]
  
  correlations <-
    abs(
      small_matrix[
        upper.tri(small_matrix)
      ]
    )
  
  max(correlations)
}


## =========================================================
## 3. PEOPLE-LEVEL CONTROL VARIABLES
##
## Same transformations used in the previous analysis.
## We are NOT changing this part now.
## =========================================================

data_CES$age_num <- as.numeric(data_CES$age)


## Income category -> approximate midpoint

data_CES$income_p <- ifelse(
  data_CES$income == "10 to 20 MW", 15,
  ifelse(
    data_CES$income == "2 to 4 MW", 3,
    ifelse(
      data_CES$income == "> 20 MW", 20,
      ifelse(
        data_CES$income == "< 2 MW", 2,
        ifelse(
          data_CES$income == "4 to 10 MW", 7,
          NA
        )
      )
    )
  )
)


## Frequency -> approximate monthly visits

data_CES$frequency_p <- ifelse(
  data_CES$frequency == "1 or 2 times a week", 6,
  ifelse(
    data_CES$frequency == "3 to 6 times a week", 18,
    ifelse(
      data_CES$frequency == "Every day", 30,
      ifelse(
        data_CES$frequency == "Once a month", 1,
        ifelse(
          data_CES$frequency == "1 or 2 times a year", 0.125,
          ifelse(
            data_CES$frequency == "Never/First time", 0.01,
            ifelse(
              data_CES$frequency == "Every 2 or 3 months", 0.4,
              ifelse(
                data_CES$frequency == "2 or 3 times a month", 2.5,
                NA
              )
            )
          )
        )
      )
    )
  )
)


## Duration -> approximate minutes

data_CES$duration_p <- ifelse(
  data_CES$duration == "1 to 2h", 120,
  ifelse(
    data_CES$duration == "30 min to 1h", 60,
    ifelse(
      data_CES$duration == ">3h", 180,
      ifelse(
        data_CES$duration == "2 to 3h", 150,
        ifelse(
          data_CES$duration == "15 to 30 min", 30,
          ifelse(
            data_CES$duration == "<15 min", 15,
            NA
          )
        )
      )
    )
  )
)


## Nature dose

data_CES$nature_dose_raw <-
  data_CES$frequency_p *
  data_CES$duration_p


## Standardize respondent-level controls

data_CES$age_s <-
  as.numeric(
    scale(data_CES$age_num)
  )

data_CES$income_p_s <-
  as.numeric(
    scale(data_CES$income_p)
  )

data_CES$nature_dose_s <-
  as.numeric(
    scale(data_CES$nature_dose_raw)
  )


## =========================================================
## 4. CHECK THAT PARK VARIABLES REALLY ARE PARK VARIABLES
##
## They should have only ONE value inside each park.
## If something > 1 appears, STOP and inspect it.
## =========================================================

park_variable_check <- data_CES %>%
  
  group_by(park) %>%
  
  summarise(
    
    circle =
      n_distinct(circle, na.rm = TRUE),
    
    management =
      n_distinct(Nota_manej, na.rm = TRUE),
    
    Shannon =
      n_distinct(shannon_index, na.rm = TRUE),
    
    tree_contiguity =
      n_distinct(contig_mn_tree, na.rm = TRUE),
    
    park_area =
      n_distinct(pq_area, na.rm = TRUE),
    
    tree_class1 =
      n_distinct(X1_pland_0m, na.rm = TRUE),
    
    tree_class4 =
      n_distinct(X4_pland_0m, na.rm = TRUE),
    
    sports =
      n_distinct(Equip_espo, na.rm = TRUE),
    
    herbaceous_NP =
      n_distinct(X6_np_0m, na.rm = TRUE),
    
    herbaceous_PLAND =
      n_distinct(X6_pland_0m, na.rm = TRUE),
    
    aquatic_quality =
      n_distinct(Ambientes_, na.rm = TRUE),
    
    water_area =
      n_distinct(area_agua, na.rm = TRUE),
    
    .groups = "drop"
  )


print(park_variable_check)


## This shows only parks/variables with problems

park_variable_problems <- park_variable_check %>%
  
  filter(
    if_any(
      -park,
      ~ .x > 1
    )
  )


print(park_variable_problems)

## EXPECTATION:
## park_variable_problems should have ZERO rows.


## =========================================================
## 5. CREATE THE REAL PARK-LEVEL DATASET
##
## IMPORTANT:
## First one row per park.
## THEN standardize the park predictors.
##
## This prevents parks with more respondents from having
## greater weight when calculating mean/SD for scaling.
## =========================================================

park_predictors <- data_CES %>%
  
  select(
    
    park,
    
    ## PMR candidates
    circle,
    Nota_manej,
    shannon_index,
    contig_mn_tree,
    pq_area,
    X1_pland_0m,
    X4_pland_0m,
    
    ## PAR candidates
    Equip_espo,
    X6_np_0m,
    X6_pland_0m,
    Ambientes_,
    area_agua
    
  ) %>%
  
  distinct(
    park,
    .keep_all = TRUE
  )


## ---------------------------------------------------------
## Derived variables
## ---------------------------------------------------------

## Tree cover = vegetation classes 1 + 4
## according to our Table S3 logic

park_predictors$pland_tree_raw <-
  as.numeric(park_predictors$X1_pland_0m) +
  as.numeric(park_predictors$X4_pland_0m)


## Proportion of park occupied by water

park_predictors$area_agua_prop <-
  as.numeric(park_predictors$area_agua) /
  as.numeric(park_predictors$pq_area)


## Presence / absence of water

park_predictors$presence_agua <-
  ifelse(
    as.numeric(park_predictors$area_agua) > 0,
    1,
    0
  )


## =========================================================
## 6. STANDARDIZE PARK-LEVEL CONTINUOUS VARIABLES
## =========================================================


## -------------------------
## PMR
## -------------------------

## Patch elongation / circularity
park_predictors$circle_s <-
  as.numeric(
    scale(park_predictors$circle)
  )


## Conservation / management
park_predictors$Nota_manej_s <-
  as.numeric(
    scale(park_predictors$Nota_manej)
  )


## Landscape diversity
park_predictors$shannon_s <-
  as.numeric(
    scale(park_predictors$shannon_index)
  )


## Tree-cover contiguity
park_predictors$contig_tree_s <-
  as.numeric(
    scale(park_predictors$contig_mn_tree)
  )


## Park area
park_predictors$area_s <-
  as.numeric(
    scale(park_predictors$pq_area)
  )


## Tree-cover amount
park_predictors$pland_tree_s <-
  as.numeric(
    scale(park_predictors$pland_tree_raw)
  )


## -------------------------
## PAR
## -------------------------

## Sports infrastructure
park_predictors$Equip_espo_s <-
  as.numeric(
    scale(park_predictors$Equip_espo)
  )


## Number of herbaceous-shrub patches
park_predictors$np6_s <-
  as.numeric(
    scale(park_predictors$X6_np_0m)
  )


## Proportion herbaceous-shrub
park_predictors$pland6_s <-
  as.numeric(
    scale(park_predictors$X6_pland_0m)
  )


## Quality of aquatic environments
park_predictors$Amb_aqua_s <-
  as.numeric(
    scale(park_predictors$Ambientes_)
  )


## Relative water area
park_predictors$area_agua_s <-
  as.numeric(
    scale(park_predictors$area_agua_prop)
  )


cat(
  "\nNumber of rows in park dataset:",
  nrow(park_predictors),
  "\n"
)


############################################################
############################################################
##
## PART I - MENTAL RESTORATION
##
############################################################
############################################################


## =========================================================
## 7. FIRST-STAGE PMR MODEL
##
## Same conceptual model as before:
## PRS ~ personal characteristics + random park effect
## =========================================================

data_CES$prs <-
  as.numeric(
    data_CES$prs_score
  )


pmr_people <- data_CES %>%
  
  select(
    park,
    prs,
    age_s,
    income_p_s,
    nature_dose_s
  ) %>%
  
  filter(
    complete.cases(
      prs,
      age_s,
      income_p_s,
      nature_dose_s
    )
  )


model_people_PMR <- lmer(
  
  prs ~
    age_s +
    income_p_s +
    nature_dose_s +
    (1 | park),
  
  data = pmr_people
)


summary(model_people_PMR)


## Extract adjusted park-specific signal

random_PMR <-
  ranef(model_people_PMR)$park


random_PMR <- data.frame(
  
  park =
    rownames(random_PMR),
  
  PMR_park_effect =
    random_PMR[, 1],
  
  row.names = NULL
)


random_PMR$park <-
  as.factor(
    random_PMR$park
  )


data_PMR <- park_predictors %>%
  
  inner_join(
    random_PMR,
    by = "park"
  )


## =========================================================
## 8. PMR CANDIDATE VARIABLES
##
## ALL SIX come from our hypothesis-driven Table S3.
##
## 1 circle_s       = patch elongation / circularity
## 2 Nota_manej_s   = conservation / management
## 3 shannon_s      = landscape diversity
## 4 contig_tree_s  = tree-cover contiguity
## 5 area_s         = park area
## 6 pland_tree_s   = amount of tree cover
##
## NO VARIABLE IS PROTECTED.
## =========================================================


## Make sure EVERY PMR model uses the same parks

data_PMR_models <- data_PMR %>%
  
  filter(
    complete.cases(
      PMR_park_effect,
      circle_s,
      Nota_manej_s,
      shannon_s,
      contig_tree_s,
      area_s,
      pland_tree_s
    )
  )


cat(
  "\nParks used in every PMR candidate model:",
  nrow(data_PMR_models),
  "\n"
)


## =========================================================
## 9. PMR CORRELATION MATRIX
## =========================================================

cor_PMR <- cor(
  
  data_PMR_models %>%
    
    select(
      circle_s,
      Nota_manej_s,
      shannon_s,
      contig_tree_s,
      area_s,
      pland_tree_s
    )
)


round(
  cor_PMR,
  3
)


write.csv(
  cor_PMR,
  "PMR_candidate_correlations.csv"
)


## =========================================================
## 10. ALL 15 POSSIBLE FOUR-PREDICTOR PMR MODELS
##
## 6 candidate variables choose 4 = 15 models
##
## NOTHING hidden.
## =========================================================


## ---------------------------------------------------------
## MODEL 1 PMR
##
## circle
## management
## Shannon diversity
## tree-cover contiguity
## ---------------------------------------------------------

model1_PMR <- lm(
  
  PMR_park_effect ~
    circle_s +
    Nota_manej_s +
    shannon_s +
    contig_tree_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 2 PMR
##
## circle
## management
## Shannon diversity
## park area
## ---------------------------------------------------------

model2_PMR <- lm(
  
  PMR_park_effect ~
    circle_s +
    Nota_manej_s +
    shannon_s +
    area_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 3 PMR
##
## circle
## management
## Shannon diversity
## tree-cover amount
## ---------------------------------------------------------

model3_PMR <- lm(
  
  PMR_park_effect ~
    circle_s +
    Nota_manej_s +
    shannon_s +
    pland_tree_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 4 PMR
##
## circle
## management
## tree contiguity
## park area
## ---------------------------------------------------------

model4_PMR <- lm(
  
  PMR_park_effect ~
    circle_s +
    Nota_manej_s +
    contig_tree_s +
    area_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 5 PMR
##
## circle
## management
## tree contiguity
## tree-cover amount
## ---------------------------------------------------------

model5_PMR <- lm(
  
  PMR_park_effect ~
    circle_s +
    Nota_manej_s +
    contig_tree_s +
    pland_tree_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 6 PMR
##
## circle
## management
## park area
## tree-cover amount
## ---------------------------------------------------------

model6_PMR <- lm(
  
  PMR_park_effect ~
    circle_s +
    Nota_manej_s +
    area_s +
    pland_tree_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 7 PMR
##
## circle
## Shannon
## tree contiguity
## park area
## ---------------------------------------------------------

model7_PMR <- lm(
  
  PMR_park_effect ~
    circle_s +
    shannon_s +
    contig_tree_s +
    area_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 8 PMR
##
## circle
## Shannon
## tree contiguity
## tree-cover amount
## ---------------------------------------------------------

model8_PMR <- lm(
  
  PMR_park_effect ~
    circle_s +
    shannon_s +
    contig_tree_s +
    pland_tree_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 9 PMR
##
## circle
## Shannon
## park area
## tree-cover amount
## ---------------------------------------------------------

model9_PMR <- lm(
  
  PMR_park_effect ~
    circle_s +
    shannon_s +
    area_s +
    pland_tree_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 10 PMR
##
## circle
## tree contiguity
## park area
## tree-cover amount
## ---------------------------------------------------------

model10_PMR <- lm(
  
  PMR_park_effect ~
    circle_s +
    contig_tree_s +
    area_s +
    pland_tree_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 11 PMR
##
## management
## Shannon
## tree contiguity
## park area
## ---------------------------------------------------------

model11_PMR <- lm(
  
  PMR_park_effect ~
    Nota_manej_s +
    shannon_s +
    contig_tree_s +
    area_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 12 PMR
##
## management
## Shannon
## tree contiguity
## tree-cover amount
## ---------------------------------------------------------

model12_PMR <- lm(
  
  PMR_park_effect ~
    Nota_manej_s +
    shannon_s +
    contig_tree_s +
    pland_tree_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 13 PMR
##
## management
## Shannon
## park area
## tree-cover amount
## ---------------------------------------------------------

model13_PMR <- lm(
  
  PMR_park_effect ~
    Nota_manej_s +
    shannon_s +
    area_s +
    pland_tree_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 14 PMR
##
## management
## tree contiguity
## park area
## tree-cover amount
## ---------------------------------------------------------

model14_PMR <- lm(
  
  PMR_park_effect ~
    Nota_manej_s +
    contig_tree_s +
    area_s +
    pland_tree_s,
  
  data = data_PMR_models
)


## ---------------------------------------------------------
## MODEL 15 PMR
##
## Shannon
## tree contiguity
## park area
## tree-cover amount
## ---------------------------------------------------------

model15_PMR <- lm(
  
  PMR_park_effect ~
    shannon_s +
    contig_tree_s +
    area_s +
    pland_tree_s,
  
  data = data_PMR_models
)


## =========================================================
## 11. PMR: CHECK CORRELATION INSIDE EACH MODEL
## =========================================================

cor1_PMR <- max_correlation(
  cor_PMR,
  c("circle_s", "Nota_manej_s", "shannon_s", "contig_tree_s")
)

cor2_PMR <- max_correlation(
  cor_PMR,
  c("circle_s", "Nota_manej_s", "shannon_s", "area_s")
)

cor3_PMR <- max_correlation(
  cor_PMR,
  c("circle_s", "Nota_manej_s", "shannon_s", "pland_tree_s")
)

cor4_PMR <- max_correlation(
  cor_PMR,
  c("circle_s", "Nota_manej_s", "contig_tree_s", "area_s")
)

cor5_PMR <- max_correlation(
  cor_PMR,
  c("circle_s", "Nota_manej_s", "contig_tree_s", "pland_tree_s")
)

cor6_PMR <- max_correlation(
  cor_PMR,
  c("circle_s", "Nota_manej_s", "area_s", "pland_tree_s")
)

cor7_PMR <- max_correlation(
  cor_PMR,
  c("circle_s", "shannon_s", "contig_tree_s", "area_s")
)

cor8_PMR <- max_correlation(
  cor_PMR,
  c("circle_s", "shannon_s", "contig_tree_s", "pland_tree_s")
)

cor9_PMR <- max_correlation(
  cor_PMR,
  c("circle_s", "shannon_s", "area_s", "pland_tree_s")
)

cor10_PMR <- max_correlation(
  cor_PMR,
  c("circle_s", "contig_tree_s", "area_s", "pland_tree_s")
)

cor11_PMR <- max_correlation(
  cor_PMR,
  c("Nota_manej_s", "shannon_s", "contig_tree_s", "area_s")
)

cor12_PMR <- max_correlation(
  cor_PMR,
  c("Nota_manej_s", "shannon_s", "contig_tree_s", "pland_tree_s")
)

cor13_PMR <- max_correlation(
  cor_PMR,
  c("Nota_manej_s", "shannon_s", "area_s", "pland_tree_s")
)

cor14_PMR <- max_correlation(
  cor_PMR,
  c("Nota_manej_s", "contig_tree_s", "area_s", "pland_tree_s")
)

cor15_PMR <- max_correlation(
  cor_PMR,
  c("shannon_s", "contig_tree_s", "area_s", "pland_tree_s")
)


## =========================================================
## 12. PMR: VIF FOR EVERY MODEL
## =========================================================

vif1_PMR  <- max(car::vif(model1_PMR))
vif2_PMR  <- max(car::vif(model2_PMR))
vif3_PMR  <- max(car::vif(model3_PMR))
vif4_PMR  <- max(car::vif(model4_PMR))
vif5_PMR  <- max(car::vif(model5_PMR))
vif6_PMR  <- max(car::vif(model6_PMR))
vif7_PMR  <- max(car::vif(model7_PMR))
vif8_PMR  <- max(car::vif(model8_PMR))
vif9_PMR  <- max(car::vif(model9_PMR))
vif10_PMR <- max(car::vif(model10_PMR))
vif11_PMR <- max(car::vif(model11_PMR))
vif12_PMR <- max(car::vif(model12_PMR))
vif13_PMR <- max(car::vif(model13_PMR))
vif14_PMR <- max(car::vif(model14_PMR))
vif15_PMR <- max(car::vif(model15_PMR))


## =========================================================
## 13. PMR: AICc FOR EVERY MODEL
## =========================================================

aicc1_PMR  <- AICc_manual(model1_PMR)
aicc2_PMR  <- AICc_manual(model2_PMR)
aicc3_PMR  <- AICc_manual(model3_PMR)
aicc4_PMR  <- AICc_manual(model4_PMR)
aicc5_PMR  <- AICc_manual(model5_PMR)
aicc6_PMR  <- AICc_manual(model6_PMR)
aicc7_PMR  <- AICc_manual(model7_PMR)
aicc8_PMR  <- AICc_manual(model8_PMR)
aicc9_PMR  <- AICc_manual(model9_PMR)
aicc10_PMR <- AICc_manual(model10_PMR)
aicc11_PMR <- AICc_manual(model11_PMR)
aicc12_PMR <- AICc_manual(model12_PMR)
aicc13_PMR <- AICc_manual(model13_PMR)
aicc14_PMR <- AICc_manual(model14_PMR)
aicc15_PMR <- AICc_manual(model15_PMR)


## =========================================================
## 14. PMR: COMPLETE TABLE
## =========================================================

results_PMR <- data.frame(
  
  model = c(
    "model1_PMR",
    "model2_PMR",
    "model3_PMR",
    "model4_PMR",
    "model5_PMR",
    "model6_PMR",
    "model7_PMR",
    "model8_PMR",
    "model9_PMR",
    "model10_PMR",
    "model11_PMR",
    "model12_PMR",
    "model13_PMR",
    "model14_PMR",
    "model15_PMR"
  ),
  
  variables = c(
    
    "circle + management + Shannon + tree contiguity",
    "circle + management + Shannon + park area",
    "circle + management + Shannon + tree cover",
    
    "circle + management + tree contiguity + park area",
    "circle + management + tree contiguity + tree cover",
    "circle + management + park area + tree cover",
    
    "circle + Shannon + tree contiguity + park area",
    "circle + Shannon + tree contiguity + tree cover",
    "circle + Shannon + park area + tree cover",
    "circle + tree contiguity + park area + tree cover",
    
    "management + Shannon + tree contiguity + park area",
    "management + Shannon + tree contiguity + tree cover",
    "management + Shannon + park area + tree cover",
    "management + tree contiguity + park area + tree cover",
    
    "Shannon + tree contiguity + park area + tree cover"
  ),
  
  max_abs_correlation = c(
    cor1_PMR,
    cor2_PMR,
    cor3_PMR,
    cor4_PMR,
    cor5_PMR,
    cor6_PMR,
    cor7_PMR,
    cor8_PMR,
    cor9_PMR,
    cor10_PMR,
    cor11_PMR,
    cor12_PMR,
    cor13_PMR,
    cor14_PMR,
    cor15_PMR
  ),
  
  max_VIF = c(
    vif1_PMR,
    vif2_PMR,
    vif3_PMR,
    vif4_PMR,
    vif5_PMR,
    vif6_PMR,
    vif7_PMR,
    vif8_PMR,
    vif9_PMR,
    vif10_PMR,
    vif11_PMR,
    vif12_PMR,
    vif13_PMR,
    vif14_PMR,
    vif15_PMR
  ),
  
  AICc = c(
    aicc1_PMR,
    aicc2_PMR,
    aicc3_PMR,
    aicc4_PMR,
    aicc5_PMR,
    aicc6_PMR,
    aicc7_PMR,
    aicc8_PMR,
    aicc9_PMR,
    aicc10_PMR,
    aicc11_PMR,
    aicc12_PMR,
    aicc13_PMR,
    aicc14_PMR,
    aicc15_PMR
  )
)


## A model survives only if BOTH criteria are satisfied

results_PMR$admissible <-
  
  results_PMR$max_abs_correlation <= 0.60 &
  
  results_PMR$max_VIF <= 5


print(results_PMR)


## =========================================================
## 15. PMR: RANK ONLY ADMISSIBLE MODELS
## =========================================================

ranking_PMR <- results_PMR %>%
  
  filter(admissible == TRUE) %>%
  
  arrange(AICc) %>%
  
  mutate(
    
    delta_AICc =
      AICc - min(AICc),
    
    relative_likelihood =
      exp(-0.5 * delta_AICc),
    
    Akaike_weight =
      relative_likelihood /
      sum(relative_likelihood)
    
  )


print(ranking_PMR)


write.csv(
  results_PMR,
  "PMR_ALL_models_transparent.csv",
  row.names = FALSE
)


write.csv(
  ranking_PMR,
  "PMR_ADMISSIBLE_models_AICc.csv",
  row.names = FALSE
)


############################################################
############################################################
##
## PART II - ACTIVE RECREATION
##
############################################################
############################################################


## =========================================================
## 16. FIRST-STAGE PAR MODEL
## =========================================================

data_CES$recreation <-
  as.numeric(
    data_CES$act_active
  )


par_people <- data_CES %>%
  
  select(
    park,
    recreation,
    age_s,
    income_p_s,
    nature_dose_s
  ) %>%
  
  filter(
    complete.cases(
      recreation,
      age_s,
      income_p_s,
      nature_dose_s
    )
  )


model_people_PAR <- glmer(
  
  recreation ~
    age_s +
    income_p_s +
    nature_dose_s +
    (1 | park),
  
  data = par_people,
  
  family =
    binomial(
      link = "logit"
    ),
  
  control =
    glmerControl(
      optimizer = "bobyqa"
    )
)


summary(model_people_PAR)


## Extract adjusted park-specific signal

random_PAR <-
  ranef(model_people_PAR)$park


random_PAR <- data.frame(
  
  park =
    rownames(random_PAR),
  
  PAR_park_effect =
    random_PAR[, 1],
  
  row.names = NULL
)


random_PAR$park <-
  as.factor(
    random_PAR$park
  )


data_PAR <- park_predictors %>%
  
  inner_join(
    random_PAR,
    by = "park"
  )


## =========================================================
## 17. PAR CANDIDATE VARIABLES
##
## Seven variables from Table S3:
##
## 1 circle_s       = patch elongation / circularity
## 2 Equip_espo_s   = sports infrastructure
## 3 np6_s          = number herbaceous-shrub patches
## 4 pland6_s       = amount herbaceous-shrub cover
## 5 Amb_aqua_s     = quality aquatic environment
## 6 area_agua_s    = water-area proportion
## 7 presence_agua  = presence / absence water
##
## Again: NO protected variables.
## =========================================================


data_PAR_models <- data_PAR %>%
  
  filter(
    complete.cases(
      PAR_park_effect,
      circle_s,
      Equip_espo_s,
      np6_s,
      pland6_s,
      Amb_aqua_s,
      area_agua_s,
      presence_agua
    )
  )


cat(
  "\nParks used in every PAR candidate model:",
  nrow(data_PAR_models),
  "\n"
)


## =========================================================
## 18. PAR CORRELATION MATRIX
## =========================================================

cor_PAR <- cor(
  
  data_PAR_models %>%
    
    select(
      circle_s,
      Equip_espo_s,
      np6_s,
      pland6_s,
      Amb_aqua_s,
      area_agua_s,
      presence_agua
    )
)


round(
  cor_PAR,
  3
)


write.csv(
  cor_PAR,
  "PAR_candidate_correlations.csv"
)


## =========================================================
## 19. ALL 35 POSSIBLE FOUR-PREDICTOR PAR MODELS
##
## A = circle
## B = sports infrastructure
## C = number herbaceous patches
## D = herbaceous cover
## E = aquatic quality
## F = water-area proportion
## G = water presence
##
## 7 choose 4 = 35 models
## =========================================================


## A B C D
model1_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    Equip_espo_s +
    np6_s +
    pland6_s,
  data = data_PAR_models
)


## A B C E
model2_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    Equip_espo_s +
    np6_s +
    Amb_aqua_s,
  data = data_PAR_models
)


## A B C F
model3_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    Equip_espo_s +
    np6_s +
    area_agua_s,
  data = data_PAR_models
)


## A B C G
model4_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    Equip_espo_s +
    np6_s +
    presence_agua,
  data = data_PAR_models
)


## A B D E
model5_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    Equip_espo_s +
    pland6_s +
    Amb_aqua_s,
  data = data_PAR_models
)


## A B D F
model6_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    Equip_espo_s +
    pland6_s +
    area_agua_s,
  data = data_PAR_models
)


## A B D G
model7_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    Equip_espo_s +
    pland6_s +
    presence_agua,
  data = data_PAR_models
)


## A B E F
model8_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    Equip_espo_s +
    Amb_aqua_s +
    area_agua_s,
  data = data_PAR_models
)


## A B E G
model9_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    Equip_espo_s +
    Amb_aqua_s +
    presence_agua,
  data = data_PAR_models
)


## A B F G
model10_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    Equip_espo_s +
    area_agua_s +
    presence_agua,
  data = data_PAR_models
)


## A C D E
model11_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    np6_s +
    pland6_s +
    Amb_aqua_s,
  data = data_PAR_models
)


## A C D F
model12_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    np6_s +
    pland6_s +
    area_agua_s,
  data = data_PAR_models
)


## A C D G
model13_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    np6_s +
    pland6_s +
    presence_agua,
  data = data_PAR_models
)


## A C E F
model14_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    np6_s +
    Amb_aqua_s +
    area_agua_s,
  data = data_PAR_models
)


## A C E G
model15_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    np6_s +
    Amb_aqua_s +
    presence_agua,
  data = data_PAR_models
)


## A C F G
model16_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    np6_s +
    area_agua_s +
    presence_agua,
  data = data_PAR_models
)


## A D E F
model17_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    pland6_s +
    Amb_aqua_s +
    area_agua_s,
  data = data_PAR_models
)


## A D E G
model18_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    pland6_s +
    Amb_aqua_s +
    presence_agua,
  data = data_PAR_models
)


## A D F G
model19_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    pland6_s +
    area_agua_s +
    presence_agua,
  data = data_PAR_models
)


## A E F G
model20_PAR <- lm(
  PAR_park_effect ~
    circle_s +
    Amb_aqua_s +
    area_agua_s +
    presence_agua,
  data = data_PAR_models
)


## B C D E
model21_PAR <- lm(
  PAR_park_effect ~
    Equip_espo_s +
    np6_s +
    pland6_s +
    Amb_aqua_s,
  data = data_PAR_models
)


## B C D F
model22_PAR <- lm(
  PAR_park_effect ~
    Equip_espo_s +
    np6_s +
    pland6_s +
    area_agua_s,
  data = data_PAR_models
)


## B C D G
model23_PAR <- lm(
  PAR_park_effect ~
    Equip_espo_s +
    np6_s +
    pland6_s +
    presence_agua,
  data = data_PAR_models
)


## B C E F
model24_PAR <- lm(
  PAR_park_effect ~
    Equip_espo_s +
    np6_s +
    Amb_aqua_s +
    area_agua_s,
  data = data_PAR_models
)


## B C E G
model25_PAR <- lm(
  PAR_park_effect ~
    Equip_espo_s +
    np6_s +
    Amb_aqua_s +
    presence_agua,
  data = data_PAR_models
)


## B C F G
model26_PAR <- lm(
  PAR_park_effect ~
    Equip_espo_s +
    np6_s +
    area_agua_s +
    presence_agua,
  data = data_PAR_models
)


## B D E F
model27_PAR <- lm(
  PAR_park_effect ~
    Equip_espo_s +
    pland6_s +
    Amb_aqua_s +
    area_agua_s,
  data = data_PAR_models
)


## B D E G
model28_PAR <- lm(
  PAR_park_effect ~
    Equip_espo_s +
    pland6_s +
    Amb_aqua_s +
    presence_agua,
  data = data_PAR_models
)


## B D F G
model29_PAR <- lm(
  PAR_park_effect ~
    Equip_espo_s +
    pland6_s +
    area_agua_s +
    presence_agua,
  data = data_PAR_models
)


## B E F G
model30_PAR <- lm(
  PAR_park_effect ~
    Equip_espo_s +
    Amb_aqua_s +
    area_agua_s +
    presence_agua,
  data = data_PAR_models
)


## C D E F
model31_PAR <- lm(
  PAR_park_effect ~
    np6_s +
    pland6_s +
    Amb_aqua_s +
    area_agua_s,
  data = data_PAR_models
)


## C D E G
model32_PAR <- lm(
  PAR_park_effect ~
    np6_s +
    pland6_s +
    Amb_aqua_s +
    presence_agua,
  data = data_PAR_models
)


## C D F G
model33_PAR <- lm(
  PAR_park_effect ~
    np6_s +
    pland6_s +
    area_agua_s +
    presence_agua,
  data = data_PAR_models
)


## C E F G
model34_PAR <- lm(
  PAR_park_effect ~
    np6_s +
    Amb_aqua_s +
    area_agua_s +
    presence_agua,
  data = data_PAR_models
)


## D E F G
model35_PAR <- lm(
  PAR_park_effect ~
    pland6_s +
    Amb_aqua_s +
    area_agua_s +
    presence_agua,
  data = data_PAR_models
)


## =========================================================
## 20. PAR: CORRELATION INSIDE EACH MODEL
## =========================================================

cor1_PAR  <- max_correlation(cor_PAR, c("circle_s","Equip_espo_s","np6_s","pland6_s"))
cor2_PAR  <- max_correlation(cor_PAR, c("circle_s","Equip_espo_s","np6_s","Amb_aqua_s"))
cor3_PAR  <- max_correlation(cor_PAR, c("circle_s","Equip_espo_s","np6_s","area_agua_s"))
cor4_PAR  <- max_correlation(cor_PAR, c("circle_s","Equip_espo_s","np6_s","presence_agua"))

cor5_PAR  <- max_correlation(cor_PAR, c("circle_s","Equip_espo_s","pland6_s","Amb_aqua_s"))
cor6_PAR  <- max_correlation(cor_PAR, c("circle_s","Equip_espo_s","pland6_s","area_agua_s"))
cor7_PAR  <- max_correlation(cor_PAR, c("circle_s","Equip_espo_s","pland6_s","presence_agua"))

cor8_PAR  <- max_correlation(cor_PAR, c("circle_s","Equip_espo_s","Amb_aqua_s","area_agua_s"))
cor9_PAR  <- max_correlation(cor_PAR, c("circle_s","Equip_espo_s","Amb_aqua_s","presence_agua"))
cor10_PAR <- max_correlation(cor_PAR, c("circle_s","Equip_espo_s","area_agua_s","presence_agua"))

cor11_PAR <- max_correlation(cor_PAR, c("circle_s","np6_s","pland6_s","Amb_aqua_s"))
cor12_PAR <- max_correlation(cor_PAR, c("circle_s","np6_s","pland6_s","area_agua_s"))
cor13_PAR <- max_correlation(cor_PAR, c("circle_s","np6_s","pland6_s","presence_agua"))

cor14_PAR <- max_correlation(cor_PAR, c("circle_s","np6_s","Amb_aqua_s","area_agua_s"))
cor15_PAR <- max_correlation(cor_PAR, c("circle_s","np6_s","Amb_aqua_s","presence_agua"))
cor16_PAR <- max_correlation(cor_PAR, c("circle_s","np6_s","area_agua_s","presence_agua"))

cor17_PAR <- max_correlation(cor_PAR, c("circle_s","pland6_s","Amb_aqua_s","area_agua_s"))
cor18_PAR <- max_correlation(cor_PAR, c("circle_s","pland6_s","Amb_aqua_s","presence_agua"))
cor19_PAR <- max_correlation(cor_PAR, c("circle_s","pland6_s","area_agua_s","presence_agua"))

cor20_PAR <- max_correlation(cor_PAR, c("circle_s","Amb_aqua_s","area_agua_s","presence_agua"))

cor21_PAR <- max_correlation(cor_PAR, c("Equip_espo_s","np6_s","pland6_s","Amb_aqua_s"))
cor22_PAR <- max_correlation(cor_PAR, c("Equip_espo_s","np6_s","pland6_s","area_agua_s"))
cor23_PAR <- max_correlation(cor_PAR, c("Equip_espo_s","np6_s","pland6_s","presence_agua"))

cor24_PAR <- max_correlation(cor_PAR, c("Equip_espo_s","np6_s","Amb_aqua_s","area_agua_s"))
cor25_PAR <- max_correlation(cor_PAR, c("Equip_espo_s","np6_s","Amb_aqua_s","presence_agua"))
cor26_PAR <- max_correlation(cor_PAR, c("Equip_espo_s","np6_s","area_agua_s","presence_agua"))

cor27_PAR <- max_correlation(cor_PAR, c("Equip_espo_s","pland6_s","Amb_aqua_s","area_agua_s"))
cor28_PAR <- max_correlation(cor_PAR, c("Equip_espo_s","pland6_s","Amb_aqua_s","presence_agua"))
cor29_PAR <- max_correlation(cor_PAR, c("Equip_espo_s","pland6_s","area_agua_s","presence_agua"))

cor30_PAR <- max_correlation(cor_PAR, c("Equip_espo_s","Amb_aqua_s","area_agua_s","presence_agua"))

cor31_PAR <- max_correlation(cor_PAR, c("np6_s","pland6_s","Amb_aqua_s","area_agua_s"))
cor32_PAR <- max_correlation(cor_PAR, c("np6_s","pland6_s","Amb_aqua_s","presence_agua"))
cor33_PAR <- max_correlation(cor_PAR, c("np6_s","pland6_s","area_agua_s","presence_agua"))

cor34_PAR <- max_correlation(cor_PAR, c("np6_s","Amb_aqua_s","area_agua_s","presence_agua"))

cor35_PAR <- max_correlation(cor_PAR, c("pland6_s","Amb_aqua_s","area_agua_s","presence_agua"))


## =========================================================
## 21. PAR: VIF FOR EVERY MODEL
## =========================================================

vif1_PAR  <- max(car::vif(model1_PAR))
vif2_PAR  <- max(car::vif(model2_PAR))
vif3_PAR  <- max(car::vif(model3_PAR))
vif4_PAR  <- max(car::vif(model4_PAR))
vif5_PAR  <- max(car::vif(model5_PAR))
vif6_PAR  <- max(car::vif(model6_PAR))
vif7_PAR  <- max(car::vif(model7_PAR))
vif8_PAR  <- max(car::vif(model8_PAR))
vif9_PAR  <- max(car::vif(model9_PAR))
vif10_PAR <- max(car::vif(model10_PAR))
vif11_PAR <- max(car::vif(model11_PAR))
vif12_PAR <- max(car::vif(model12_PAR))
vif13_PAR <- max(car::vif(model13_PAR))
vif14_PAR <- max(car::vif(model14_PAR))
vif15_PAR <- max(car::vif(model15_PAR))
vif16_PAR <- max(car::vif(model16_PAR))
vif17_PAR <- max(car::vif(model17_PAR))
vif18_PAR <- max(car::vif(model18_PAR))
vif19_PAR <- max(car::vif(model19_PAR))
vif20_PAR <- max(car::vif(model20_PAR))
vif21_PAR <- max(car::vif(model21_PAR))
vif22_PAR <- max(car::vif(model22_PAR))
vif23_PAR <- max(car::vif(model23_PAR))
vif24_PAR <- max(car::vif(model24_PAR))
vif25_PAR <- max(car::vif(model25_PAR))
vif26_PAR <- max(car::vif(model26_PAR))
vif27_PAR <- max(car::vif(model27_PAR))
vif28_PAR <- max(car::vif(model28_PAR))
vif29_PAR <- max(car::vif(model29_PAR))
vif30_PAR <- max(car::vif(model30_PAR))
vif31_PAR <- max(car::vif(model31_PAR))
vif32_PAR <- max(car::vif(model32_PAR))
vif33_PAR <- max(car::vif(model33_PAR))
vif34_PAR <- max(car::vif(model34_PAR))
vif35_PAR <- max(car::vif(model35_PAR))


## =========================================================
## 22. PAR: AICc FOR EVERY MODEL
## =========================================================

aicc1_PAR  <- AICc_manual(model1_PAR)
aicc2_PAR  <- AICc_manual(model2_PAR)
aicc3_PAR  <- AICc_manual(model3_PAR)
aicc4_PAR  <- AICc_manual(model4_PAR)
aicc5_PAR  <- AICc_manual(model5_PAR)
aicc6_PAR  <- AICc_manual(model6_PAR)
aicc7_PAR  <- AICc_manual(model7_PAR)
aicc8_PAR  <- AICc_manual(model8_PAR)
aicc9_PAR  <- AICc_manual(model9_PAR)
aicc10_PAR <- AICc_manual(model10_PAR)
aicc11_PAR <- AICc_manual(model11_PAR)
aicc12_PAR <- AICc_manual(model12_PAR)
aicc13_PAR <- AICc_manual(model13_PAR)
aicc14_PAR <- AICc_manual(model14_PAR)
aicc15_PAR <- AICc_manual(model15_PAR)
aicc16_PAR <- AICc_manual(model16_PAR)
aicc17_PAR <- AICc_manual(model17_PAR)
aicc18_PAR <- AICc_manual(model18_PAR)
aicc19_PAR <- AICc_manual(model19_PAR)
aicc20_PAR <- AICc_manual(model20_PAR)
aicc21_PAR <- AICc_manual(model21_PAR)
aicc22_PAR <- AICc_manual(model22_PAR)
aicc23_PAR <- AICc_manual(model23_PAR)
aicc24_PAR <- AICc_manual(model24_PAR)
aicc25_PAR <- AICc_manual(model25_PAR)
aicc26_PAR <- AICc_manual(model26_PAR)
aicc27_PAR <- AICc_manual(model27_PAR)
aicc28_PAR <- AICc_manual(model28_PAR)
aicc29_PAR <- AICc_manual(model29_PAR)
aicc30_PAR <- AICc_manual(model30_PAR)
aicc31_PAR <- AICc_manual(model31_PAR)
aicc32_PAR <- AICc_manual(model32_PAR)
aicc33_PAR <- AICc_manual(model33_PAR)
aicc34_PAR <- AICc_manual(model34_PAR)
aicc35_PAR <- AICc_manual(model35_PAR)


## =========================================================
## 23. PAR: COMPLETE TABLE
## =========================================================

results_PAR <- data.frame(
  
  model = paste0(
    "model",
    1:35,
    "_PAR"
  ),
  
  variables = c(
    
    "circle + sports + NP herbaceous + PLAND herbaceous",
    "circle + sports + NP herbaceous + aquatic quality",
    "circle + sports + NP herbaceous + water area",
    "circle + sports + NP herbaceous + water presence",
    
    "circle + sports + PLAND herbaceous + aquatic quality",
    "circle + sports + PLAND herbaceous + water area",
    "circle + sports + PLAND herbaceous + water presence",
    
    "circle + sports + aquatic quality + water area",
    "circle + sports + aquatic quality + water presence",
    "circle + sports + water area + water presence",
    
    "circle + NP herbaceous + PLAND herbaceous + aquatic quality",
    "circle + NP herbaceous + PLAND herbaceous + water area",
    "circle + NP herbaceous + PLAND herbaceous + water presence",
    
    "circle + NP herbaceous + aquatic quality + water area",
    "circle + NP herbaceous + aquatic quality + water presence",
    "circle + NP herbaceous + water area + water presence",
    
    "circle + PLAND herbaceous + aquatic quality + water area",
    "circle + PLAND herbaceous + aquatic quality + water presence",
    "circle + PLAND herbaceous + water area + water presence",
    
    "circle + aquatic quality + water area + water presence",
    
    "sports + NP herbaceous + PLAND herbaceous + aquatic quality",
    "sports + NP herbaceous + PLAND herbaceous + water area",
    "sports + NP herbaceous + PLAND herbaceous + water presence",
    
    "sports + NP herbaceous + aquatic quality + water area",
    "sports + NP herbaceous + aquatic quality + water presence",
    "sports + NP herbaceous + water area + water presence",
    
    "sports + PLAND herbaceous + aquatic quality + water area",
    "sports + PLAND herbaceous + aquatic quality + water presence",
    "sports + PLAND herbaceous + water area + water presence",
    
    "sports + aquatic quality + water area + water presence",
    
    "NP herbaceous + PLAND herbaceous + aquatic quality + water area",
    "NP herbaceous + PLAND herbaceous + aquatic quality + water presence",
    "NP herbaceous + PLAND herbaceous + water area + water presence",
    
    "NP herbaceous + aquatic quality + water area + water presence",
    
    "PLAND herbaceous + aquatic quality + water area + water presence"
  ),
  
  max_abs_correlation = c(
    cor1_PAR, cor2_PAR, cor3_PAR, cor4_PAR, cor5_PAR,
    cor6_PAR, cor7_PAR, cor8_PAR, cor9_PAR, cor10_PAR,
    cor11_PAR, cor12_PAR, cor13_PAR, cor14_PAR, cor15_PAR,
    cor16_PAR, cor17_PAR, cor18_PAR, cor19_PAR, cor20_PAR,
    cor21_PAR, cor22_PAR, cor23_PAR, cor24_PAR, cor25_PAR,
    cor26_PAR, cor27_PAR, cor28_PAR, cor29_PAR, cor30_PAR,
    cor31_PAR, cor32_PAR, cor33_PAR, cor34_PAR, cor35_PAR
  ),
  
  max_VIF = c(
    vif1_PAR, vif2_PAR, vif3_PAR, vif4_PAR, vif5_PAR,
    vif6_PAR, vif7_PAR, vif8_PAR, vif9_PAR, vif10_PAR,
    vif11_PAR, vif12_PAR, vif13_PAR, vif14_PAR, vif15_PAR,
    vif16_PAR, vif17_PAR, vif18_PAR, vif19_PAR, vif20_PAR,
    vif21_PAR, vif22_PAR, vif23_PAR, vif24_PAR, vif25_PAR,
    vif26_PAR, vif27_PAR, vif28_PAR, vif29_PAR, vif30_PAR,
    vif31_PAR, vif32_PAR, vif33_PAR, vif34_PAR, vif35_PAR
  ),
  
  AICc = c(
    aicc1_PAR, aicc2_PAR, aicc3_PAR, aicc4_PAR, aicc5_PAR,
    aicc6_PAR, aicc7_PAR, aicc8_PAR, aicc9_PAR, aicc10_PAR,
    aicc11_PAR, aicc12_PAR, aicc13_PAR, aicc14_PAR, aicc15_PAR,
    aicc16_PAR, aicc17_PAR, aicc18_PAR, aicc19_PAR, aicc20_PAR,
    aicc21_PAR, aicc22_PAR, aicc23_PAR, aicc24_PAR, aicc25_PAR,
    aicc26_PAR, aicc27_PAR, aicc28_PAR, aicc29_PAR, aicc30_PAR,
    aicc31_PAR, aicc32_PAR, aicc33_PAR, aicc34_PAR, aicc35_PAR
  )
)


results_PAR$admissible <-
  
  results_PAR$max_abs_correlation <= 0.60 &
  
  results_PAR$max_VIF <= 5


print(results_PAR)


## =========================================================
## 24. PAR: RANK ONLY ADMISSIBLE MODELS
## =========================================================

ranking_PAR <- results_PAR %>%
  
  filter(admissible == TRUE) %>%
  
  arrange(AICc) %>%
  
  mutate(
    
    delta_AICc =
      AICc - min(AICc),
    
    relative_likelihood =
      exp(-0.5 * delta_AICc),
    
    Akaike_weight =
      relative_likelihood /
      sum(relative_likelihood)
    
  )


print(ranking_PAR)


write.csv(
  results_PAR,
  "PAR_ALL_models_transparent.csv",
  row.names = FALSE
)


write.csv(
  ranking_PAR,
  "PAR_ADMISSIBLE_models_AICc.csv",
  row.names = FALSE
)


############################################################
## 25. INSPECT THE WINNERS
############################################################


## Look at the rankings first

ranking_PMR
ranking_PAR


## THEN explicitly inspect the winning model.
##
## For example, IF model1_PMR wins:
#
# summary(model1_PMR)
# car::vif(model1_PMR)
#
## IF another model wins, change the model name.
##
## Example:
#
# summary(model3_PMR)
# car::vif(model3_PMR)


############################################################
## END
############################################################