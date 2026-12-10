############################################################
# MANUSCRIPT TIME-POINT CONVENTION
#
# The master dataset retains legacy internal variable names T0-T4.
# For the submitted manuscript, these correspond to:
#   internal T0 = manuscript T1 (baseline)
#   internal T1 = manuscript T2
#   internal T2 = manuscript T3
#   internal T3 = manuscript T4
#   internal T4 = manuscript T5
#
# This is a labeling change only. The observations, baseline
# covariate, MMRM specification, MI procedure, and numerical
# estimates are unchanged.
############################################################

############################################################
# FINAL RESTING NRS ANALYSIS
#
# Baseline:
#   RestNRS_T0
#
# Repeated post-baseline outcomes:
#   RestNRS_T1 - RestNRS_T4
#
# Model:
#   RestNRS ~ Group * Time + RestNRS_T0 + us(Time | ID)
#
# Analyses:
#   1. Observed-data ITT-MMRM
#   2. PP-MMRM
#   3. MI-ITT-MMRM
#
# Covariance:
#   Marginal unstructured covariance
#   NO random intercept
#
# Estimation:
#   REML + Kenward-Roger
#
# MI:
#   PMM, m=50, maxit=20
#   RestNRS_T0-T4 all eligible for PMM
#   Full randomized MI-ITT target N = 76
#
# Contrast:
#   E - M
############################################################


############################################################
# 0. Packages
############################################################

library(mmrm)
library(emmeans)
library(mice)
library(dplyr)
library(tidyr)
library(tibble)


############################################################
# 1. Read master dataset
############################################################

dat <- readRDS("Master_RCT_76.rds")


############################################################
# 2. Prepare analysis dataset
############################################################

rest <- dat %>%
  transmute(
    
    ID = as.integer(ID),
    
    Group = factor(
      Group,
      levels = c("M", "E")
    ),
    
    PP = as.logical(PP),
    
    RestNRS_T0 = as.numeric(RestNRS_T0),
    RestNRS_T1 = as.numeric(RestNRS_T1),
    RestNRS_T2 = as.numeric(RestNRS_T2),
    RestNRS_T3 = as.numeric(RestNRS_T3),
    RestNRS_T4 = as.numeric(RestNRS_T4)
  )


############################################################
# 3. Basic checks
############################################################

stopifnot(nrow(rest) == 76)

stopifnot(
  length(unique(rest$ID)) == 76
)

stopifnot(
  sum(rest$Group == "E") == 38,
  sum(rest$Group == "M") == 38
)

stopifnot(
  sum(rest$PP & rest$Group == "E") == 30,
  sum(rest$PP & rest$Group == "M") == 30
)


cat("\n")
cat("====================================================\n")
cat("RESTING NRS DATA CHECK\n")
cat("====================================================\n")


cat("\nAvailability by randomized group:\n")

Rest_availability <- rest %>%
  group_by(Group) %>%
  summarise(
    
    Randomized_N = n(),
    
    T0_N = sum(!is.na(RestNRS_T0)),
    T1_N = sum(!is.na(RestNRS_T1)),
    T2_N = sum(!is.na(RestNRS_T2)),
    T3_N = sum(!is.na(RestNRS_T3)),
    T4_N = sum(!is.na(RestNRS_T4)),
    
    all_postbaseline_missing =
      sum(
        is.na(RestNRS_T1) &
          is.na(RestNRS_T2) &
          is.na(RestNRS_T3) &
          is.na(RestNRS_T4)
      ),
    
    .groups = "drop"
  )

print(Rest_availability)


############################################################
# IMPORTANT
#
# Baseline must be available for participants entering
# baseline-adjusted observed-data MMRM.
############################################################

cat("\nBaseline RestNRS_T0 missing:\n")

print(
  rest %>%
    count(
      Group,
      baseline_missing = is.na(RestNRS_T0)
    )
)


############################################################
# 4. Wide -> long
#
# T0 stays as baseline covariate.
# Only T1-T4 become repeated outcomes.
############################################################

make_rest_long <- function(dat_wide) {
  
  dat_wide %>%
    
    select(
      ID,
      Group,
      RestNRS_T0,
      RestNRS_T1,
      RestNRS_T2,
      RestNRS_T3,
      RestNRS_T4
    ) %>%
    
    pivot_longer(
      
      cols = c(
        RestNRS_T1,
        RestNRS_T2,
        RestNRS_T3,
        RestNRS_T4
      ),
      
      names_to = "Time",
      
      values_to = "RestNRS"
    ) %>%
    
    mutate(
      
      ID = factor(ID),
      
      Group = factor(
        Group,
        levels = c("M", "E")
      ),
      
      Time = factor(
        
        Time,
        
        levels = c(
          "RestNRS_T1",
          "RestNRS_T2",
          "RestNRS_T3",
          "RestNRS_T4"
        ),
        
        labels = c(
          "T1",
          "T2",
          "T3",
          "T4"
        )
      )
    )
}


############################################################
# 5. MMRM fitting function
############################################################

fit_rest_mmrm <- function(dat_wide) {
  
  dat_long <- make_rest_long(
    dat_wide
  )
  
  
  mmrm(
    
    RestNRS ~
      Group * Time +
      RestNRS_T0 +
      us(Time | ID),
    
    data = dat_long,
    
    reml = TRUE,
    
    method = "Kenward-Roger"
  )
}


############################################################
# 6. E - M contrast function
############################################################

get_rest_contrasts <- function(fit) {
  
  emm <- emmeans(
    fit,
    ~ Group | Time
  )
  
  
  ct <- contrast(
    
    emm,
    
    method = list(
      "E - M" = c(-1, 1)
    ),
    
    by = "Time",
    
    adjust = "none"
  )
  
  
  as.data.frame(
    summary(
      ct,
      infer = c(TRUE, TRUE)
    )
  )
}


############################################################
# ==========================================================
# PART A
# OBSERVED-DATA ITT-MMRM
# ==========================================================
############################################################


############################################################
# 7. Fit ITT model
############################################################

fit_rest_itt <- fit_rest_mmrm(
  rest
)


cat("\n")
cat("====================================================\n")
cat("OBSERVED-DATA ITT RESTING NRS MMRM\n")
cat("====================================================\n")

print(
  summary(fit_rest_itt)
)


############################################################
# 8. Joint tests
############################################################

joint_itt <- joint_tests(
  fit_rest_itt
)


cat("\nITT joint tests:\n")

print(
  joint_itt
)


itt_interaction <- as.data.frame(
  joint_itt
) %>%
  filter(
    `model term` == "Group:Time"
  )


############################################################
# 9. ITT time-specific E-M
############################################################

itt_ct <- get_rest_contrasts(
  fit_rest_itt
)


ITT_result <- itt_ct %>%
  transmute(
    
    Analysis =
      "Observed ITT-MMRM",
    
    Time =
      as.character(Time),
    
    Contrast =
      contrast,
    
    Estimate =
      estimate,
    
    SE =
      SE,
    
    DF =
      df,
    
    Lower_95CI =
      lower.CL,
    
    Upper_95CI =
      upper.CL,
    
    t_value =
      t.ratio,
    
    P_value =
      p.value
  )


cat("\nITT E-M contrasts:\n")




############################################################
# 10. ITT covariance
############################################################

cat("\nITT unstructured covariance:\n")

print(
  VarCorr(
    fit_rest_itt
  )
)


############################################################
# ==========================================================
# PART B
# PP-MMRM
# ==========================================================
############################################################


############################################################
# 11. PP dataset
############################################################

rest_pp <- rest %>%
  filter(PP)


stopifnot(
  nrow(rest_pp) == 60
)


cat("\n")
cat("====================================================\n")
cat("PP RESTING NRS DATA CHECK\n")
cat("====================================================\n")


print(
  rest_pp %>%
    group_by(Group) %>%
    summarise(
      
      N = n(),
      
      T0_N =
        sum(!is.na(RestNRS_T0)),
      
      T1_N =
        sum(!is.na(RestNRS_T1)),
      
      T2_N =
        sum(!is.na(RestNRS_T2)),
      
      T3_N =
        sum(!is.na(RestNRS_T3)),
      
      T4_N =
        sum(!is.na(RestNRS_T4)),
      
      .groups = "drop"
    )
)


############################################################
# 12. Fit PP model
############################################################

fit_rest_pp <- fit_rest_mmrm(
  rest_pp
)


cat("\n")
cat("====================================================\n")
cat("PP RESTING NRS MMRM\n")
cat("====================================================\n")

print(
  summary(fit_rest_pp)
)


############################################################
# 13. PP joint tests
############################################################

joint_pp <- joint_tests(
  fit_rest_pp
)


cat("\nPP joint tests:\n")

print(
  joint_pp
)


pp_interaction <- as.data.frame(
  joint_pp
) %>%
  filter(
    `model term` == "Group:Time"
  )


############################################################
# 14. PP contrasts
############################################################

pp_ct <- get_rest_contrasts(
  fit_rest_pp
)


PP_result <- pp_ct %>%
  transmute(
    
    Analysis =
      "PP-MMRM",
    
    Time =
      as.character(Time),
    
    Contrast =
      contrast,
    
    Estimate =
      estimate,
    
    SE =
      SE,
    
    DF =
      df,
    
    Lower_95CI =
      lower.CL,
    
    Upper_95CI =
      upper.CL,
    
    t_value =
      t.ratio,
    
    P_value =
      p.value
  )


cat("\nPP E-M contrasts:\n")




############################################################
# 15. PP covariance
############################################################

cat("\nPP unstructured covariance:\n")

print(
  VarCorr(
    fit_rest_pp
  )
)


############################################################
# ==========================================================
# PART C
# MI-ITT-MMRM
# ==========================================================
############################################################


############################################################
# 16. Prepare MI dataset
#
# FINAL MI SPECIFICATION
#
# RestNRS_T0-T4:
#   all eligible for PMM when missing
#
# ID and randomized Group:
#   NOT imputed
#
# Predictors for each Resting NRS variable:
#   randomized Group
#   all other Resting NRS time points
#
# ID is excluded as a predictor.
#
# Rationale:
#   RestNRS_T0 is the baseline covariate in the MMRM. Because
#   baseline T0 is missing for some randomized participants,
#   leaving T0 unimputed would exclude them from every
#   baseline-adjusted MI-MMRM. Imputing T0 together with T1-T4
#   permits the MI-ITT sensitivity analysis to retain all 76
#   randomized participants.
############################################################

imp_data <- rest %>%
  select(
    ID,
    Group,
    RestNRS_T0,
    RestNRS_T1,
    RestNRS_T2,
    RestNRS_T3,
    RestNRS_T4
  )


cat("\n")
cat("====================================================\n")
cat("RESTING NRS MI MISSING PATTERN\n")
cat("====================================================\n")

print(
  md.pattern(
    imp_data,
    plot = FALSE
  )
)


############################################################
# 17. Initialize MICE
############################################################

ini <- mice(
  imp_data,
  maxit = 0,
  printFlag = FALSE
)

meth <- ini$method
pred <- ini$predictorMatrix


############################################################
# 18. Imputation methods
#
# ID and Group are fixed/non-imputed variables.
# RestNRS_T0-T4 are all imputed with PMM when missing.
############################################################

meth["ID"] <- ""
meth["Group"] <- ""

rest_vars <- c(
  "RestNRS_T0",
  "RestNRS_T1",
  "RestNRS_T2",
  "RestNRS_T3",
  "RestNRS_T4"
)

meth[rest_vars] <- "pmm"


############################################################
# 19. Predictor matrix
#
# Each RestNRS time point is predicted by randomized Group
# plus all other RestNRS time points. ID is never a predictor.
############################################################

pred[,] <- 0

for (v in rest_vars) {
  other_rest <- setdiff(
    rest_vars,
    v
  )

  pred[
    v,
    c(
      "Group",
      other_rest
    )
  ] <- 1
}

# ID never predicts any imputed variable.
pred[, "ID"] <- 0

# ID and Group themselves are not imputed.
pred["ID", ] <- 0
pred["Group", ] <- 0


############################################################
# 20. MI specification audit
############################################################

cat("\n")
cat("====================================================\n")
cat("RESTING NRS MI METHOD\n")
cat("====================================================\n")
print(meth)

cat("\n")
cat("====================================================\n")
cat("RESTING NRS MI PREDICTOR MATRIX\n")
cat("====================================================\n")
print(pred)

# Hard checks: baseline T0 and all postbaseline NRS variables
# must be eligible for PMM, while ID/Group remain non-imputed.
stopifnot(
  all(meth[rest_vars] == "pmm"),
  meth["ID"] == "",
  meth["Group"] == "",
  all(pred[, "ID"] == 0),
  all(pred["ID", ] == 0),
  all(pred["Group", ] == 0)
)


############################################################
# 21. Multiple imputation
############################################################

set.seed(
  20260907
)


imp_rest <- mice(
  
  imp_data,
  
  m = 50,
  
  maxit = 20,
  
  method = meth,
  
  predictorMatrix = pred,
  
  seed = 20260907,
  
  printFlag = FALSE
)


cat("\n")
cat("====================================================\n")
cat("RESTING NRS MI COMPLETED\n")
cat("====================================================\n")

cat(
  "m =",
  imp_rest$m,
  "\n"
)


############################################################
# 22. Completed-dataset checks
############################################################

completed_rest_1 <- complete(
  imp_rest,
  action = 1
)

cat("\nMissing values in imputation 1:\n")
print(
  colSums(
    is.na(
      completed_rest_1
    )
  )
)

cat("\nCompleted dataset 1 N =", nrow(completed_rest_1), "\n")

# The first completed dataset must contain all 76 randomized
# participants and no missing RestNRS_T0-T4 values.
stopifnot(
  nrow(completed_rest_1) == 76,
  all(
    colSums(
      is.na(
        completed_rest_1[
          c(
            "RestNRS_T0",
            "RestNRS_T1",
            "RestNRS_T2",
            "RestNRS_T3",
            "RestNRS_T4"
          )
        ]
      )
    ) == 0
  )
)

# Verify the same condition in every imputed dataset.
mi_completion_check <- lapply(
  seq_len(imp_rest$m),
  function(i) {
    di <- complete(imp_rest, action = i)
    c(
      N = nrow(di),
      Missing_RestNRS = sum(
        is.na(
          di[
            c(
              "RestNRS_T0",
              "RestNRS_T1",
              "RestNRS_T2",
              "RestNRS_T3",
              "RestNRS_T4"
            )
          ]
        )
      )
    )
  }
)

mi_completion_check <- do.call(
  rbind,
  mi_completion_check
)

stopifnot(
  all(mi_completion_check[, "N"] == 76),
  all(mi_completion_check[, "Missing_RestNRS"] == 0)
)

cat(
  "All",
  imp_rest$m,
  "completed datasets contain N = 76 with no missing RestNRS_T0-T4 values.\n"
)


############################################################
# 23. MICE diagnostics
############################################################

plot(
  imp_rest
)


############################################################
# 24. Fit MMRM across imputations
############################################################

fit_rest_mi <- vector(
  
  mode = "list",
  
  length = imp_rest$m
)


for (
  i in seq_len(
    imp_rest$m
  )
) {
  
  dat_i <- complete(
    imp_rest,
    i
  )
  
  
  dat_i <- dat_i %>%
    mutate(
      
      ID = as.integer(ID),
      
      Group = factor(
        Group,
        levels = c("M", "E")
      )
    )
  
  
  fit_rest_mi[[i]] <- fit_rest_mmrm(
    dat_i
  )
}


cat(
  "\nSuccessfully fitted",
  length(fit_rest_mi),
  "MI-MMRMs.\n"
)


############################################################
# 25. Scalar Rubin + Barnard-Rubin pooling
############################################################

pool_scalar_BR <- function(
    q,
    u,
    dfcom
) {
  
  m <- length(q)
  
  dfcom_used <- mean(
    dfcom,
    na.rm = TRUE
  )
  
  
  qbar <- mean(q)
  
  ubar <- mean(u)
  
  b <- var(q)
  
  
  total_var <-
    ubar +
    (1 + 1 / m) * b
  
  
  se <- sqrt(
    total_var
  )
  
  
  if (b == 0) {
    
    r <- 0
    
    lambda <- 0
    
  } else {
    
    r <-
      ((1 + 1 / m) * b) /
      ubar
    
    
    lambda <-
      ((1 + 1 / m) * b) /
      total_var
  }
  
  
  if (lambda == 0) {
    
    df_old <- Inf
    
  } else {
    
    df_old <-
      (m - 1) /
      lambda^2
  }
  
  
  df_obs <-
    ((dfcom_used + 1) /
       (dfcom_used + 3)) *
    dfcom_used *
    (1 - lambda)
  
  
  if (is.infinite(df_old)) {
    
    df_BR <- df_obs
    
  } else {
    
    df_BR <-
      1 /
      (
        1 / df_old +
          1 / df_obs
      )
  }
  
  
  t_value <-
    qbar /
    se
  
  
  p_value <-
    2 *
    pt(
      abs(t_value),
      df = df_BR,
      lower.tail = FALSE
    )
  
  
  crit <-
    qt(
      0.975,
      df = df_BR
    )
  
  
  tibble(
    
    Estimate =
      qbar,
    
    SE =
      se,
    
    DF =
      df_BR,
    
    Lower_95CI =
      qbar - crit * se,
    
    Upper_95CI =
      qbar + crit * se,
    
    t_value =
      t_value,
    
    P_value =
      p_value,
    
    Within_variance =
      ubar,
    
    Between_variance =
      b,
    
    Complete_data_DF =
      dfcom_used
  )
}


############################################################
# 26. Extract time-specific E-M from each imputation
############################################################

M <- imp_rest$m


time_list <- c(
  "T1",
  "T2",
  "T3",
  "T4"
)


MI_time_results <- list()


for (tt in time_list) {
  
  q <- numeric(M)
  
  u <- numeric(M)
  
  dfcom <- numeric(M)
  
  
  for (
    i in seq_len(M)
  ) {
    
    fit_i <- fit_rest_mi[[i]]
    
    
    emm_i <- emmeans(
      fit_i,
      ~ Group | Time
    )
    
    
    diff_i <- contrast(
      
      emm_i,
      
      method = list(
        "E - M" = c(-1, 1)
      ),
      
      by = "Time",
      
      adjust = "none"
    )
    
    
    tab_i <- as.data.frame(
      summary(
        diff_i,
        infer = c(TRUE, TRUE)
      )
    )
    
    
    row_i <- tab_i[
      tab_i$Time == tt,
    ]
    
    
    q[i] <- row_i$estimate
    
    u[i] <- row_i$SE^2
    
    dfcom[i] <- row_i$df
  }
  
  
  tmp <- pool_scalar_BR(
    
    q = q,
    
    u = u,
    
    dfcom = dfcom
  ) %>%
    
    mutate(
      
      Analysis =
        "MI-ITT-MMRM",
      
      Time =
        tt,
      
      Contrast =
        "E - M",
      
      .before = 1
    )
  
  
  MI_time_results[[tt]] <- tmp
}


MI_result <- bind_rows(
  MI_time_results
)


cat("\n")
cat("====================================================\n")
cat("MI-ITT RESTING NRS TIME-SPECIFIC RESULTS\n")
cat("====================================================\n")

print(
  MI_result,
  width = Inf
)


############################################################
# 27. MI Group × Time interaction
#
# With T1 as reference, interaction coefficients:
#
# GroupE:TimeT2
# GroupE:TimeT3
# GroupE:TimeT4
#
# q = 3
############################################################

interaction_names <- c(
  "GroupE:TimeT2",
  "GroupE:TimeT3",
  "GroupE:TimeT4"
)


q_dim <- length(
  interaction_names
)


Q_list <- vector(
  "list",
  M
)


U_list <- vector(
  "list",
  M
)


for (
  i in seq_len(M)
) {
  
  b_i <- coef(
    fit_rest_mi[[i]]
  )
  
  
  V_i <- as.matrix(
    vcov(
      fit_rest_mi[[i]]
    )
  )
  
  
  Q_list[[i]] <-
    b_i[
      interaction_names
    ]
  
  
  U_list[[i]] <-
    V_i[
      interaction_names,
      interaction_names,
      drop = FALSE
    ]
}


############################################################
# 28. Multivariate Rubin pooling
############################################################

Q_mat <- do.call(
  rbind,
  Q_list
)


Q_bar <- colMeans(
  Q_mat
)


U_bar <- Reduce(
  "+",
  U_list
) / M


B <- cov(
  Q_mat
)


T_mat <-
  U_bar +
  (1 + 1 / M) * B


Wald_chisq <- as.numeric(
  
  t(Q_bar) %*%
    solve(T_mat) %*%
    Q_bar
)


Wald_df <- q_dim


Wald_P <- pchisq(
  
  Wald_chisq,
  
  df = Wald_df,
  
  lower.tail = FALSE
)


MI_interaction <- tibble(
  
  Analysis =
    "MI-ITT-MMRM",
  
  Term =
    "Group × Time",
  
  Test =
    "Pooled multivariate Wald chi-square",
  
  Statistic =
    Wald_chisq,
  
  DF =
    Wald_df,
  
  P_value =
    Wald_P
)


cat("\n")
cat("====================================================\n")
cat("MI GROUP × TIME\n")
cat("====================================================\n")

print(
  MI_interaction
)


############################################################
# ==========================================================
# PART D
# FINAL RESULTS
# ==========================================================
############################################################


############################################################
# 29. Combine contrasts
############################################################

MI_result_clean <- MI_result %>%
  select(
    
    Analysis,
    
    Time,
    
    Contrast,
    
    Estimate,
    
    SE,
    
    DF,
    
    Lower_95CI,
    
    Upper_95CI,
    
    t_value,
    
    P_value
  )



############################################################
# Convert INTERNAL model time labels to MANUSCRIPT labels
# before assembling/exporting result tables.
#
# Internal repeated T1-T4 = manuscript T2-T5.
# The internal baseline T0 is reported as manuscript T1
# in the raw descriptive summary.
############################################################

to_manuscript_time <- function(x) {
  dplyr::recode(
    as.character(x),
    "T1" = "T2",
    "T2" = "T3",
    "T3" = "T4",
    "T4" = "T5"
  )
}

ITT_result <- ITT_result %>%
  mutate(Time = to_manuscript_time(Time))

PP_result <- PP_result %>%
  mutate(Time = to_manuscript_time(Time))

MI_result_clean <- MI_result_clean %>%
  mutate(Time = to_manuscript_time(Time))

# Keep the detailed MI export consistent with manuscript labels.
MI_result <- MI_result %>%
  mutate(Time = to_manuscript_time(Time))


Final_RestNRS_contrasts <- bind_rows(
  
  ITT_result,
  
  PP_result,
  
  MI_result_clean
)


cat("\n")
cat("####################################################\n")
cat("#      FINAL RESTING NRS CONTRAST RESULTS          #\n")
cat("####################################################\n")



############################################################
# 30. Interaction table
############################################################

ITT_interaction_final <- itt_interaction %>%
  transmute(
    
    Analysis =
      "Observed ITT-MMRM",
    
    Term =
      "Group × Time",
    
    Test =
      "F",
    
    Statistic =
      F.ratio,
    
    df1 =
      df1,
    
    df2 =
      df2,
    
    P_value =
      p.value
  )


PP_interaction_final <- pp_interaction %>%
  transmute(
    
    Analysis =
      "PP-MMRM",
    
    Term =
      "Group × Time",
    
    Test =
      "F",
    
    Statistic =
      F.ratio,
    
    df1 =
      df1,
    
    df2 =
      df2,
    
    P_value =
      p.value
  )


MI_interaction_final <- MI_interaction %>%
  transmute(
    
    Analysis,
    
    Term,
    
    Test,
    
    Statistic,
    
    df1 =
      DF,
    
    df2 =
      NA_real_,
    
    P_value
  )


Final_RestNRS_interaction <- bind_rows(
  
  ITT_interaction_final,
  
  PP_interaction_final,
  
  MI_interaction_final
)


cat("\n")
cat("####################################################\n")
cat("#        FINAL RESTING NRS INTERACTION             #\n")
cat("####################################################\n")




############################################################
# 31. Raw descriptive statistics
#
# Include baseline T0 plus T1-T4
############################################################

Rest_raw_summary <- rest %>%
  
  pivot_longer(
    
    cols = c(
      RestNRS_T0,
      RestNRS_T1,
      RestNRS_T2,
      RestNRS_T3,
      RestNRS_T4
    ),
    
    names_to =
      "Time",
    
    values_to =
      "RestNRS"
  ) %>%
  
  mutate(
    
    Time = factor(
      
      Time,
      
      levels = c(
        "RestNRS_T0",
        "RestNRS_T1",
        "RestNRS_T2",
        "RestNRS_T3",
        "RestNRS_T4"
      ),
      
      labels = c(
          "T1",
          "T2",
          "T3",
          "T4",
          "T5"
        )
    )
  ) %>%
  
  filter(
    !is.na(RestNRS)
  ) %>%
  
  group_by(
    Time,
    Group
  ) %>%
  
  summarise(
    
    N =
      n(),
    
    Mean =
      mean(RestNRS),
    
    SD =
      sd(RestNRS),
    
    Median =
      median(RestNRS),
    
    Q1 =
      quantile(
        RestNRS,
        0.25
      ),
    
    Q3 =
      quantile(
        RestNRS,
        0.75
      ),
    
    .groups =
      "drop"
  )


cat("\n")
cat("====================================================\n")
cat("RAW RESTING NRS SUMMARY\n")
cat("====================================================\n")




############################################################
# 32. Save results
############################################################

saveRDS(
  fit_rest_itt,
  "RestNRS_Observed_ITT_MMRM_fit.rds"
)


saveRDS(
  fit_rest_pp,
  "RestNRS_PP_MMRM_fit.rds"
)


saveRDS(
  imp_rest,
  "RestNRS_MI_50_mice.rds"
)


saveRDS(
  fit_rest_mi,
  "RestNRS_MI_50_MMRM_fits.rds"
)


saveRDS(
  Final_RestNRS_contrasts,
  "RestNRS_Final_contrasts.rds"
)


saveRDS(
  Final_RestNRS_interaction,
  "RestNRS_Final_interaction.rds"
)


############################################################
# 33. CSV output
############################################################

write.csv(
  
  Final_RestNRS_contrasts,
  
  "RestNRS_Final_contrasts.csv",
  
  row.names = FALSE
)


write.csv(
  
  Final_RestNRS_interaction,
  
  "RestNRS_Final_interaction.csv",
  
  row.names = FALSE
)


write.csv(
  
  Rest_raw_summary,
  
  "RestNRS_raw_summary.csv",
  
  row.names = FALSE
)


write.csv(
  
  MI_result,
  
  "RestNRS_MI_ITT_detailed_results.csv",
  
  row.names = FALSE
)


############################################################
# 34. Reproducibility
############################################################

capture.output(
  
  sessionInfo(),
  
  file =
    "RestNRS_analysis_sessionInfo.txt"
)


############################################################
# 35. Final output
############################################################

cat("\n")
cat("====================================================\n")
cat("RESTING NRS ANALYSIS COMPLETED\n")
cat("====================================================\n")


cat("\nFinal contrasts:\n")

print(
  Final_RestNRS_contrasts,
  width = Inf
)


cat("\nFinal interaction:\n")

print(
  Final_RestNRS_interaction,
  width = Inf
)


cat("\nMI interaction:\n")

print(
  MI_interaction,
  width = Inf
)