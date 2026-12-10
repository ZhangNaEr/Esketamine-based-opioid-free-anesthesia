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
# FINAL MOVEMENT-EVOKED NRS ANALYSIS
#
# Baseline covariate:
#   MoveNRS_T0
#
# Repeated post-baseline outcomes:
#   MoveNRS_T1 - MoveNRS_T4
#
# Model:
#   MoveNRS ~ Group * Time + MoveNRS_T0 + us(Time | ID)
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
#   PMM
#   m = 50
#   maxit = 20
#
# IMPORTANT:
#   T0 has some missing values, therefore T0 is also imputed
#   in MI so that all 76 randomized participants can remain
#   in the MI-ITT analysis.
############################################################

options(width = 10000)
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
# 2. Prepare Movement NRS dataset
############################################################

move <- dat %>%
  transmute(
    
    ID = as.integer(ID),
    
    Group = factor(
      Group,
      levels = c("M", "E")
    ),
    
    PP = as.logical(PP),
    
    MoveNRS_T0 = as.numeric(MoveNRS_T0),
    MoveNRS_T1 = as.numeric(MoveNRS_T1),
    MoveNRS_T2 = as.numeric(MoveNRS_T2),
    MoveNRS_T3 = as.numeric(MoveNRS_T3),
    MoveNRS_T4 = as.numeric(MoveNRS_T4)
  )


############################################################
# 3. Basic checks
############################################################

stopifnot(
  nrow(move) == 76,
  length(unique(move$ID)) == 76,
  sum(move$Group == "E") == 38,
  sum(move$Group == "M") == 38,
  sum(move$PP & move$Group == "E") == 30,
  sum(move$PP & move$Group == "M") == 30
)


cat("\n====================================================\n")
cat("MOVEMENT-EVOKED NRS DATA CHECK\n")
cat("====================================================\n")


Move_availability <- move %>%
  group_by(Group) %>%
  summarise(
    
    Randomized_N = n(),
    
    T0_N = sum(!is.na(MoveNRS_T0)),
    T1_N = sum(!is.na(MoveNRS_T1)),
    T2_N = sum(!is.na(MoveNRS_T2)),
    T3_N = sum(!is.na(MoveNRS_T3)),
    T4_N = sum(!is.na(MoveNRS_T4)),
    
    all_postbaseline_missing =
      sum(
        is.na(MoveNRS_T1) &
          is.na(MoveNRS_T2) &
          is.na(MoveNRS_T3) &
          is.na(MoveNRS_T4)
      ),
    
    .groups = "drop"
  )

print(Move_availability)


cat("\nBaseline missing by group:\n")

print(
  move %>%
    count(
      Group,
      T0_missing = is.na(MoveNRS_T0)
    )
)


############################################################
# 4. Wide -> long
#
# T0 remains baseline covariate.
# Only T1-T4 are repeated outcomes.
############################################################

make_move_long <- function(dat_wide) {
  
  dat_wide %>%
    select(
      ID,
      Group,
      MoveNRS_T0,
      MoveNRS_T1,
      MoveNRS_T2,
      MoveNRS_T3,
      MoveNRS_T4
    ) %>%
    
    pivot_longer(
      
      cols = c(
        MoveNRS_T1,
        MoveNRS_T2,
        MoveNRS_T3,
        MoveNRS_T4
      ),
      
      names_to = "Time",
      values_to = "MoveNRS"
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
          "MoveNRS_T1",
          "MoveNRS_T2",
          "MoveNRS_T3",
          "MoveNRS_T4"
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
# 5. Fit marginal MMRM
############################################################

fit_move_mmrm <- function(dat_wide) {
  
  dat_long <- make_move_long(dat_wide)
  
  mmrm(
    
    MoveNRS ~
      Group * Time +
      MoveNRS_T0 +
      us(Time | ID),
    
    data = dat_long,
    
    reml = TRUE,
    
    method = "Kenward-Roger"
  )
}


############################################################
# 6. E - M contrasts
############################################################

get_move_contrasts <- function(fit) {
  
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
# 7. Fit observed ITT model
############################################################

fit_move_itt <- fit_move_mmrm(
  move
)


cat("\n====================================================\n")
cat("OBSERVED-DATA ITT MOVEMENT NRS MMRM\n")
cat("====================================================\n")

print(
  summary(fit_move_itt)
)


############################################################
# 8. ITT joint tests
############################################################

joint_itt <- joint_tests(
  fit_move_itt
)

cat("\nITT joint tests:\n")

print(joint_itt)


itt_interaction <- as.data.frame(
  joint_itt
) %>%
  filter(
    `model term` == "Group:Time"
  )


############################################################
# 9. ITT E-M contrasts
############################################################

itt_ct <- get_move_contrasts(
  fit_move_itt
)


ITT_result <- itt_ct %>%
  transmute(
    
    Analysis = "Observed ITT-MMRM",
    
    Time = as.character(Time),
    
    Contrast = contrast,
    
    Estimate = estimate,
    
    SE = SE,
    
    DF = df,
    
    Lower_95CI = lower.CL,
    
    Upper_95CI = upper.CL,
    
    t_value = t.ratio,
    
    P_value = p.value
  )


cat("\nITT E-M contrasts:\n")

print(
  ITT_result,
)


############################################################
# ==========================================================
# PART B
# PP-MMRM
# ==========================================================
############################################################


############################################################
# 10. PP dataset
############################################################

move_pp <- move %>%
  filter(PP)


stopifnot(
  nrow(move_pp) == 60
)


cat("\n====================================================\n")
cat("PP MOVEMENT NRS DATA CHECK\n")
cat("====================================================\n")

print(
  move_pp %>%
    group_by(Group) %>%
    summarise(
      
      N = n(),
      
      T0_N = sum(!is.na(MoveNRS_T0)),
      T1_N = sum(!is.na(MoveNRS_T1)),
      T2_N = sum(!is.na(MoveNRS_T2)),
      T3_N = sum(!is.na(MoveNRS_T3)),
      T4_N = sum(!is.na(MoveNRS_T4)),
      
      .groups = "drop"
    )
)


############################################################
# 11. Fit PP model
############################################################

fit_move_pp <- fit_move_mmrm(
  move_pp
)


cat("\n====================================================\n")
cat("PP MOVEMENT NRS MMRM\n")
cat("====================================================\n")

print(
  summary(fit_move_pp)
)


############################################################
# 12. PP joint tests
############################################################

joint_pp <- joint_tests(
  fit_move_pp
)

cat("\nPP joint tests:\n")

print(joint_pp)


pp_interaction <- as.data.frame(
  joint_pp
) %>%
  filter(
    `model term` == "Group:Time"
  )


############################################################
# 13. PP E-M contrasts
############################################################

pp_ct <- get_move_contrasts(
  fit_move_pp
)


PP_result <- pp_ct %>%
  transmute(
    
    Analysis = "PP-MMRM",
    
    Time = as.character(Time),
    
    Contrast = contrast,
    
    Estimate = estimate,
    
    SE = SE,
    
    DF = df,
    
    Lower_95CI = lower.CL,
    
    Upper_95CI = upper.CL,
    
    t_value = t.ratio,
    
    P_value = p.value
  )


cat("\nPP E-M contrasts:\n")

print(
  PP_result
)


############################################################
# ==========================================================
# PART C
# MI-ITT-MMRM
# ==========================================================
############################################################


############################################################
# 14. MI dataset
#
# IMPORTANT:
# T0 is baseline but contains missing values.
#
# To preserve full randomized N=76 in MI-ITT:
#
# Impute:
#   T0, T1, T2, T3, T4
#
# Do NOT impute:
#   ID, Group
#
# Every NRS visit predicts the other visits.
# Group is included as predictor.
# ID is never predictor.
############################################################

imp_data <- move %>%
  select(
    ID,
    Group,
    MoveNRS_T0,
    MoveNRS_T1,
    MoveNRS_T2,
    MoveNRS_T3,
    MoveNRS_T4
  )


cat("\n====================================================\n")
cat("MOVEMENT NRS MI MISSING PATTERN\n")
cat("====================================================\n")

print(
  md.pattern(
    imp_data,
    plot = FALSE
  )
)


############################################################
# 15. Initialize MICE
############################################################

ini <- mice(
  
  imp_data,
  
  maxit = 0,
  
  printFlag = FALSE
)


meth <- ini$method

pred <- ini$predictorMatrix


############################################################
# 16. MICE methods
############################################################

meth["ID"] <- ""

meth["Group"] <- ""


nrs_vars <- c(
  "MoveNRS_T0",
  "MoveNRS_T1",
  "MoveNRS_T2",
  "MoveNRS_T3",
  "MoveNRS_T4"
)


meth[nrs_vars] <- "pmm"


############################################################
# 17. Predictor matrix
############################################################

pred[,] <- 0


for (v in nrs_vars) {
  
  # randomized group
  pred[
    v,
    "Group"
  ] <- 1
  
  
  # all other NRS measurements
  other_nrs <- setdiff(
    nrs_vars,
    v
  )
  
  
  pred[
    v,
    other_nrs
  ] <- 1
}


# ID must never be predictor
pred[, "ID"] <- 0


cat("\nMICE methods:\n")
print(meth)


cat("\nMICE predictor matrix:\n")
print(pred)


############################################################
# 18. Run multiple imputation
############################################################

set.seed(
  20260907
)


imp_move <- mice(
  
  imp_data,
  
  m = 50,
  
  maxit = 20,
  
  method = meth,
  
  predictorMatrix = pred,
  
  seed = 20260907,
  
  printFlag = FALSE
)


cat("\n====================================================\n")
cat("MOVEMENT NRS MI COMPLETED\n")
cat("====================================================\n")

cat(
  "Number of imputations =",
  imp_move$m,
  "\n"
)


############################################################
# 19. Verify completed dataset
############################################################

completed1 <- complete(
  imp_move,
  1
)


cat("\nMissing values in imputation 1:\n")

print(
  colSums(
    is.na(completed1)
  )
)


stopifnot(
  nrow(completed1) == 76
)


if (
  any(
    colSums(
      is.na(completed1)
    ) > 0
  )
) {
  
  stop(
    "Completed MI dataset still contains missing values."
  )
}


############################################################
# 20. MICE diagnostic plot
############################################################

plot(
  imp_move
)


############################################################
# 21. Fit 50 MMRMs
############################################################

fit_move_mi <- vector(
  mode = "list",
  length = imp_move$m
)


for (
  i in seq_len(
    imp_move$m
  )
) {
  
  dat_i <- complete(
    imp_move,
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
  
  
  fit_move_mi[[i]] <- fit_move_mmrm(
    dat_i
  )
}


cat(
  "\nSuccessfully fitted",
  length(fit_move_mi),
  "MI-MMRMs.\n"
)


############################################################
# 22. Scalar Rubin + Barnard-Rubin pooling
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
  
  
  if (
    isTRUE(
      all.equal(
        b,
        0
      )
    )
  ) {
    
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
  
  
  crit <- qt(
    0.975,
    df = df_BR
  )
  
  
  tibble(
    
    Estimate = qbar,
    
    SE = se,
    
    DF = df_BR,
    
    Lower_95CI =
      qbar - crit * se,
    
    Upper_95CI =
      qbar + crit * se,
    
    t_value = t_value,
    
    P_value = p_value,
    
    Within_variance = ubar,
    
    Between_variance = b,
    
    Relative_increase_variance = r,
    
    Complete_data_DF = dfcom_used
  )
}


############################################################
# 23. Pool time-specific E-M contrasts
############################################################

M <- imp_move$m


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
    
    fit_i <- fit_move_mi[[i]]
    
    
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
  
  
  MI_time_results[[tt]] <-
    pool_scalar_BR(
      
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
}


MI_result <- bind_rows(
  MI_time_results
)


cat("\n====================================================\n")
cat("MI-ITT MOVEMENT NRS TIME-SPECIFIC RESULTS\n")
cat("====================================================\n")




############################################################
# 24. MI Group × Time interaction
#
# T1 reference:
#
# GroupE:TimeT2
# GroupE:TimeT3
# GroupE:TimeT4
#
# 3-dimensional overall interaction
############################################################

interaction_names <- c(
  "GroupE:TimeT2",
  "GroupE:TimeT3",
  "GroupE:TimeT4"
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
    fit_move_mi[[i]]
  )
  
  
  V_i <- as.matrix(
    vcov(
      fit_move_mi[[i]]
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
# 25. Multivariate Rubin pooled Wald test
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


Wald_df <- length(
  interaction_names
)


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


cat("\n====================================================\n")
cat("MI MOVEMENT NRS GROUP × TIME\n")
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
# 26. Final time-specific contrasts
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


Final_MoveNRS_contrasts <- bind_rows(
  
  ITT_result,
  
  PP_result,
  
  MI_result_clean
)


cat("\n####################################################\n")
cat("#      FINAL MOVEMENT NRS CONTRAST RESULTS         #\n")
cat("####################################################\n")




############################################################
# 27. Final Group × Time table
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


Final_MoveNRS_interaction <- bind_rows(
  
  ITT_interaction_final,
  
  PP_interaction_final,
  
  MI_interaction_final
)


cat("\n####################################################\n")
cat("#        FINAL MOVEMENT NRS INTERACTION            #\n")
cat("####################################################\n")




############################################################
# 28. Raw descriptive statistics
############################################################

Move_raw_summary <- move %>%
  
  pivot_longer(
    
    cols = c(
      MoveNRS_T0,
      MoveNRS_T1,
      MoveNRS_T2,
      MoveNRS_T3,
      MoveNRS_T4
    ),
    
    names_to = "Time",
    
    values_to = "MoveNRS"
  ) %>%
  
  mutate(
    
    Time = factor(
      
      Time,
      
      levels = c(
        "MoveNRS_T0",
        "MoveNRS_T1",
        "MoveNRS_T2",
        "MoveNRS_T3",
        "MoveNRS_T4"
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
    !is.na(MoveNRS)
  ) %>%
  
  group_by(
    Time,
    Group
  ) %>%
  
  summarise(
    
    N = n(),
    
    Mean = mean(MoveNRS),
    
    SD = sd(MoveNRS),
    
    Median = median(MoveNRS),
    
    Q1 = quantile(
      MoveNRS,
      0.25
    ),
    
    Q3 = quantile(
      MoveNRS,
      0.75
    ),
    
    .groups = "drop"
  )


cat("\n====================================================\n")
cat("RAW MOVEMENT NRS SUMMARY\n")
cat("====================================================\n")




############################################################
# 29. Save results
############################################################

saveRDS(
  fit_move_itt,
  "MoveNRS_Observed_ITT_MMRM_fit.rds"
)


saveRDS(
  fit_move_pp,
  "MoveNRS_PP_MMRM_fit.rds"
)


saveRDS(
  imp_move,
  "MoveNRS_MI_50_mice.rds"
)


saveRDS(
  fit_move_mi,
  "MoveNRS_MI_50_MMRM_fits.rds"
)


saveRDS(
  Final_MoveNRS_contrasts,
  "MoveNRS_Final_contrasts.rds"
)


saveRDS(
  Final_MoveNRS_interaction,
  "MoveNRS_Final_interaction.rds"
)


############################################################
# 30. Export CSV
############################################################

write.csv(
  
  Final_MoveNRS_contrasts,
  
  "MoveNRS_Final_contrasts.csv",
  
  row.names = FALSE
)


write.csv(
  
  Final_MoveNRS_interaction,
  
  "MoveNRS_Final_interaction.csv",
  
  row.names = FALSE
)


write.csv(
  
  MI_result,
  
  "MoveNRS_MI_ITT_detailed_results.csv",
  
  row.names = FALSE
)


write.csv(
  
  Move_raw_summary,
  
  "MoveNRS_raw_summary.csv",
  
  row.names = FALSE
)


############################################################
# 31. Reproducibility
############################################################

capture.output(
  
  sessionInfo(),
  
  file =
    "MoveNRS_analysis_sessionInfo.txt"
)


############################################################
# 32. Final output
############################################################

cat("\n====================================================\n")
cat("MOVEMENT NRS ANALYSIS COMPLETED\n")
cat("====================================================\n")


cat("\nFinal contrasts:\n")

print(
  Final_MoveNRS_contrasts,
  width = Inf
)


cat("\nFinal interactions:\n")

print(
  Final_MoveNRS_interaction,
  width = Inf
)


cat("\nMI detailed results:\n")

print(
  MI_result,
  width = Inf
)


cat("\nMI interaction:\n")

print(
  MI_interaction,
  width = Inf
)