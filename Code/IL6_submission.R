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
# FINAL CORRECTED IL-6 ANALYSIS
#
# Data source:
#   Master_RCT_76.rds
#
# Baseline covariate:
#   IL6_T0
#
# Repeated post-baseline outcomes:
#   IL6_T1 - IL6_T4
#
# Final marginal MMRM:
#   IL6 ~ Group * Time + IL6_T0 + us(Time | ID)
#
# Analyses:
#   1. Observed-data ITT-MMRM
#   2. PP-MMRM
#   3. MI-ITT-MMRM
#
# Covariance / inference:
#   Marginal unstructured within-participant covariance
#   NO subject-specific random intercept
#   REML
#   Kenward-Roger
#
# Multiple imputation:
#   IL6_T0-T4 all eligible for PMM
#   Group included as predictor
#   ID excluded as predictor
#   m = 50
#   maxit = 20
#   seed = 20260907
#
# Treatment contrast:
#   Group E - Group M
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
# 2. Prepare IL-6 analysis dataset
############################################################

il6 <- dat %>%
  transmute(
    ID = as.integer(ID),
    Group = factor(Group, levels = c("M", "E")),
    PP = as.logical(PP),
    IL6_T0 = as.numeric(IL6_T0),
    IL6_T1 = as.numeric(IL6_T1),
    IL6_T2 = as.numeric(IL6_T2),
    IL6_T3 = as.numeric(IL6_T3),
    IL6_T4 = as.numeric(IL6_T4)
  )


############################################################
# 3. Basic audit
############################################################

stopifnot(
  nrow(il6) == 76,
  length(unique(il6$ID)) == 76,
  sum(il6$Group == "E") == 38,
  sum(il6$Group == "M") == 38,
  sum(il6$PP & il6$Group == "E") == 30,
  sum(il6$PP & il6$Group == "M") == 30
)

cat("\n====================================================\n")
cat("IL-6 DATA AUDIT\n")
cat("====================================================\n")

IL6_availability <- il6 %>%
  group_by(Group) %>%
  summarise(
    Randomized_N = n(),
    T0_N = sum(!is.na(IL6_T0)),
    T1_N = sum(!is.na(IL6_T1)),
    T2_N = sum(!is.na(IL6_T2)),
    T3_N = sum(!is.na(IL6_T3)),
    T4_N = sum(!is.na(IL6_T4)),
    all_postbaseline_missing = sum(
      is.na(IL6_T1) &
        is.na(IL6_T2) &
        is.na(IL6_T3) &
        is.na(IL6_T4)
    ),
    .groups = "drop"
  )

print(IL6_availability)

cat("\nIL6_T0 missing by randomized group:\n")
print(
  il6 %>%
    count(
      Group,
      baseline_missing = is.na(IL6_T0)
    )
)


############################################################
# 4. Wide -> long
#
# T0 remains a baseline covariate.
# Only T1-T4 are repeated response measurements.
############################################################

make_il6_long <- function(dat_wide) {
  dat_wide %>%
    select(
      ID,
      Group,
      IL6_T0,
      IL6_T1,
      IL6_T2,
      IL6_T3,
      IL6_T4
    ) %>%
    pivot_longer(
      cols = c(
        IL6_T1,
        IL6_T2,
        IL6_T3,
        IL6_T4
      ),
      names_to = "Time",
      values_to = "IL6"
    ) %>%
    mutate(
      ID = factor(ID),
      Group = factor(Group, levels = c("M", "E")),
      Time = factor(
        Time,
        levels = c(
          "IL6_T1",
          "IL6_T2",
          "IL6_T3",
          "IL6_T4"
        ),
        labels = c("T1", "T2", "T3", "T4")
      )
    )
}


############################################################
# 5. Final marginal MMRM fitting function
############################################################

fit_il6_mmrm <- function(dat_wide) {
  dat_long <- make_il6_long(dat_wide)

  mmrm(
    IL6 ~
      Group * Time +
      IL6_T0 +
      us(Time | ID),
    data = dat_long,
    reml = TRUE,
    method = "Kenward-Roger"
  )
}


############################################################
# 6. Time-specific E - M contrast function
############################################################

get_il6_contrasts <- function(fit) {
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
# PART A. OBSERVED-DATA ITT-MMRM
# ==========================================================
############################################################


############################################################
# 7. Fit observed-data ITT model
############################################################

fit_il6_itt <- fit_il6_mmrm(il6)

cat("\n====================================================\n")
cat("OBSERVED-DATA ITT IL-6 MMRM\n")
cat("====================================================\n")
print(summary(fit_il6_itt))


############################################################
# 8. ITT joint tests
############################################################

joint_itt <- joint_tests(fit_il6_itt)

cat("\nITT joint tests:\n")
print(joint_itt)

itt_interaction <- as.data.frame(joint_itt) %>%
  filter(`model term` == "Group:Time")

stopifnot(nrow(itt_interaction) == 1)


############################################################
# 9. ITT time-specific E - M contrasts
############################################################

itt_ct <- get_il6_contrasts(fit_il6_itt)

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

cat("\nITT IL-6 E-M contrasts:\n")
print(ITT_result)


############################################################
# ==========================================================
# PART B. PP-MMRM
# ==========================================================
############################################################


############################################################
# 10. PP dataset
############################################################

il6_pp <- il6 %>%
  filter(PP)

stopifnot(
  nrow(il6_pp) == 60,
  sum(il6_pp$Group == "E") == 30,
  sum(il6_pp$Group == "M") == 30
)

cat("\n====================================================\n")
cat("PP IL-6 DATA AUDIT\n")
cat("====================================================\n")

IL6_PP_availability <- il6_pp %>%
  group_by(Group) %>%
  summarise(
    PP_N = n(),
    T0_N = sum(!is.na(IL6_T0)),
    T1_N = sum(!is.na(IL6_T1)),
    T2_N = sum(!is.na(IL6_T2)),
    T3_N = sum(!is.na(IL6_T3)),
    T4_N = sum(!is.na(IL6_T4)),
    .groups = "drop"
  )

print(IL6_PP_availability)


############################################################
# 11. Fit PP model
############################################################

fit_il6_pp <- fit_il6_mmrm(il6_pp)

cat("\n====================================================\n")
cat("PP IL-6 MMRM\n")
cat("====================================================\n")
print(summary(fit_il6_pp))


############################################################
# 12. PP joint tests
############################################################

joint_pp <- joint_tests(fit_il6_pp)

cat("\nPP joint tests:\n")
print(joint_pp)

pp_interaction <- as.data.frame(joint_pp) %>%
  filter(`model term` == "Group:Time")

stopifnot(nrow(pp_interaction) == 1)


############################################################
# 13. PP time-specific E - M contrasts
############################################################

pp_ct <- get_il6_contrasts(fit_il6_pp)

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

cat("\nPP IL-6 E-M contrasts:\n")


############################################################
# ==========================================================
# PART C. MI-ITT-MMRM
# ==========================================================
############################################################


############################################################
# 14. Prepare MI dataset
#
# FINAL SPECIFICATION:
#   IL6_T0-T4 are ALL eligible for PMM when missing.
#
#   ID and Group are NOT imputed.
#   ID is NOT used as a predictor.
#   Group and all other IL-6 time points predict each
#   IL-6 time point.
#
# This ensures that participants with missing IL6_T0 can
# remain in the baseline-adjusted MI-ITT analysis.
############################################################

imp_data <- il6 %>%
  select(
    ID,
    Group,
    IL6_T0,
    IL6_T1,
    IL6_T2,
    IL6_T3,
    IL6_T4
  )

cat("\n====================================================\n")
cat("IL-6 MI MISSING PATTERN\n")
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
# 16. Imputation methods
############################################################

il6_vars <- c(
  "IL6_T0",
  "IL6_T1",
  "IL6_T2",
  "IL6_T3",
  "IL6_T4"
)

meth["ID"] <- ""
meth["Group"] <- ""
meth[il6_vars] <- "pmm"


############################################################
# 17. Predictor matrix
############################################################

pred[,] <- 0

for (v in il6_vars) {
  other_il6 <- setdiff(il6_vars, v)

  pred[
    v,
    c("Group", other_il6)
  ] <- 1
}

# ID never predicts any variable.
pred[, "ID"] <- 0

# ID and Group themselves are not imputed.
pred["ID", ] <- 0
pred["Group", ] <- 0

cat("\nIL-6 MICE methods:\n")
print(meth)

cat("\nIL-6 MICE predictor matrix:\n")
print(pred)


############################################################
# 18. Run multiple imputation
############################################################

set.seed(20260907)

imp_il6 <- mice(
  imp_data,
  m = 50,
  maxit = 20,
  method = meth,
  predictorMatrix = pred,
  seed = 20260907,
  printFlag = FALSE
)

cat("\n====================================================\n")
cat("IL-6 MULTIPLE IMPUTATION COMPLETED\n")
cat("====================================================\n")
cat("Number of imputations =", imp_il6$m, "\n")


############################################################
# 19. HARD CHECK: every completed dataset must contain
#     all 76 randomized participants and no missing IL6_T0-T4
############################################################

MI_complete_check <- bind_rows(
  lapply(
    seq_len(imp_il6$m),
    function(i) {
      tmp <- complete(imp_il6, i)

      tibble(
        Imputation = i,
        N = nrow(tmp),
        Missing_T0 = sum(is.na(tmp$IL6_T0)),
        Missing_T1 = sum(is.na(tmp$IL6_T1)),
        Missing_T2 = sum(is.na(tmp$IL6_T2)),
        Missing_T3 = sum(is.na(tmp$IL6_T3)),
        Missing_T4 = sum(is.na(tmp$IL6_T4))
      )
    }
  )
)

cat("\nMI completed-dataset audit:\n")
print(MI_complete_check, n = Inf)

stopifnot(
  all(MI_complete_check$N == 76),
  all(MI_complete_check$Missing_T0 == 0),
  all(MI_complete_check$Missing_T1 == 0),
  all(MI_complete_check$Missing_T2 == 0),
  all(MI_complete_check$Missing_T3 == 0),
  all(MI_complete_check$Missing_T4 == 0)
)

cat(
  "\nPASS: All 50 completed IL-6 datasets contain N = 76 ",
  "with no missing IL6_T0-T4 values.\n",
  sep = ""
)


############################################################
# 20. MICE diagnostics
############################################################

plot(imp_il6)


############################################################
# 21. Fit MMRM in each imputed dataset
############################################################

fit_il6_mi <- vector(
  mode = "list",
  length = imp_il6$m
)

il6_mi_model_ok <- rep(FALSE, imp_il6$m)
il6_mi_model_error <- rep(NA_character_, imp_il6$m)

for (i in seq_len(imp_il6$m)) {
  dat_i <- complete(imp_il6, i) %>%
    mutate(
      ID = as.integer(ID),
      Group = factor(Group, levels = c("M", "E"))
    )

  fit_i <- tryCatch(
    fit_il6_mmrm(dat_i),
    error = function(e) e
  )

  if (inherits(fit_i, "error")) {
    il6_mi_model_error[i] <- conditionMessage(fit_i)
  } else {
    fit_il6_mi[[i]] <- fit_i
    il6_mi_model_ok[i] <- TRUE
  }
}

cat(
  "\nSuccessfully fitted MI models =",
  sum(il6_mi_model_ok),
  "/",
  length(il6_mi_model_ok),
  "\n"
)

if (!all(il6_mi_model_ok)) {
  print(
    tibble(
      Imputation = which(!il6_mi_model_ok),
      Error = il6_mi_model_error[!il6_mi_model_ok]
    )
  )

  stop("At least one IL-6 MI-MMRM failed. Do not pool incomplete model fits.")
}

cat("PASS: All 50 IL-6 MI-MMRMs fitted successfully.\n")


############################################################
# 22. Scalar Rubin pooling + Barnard-Rubin df
############################################################

pool_scalar_BR <- function(q, u, dfcom) {
  m <- length(q)

  stopifnot(
    length(u) == m,
    length(dfcom) == m,
    all(is.finite(q)),
    all(is.finite(u)),
    all(u >= 0)
  )

  dfcom_used <- mean(dfcom, na.rm = TRUE)

  qbar <- mean(q)
  ubar <- mean(u)
  b <- var(q)

  total_var <-
    ubar +
    (1 + 1 / m) * b

  se <- sqrt(total_var)

  if (isTRUE(all.equal(b, 0))) {
    r <- 0
    lambda <- 0
  } else {
    r <- ((1 + 1 / m) * b) / ubar
    lambda <- ((1 + 1 / m) * b) / total_var
  }

  if (lambda == 0) {
    df_old <- Inf
  } else {
    df_old <- (m - 1) / lambda^2
  }

  df_obs <-
    ((dfcom_used + 1) / (dfcom_used + 3)) *
    dfcom_used *
    (1 - lambda)

  if (is.infinite(df_old)) {
    df_BR <- df_obs
  } else {
    df_BR <- 1 / (1 / df_old + 1 / df_obs)
  }

  t_value <- qbar / se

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

  fmi <-
    (r + 2 / (df_BR + 3)) /
    (r + 1)

  tibble(
    Estimate = qbar,
    SE = se,
    DF = df_BR,
    Lower_95CI = qbar - crit * se,
    Upper_95CI = qbar + crit * se,
    t_value = t_value,
    P_value = p_value,
    Within_variance = ubar,
    Between_variance = b,
    Relative_increase_variance = r,
    Fraction_missing_information = fmi,
    Complete_data_DF = dfcom_used
  )
}


############################################################
# 23. Pool time-specific E - M contrasts
############################################################

M <- imp_il6$m

time_list <- c("T1", "T2", "T3", "T4")

MI_time_results <- list()

for (tt in time_list) {
  q <- numeric(M)
  u <- numeric(M)
  dfcom <- numeric(M)

  for (i in seq_len(M)) {
    fit_i <- fit_il6_mi[[i]]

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
      as.character(tab_i$Time) == tt,
      ,
      drop = FALSE
    ]

    stopifnot(nrow(row_i) == 1)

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
      Analysis = "MI-ITT-MMRM",
      Time = tt,
      Contrast = "E - M",
      .before = 1
    )
}

MI_result <- bind_rows(MI_time_results)

cat("\n====================================================\n")
cat("MI-ITT IL-6 TIME-SPECIFIC RESULTS\n")
cat("====================================================\n")


############################################################
# 24. MI Group × Time interaction
#
# T1 is the reference postbaseline visit.
# Jointly test the 3 interaction coefficients:
#   GroupE:TimeT2
#   GroupE:TimeT3
#   GroupE:TimeT4
#
# Pool by multivariate Rubin covariance, then evaluate
# a pooled Wald chi-square with df = 3.
############################################################

interaction_names <- c(
  "GroupE:TimeT2",
  "GroupE:TimeT3",
  "GroupE:TimeT4"
)

Q_list <- vector("list", M)
U_list <- vector("list", M)

for (i in seq_len(M)) {
  b_i <- coef(fit_il6_mi[[i]])
  V_i <- as.matrix(vcov(fit_il6_mi[[i]]))

  stopifnot(
    all(interaction_names %in% names(b_i)),
    all(interaction_names %in% rownames(V_i)),
    all(interaction_names %in% colnames(V_i))
  )

  Q_list[[i]] <- b_i[interaction_names]

  U_list[[i]] <- V_i[
    interaction_names,
    interaction_names,
    drop = FALSE
  ]
}

Q_mat <- do.call(rbind, Q_list)
Q_bar <- colMeans(Q_mat)
U_bar <- Reduce("+", U_list) / M
B <- cov(Q_mat)

T_mat <-
  U_bar +
  (1 + 1 / M) * B

stopifnot(
  all(is.finite(T_mat)),
  qr(T_mat)$rank == ncol(T_mat)
)

Wald_chisq <- as.numeric(
  t(Q_bar) %*%
    solve(T_mat, Q_bar)
)

Wald_df <- length(interaction_names)

Wald_P <- pchisq(
  Wald_chisq,
  df = Wald_df,
  lower.tail = FALSE
)

MI_interaction <- tibble(
  Analysis = "MI-ITT-MMRM",
  Term = "Group × Time",
  Test = "Pooled multivariate Wald chi-square",
  Statistic = Wald_chisq,
  DF = Wald_df,
  P_value = Wald_P
)

cat("\n====================================================\n")
cat("MI IL-6 GROUP × TIME\n")
cat("====================================================\n")
print(MI_interaction)


############################################################
# ==========================================================
# PART D. FINAL RESULTS
# ==========================================================
############################################################


############################################################
# 25. Final contrast table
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


Final_IL6_contrasts <- bind_rows(
  ITT_result,
  PP_result,
  MI_result_clean
)

cat("\n####################################################\n")
cat("#           FINAL IL-6 CONTRAST RESULTS            #\n")
cat("####################################################\n")


############################################################
# 26. Final interaction table
############################################################

ITT_interaction_final <- itt_interaction %>%
  transmute(
    Analysis = "Observed ITT-MMRM",
    Term = "Group × Time",
    Test = "F",
    Statistic = F.ratio,
    df1 = df1,
    df2 = df2,
    P_value = p.value
  )

PP_interaction_final <- pp_interaction %>%
  transmute(
    Analysis = "PP-MMRM",
    Term = "Group × Time",
    Test = "F",
    Statistic = F.ratio,
    df1 = df1,
    df2 = df2,
    P_value = p.value
  )

MI_interaction_final <- MI_interaction %>%
  transmute(
    Analysis,
    Term,
    Test,
    Statistic,
    df1 = DF,
    df2 = NA_real_,
    P_value
  )

Final_IL6_interaction <- bind_rows(
  ITT_interaction_final,
  PP_interaction_final,
  MI_interaction_final
)

cat("\n####################################################\n")
cat("#         FINAL IL-6 GROUP × TIME RESULTS          #\n")
cat("####################################################\n")


############################################################
# 27. Observed-data raw descriptive statistics
#     Used to populate n/N and mean ± SD in manuscript table.
############################################################

IL6_raw_summary <- il6 %>%
  pivot_longer(
    cols = c(
      IL6_T0,
      IL6_T1,
      IL6_T2,
      IL6_T3,
      IL6_T4
    ),
    names_to = "Time",
    values_to = "IL6"
  ) %>%
  mutate(
    Time = factor(
      Time,
      levels = c(
        "IL6_T0",
        "IL6_T1",
        "IL6_T2",
        "IL6_T3",
        "IL6_T4"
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
  group_by(Time, Group) %>%
  summarise(
    N = sum(!is.na(IL6)),
    Mean = mean(IL6, na.rm = TRUE),
    SD = sd(IL6, na.rm = TRUE),
    Median = median(IL6, na.rm = TRUE),
    Q1 = quantile(IL6, 0.25, na.rm = TRUE),
    Q3 = quantile(IL6, 0.75, na.rm = TRUE),
    Min = min(IL6, na.rm = TRUE),
    Max = max(IL6, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n====================================================\n")
cat("OBSERVED ITT RAW IL-6 SUMMARY\n")
cat("====================================================\n")


############################################################
# 28. PP raw descriptive statistics
############################################################

IL6_PP_raw_summary <- il6_pp %>%
  pivot_longer(
    cols = c(
      IL6_T0,
      IL6_T1,
      IL6_T2,
      IL6_T3,
      IL6_T4
    ),
    names_to = "Time",
    values_to = "IL6"
  ) %>%
  mutate(
    Time = factor(
      Time,
      levels = c(
        "IL6_T0",
        "IL6_T1",
        "IL6_T2",
        "IL6_T3",
        "IL6_T4"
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
  group_by(Time, Group) %>%
  summarise(
    N = sum(!is.na(IL6)),
    Mean = mean(IL6, na.rm = TRUE),
    SD = sd(IL6, na.rm = TRUE),
    Median = median(IL6, na.rm = TRUE),
    Q1 = quantile(IL6, 0.25, na.rm = TRUE),
    Q3 = quantile(IL6, 0.75, na.rm = TRUE),
    Min = min(IL6, na.rm = TRUE),
    Max = max(IL6, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n====================================================\n")
cat("PP RAW IL-6 SUMMARY\n")
cat("====================================================\n")


############################################################
# 29. Publication-style contrast table
############################################################

IL6_publication_table <- Final_IL6_contrasts %>%
  mutate(
    `E-M (95% CI)` = paste0(
      sprintf("%.2f", Estimate),
      " (",
      sprintf("%.2f", Lower_95CI),
      ", ",
      sprintf("%.2f", Upper_95CI),
      ")"
    ),
    P = case_when(
      P_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", P_value)
    )
  ) %>%
  select(
    Analysis,
    Time,
    `E-M (95% CI)`,
    P
  )

cat("\n====================================================\n")
cat("PUBLICATION-STYLE IL-6 CONTRAST TABLE\n")
cat("====================================================\n")


############################################################
# 30. Residual diagnostics for observed-data ITT MMRM
############################################################

res_il6 <- residuals(fit_il6_itt)

cat("\nIL-6 residual summary:\n")
print(summary(res_il6))

hist(
  res_il6,
  main = "IL-6 MMRM residuals",
  xlab = "Residual"
)

qqnorm(
  res_il6,
  main = "IL-6 MMRM residual Q-Q plot"
)

qqline(res_il6)


############################################################
# 31. Save RDS objects
############################################################

saveRDS(
  fit_il6_itt,
  "IL6_Observed_ITT_MMRM_fit.rds"
)

saveRDS(
  fit_il6_pp,
  "IL6_PP_MMRM_fit.rds"
)

saveRDS(
  imp_il6,
  "IL6_MI_50_mice.rds"
)

saveRDS(
  fit_il6_mi,
  "IL6_MI_50_MMRM_fits.rds"
)

saveRDS(
  Final_IL6_contrasts,
  "IL6_Final_contrasts.rds"
)

saveRDS(
  Final_IL6_interaction,
  "IL6_Final_interaction.rds"
)


############################################################
# 32. CSV outputs
############################################################

write.csv(
  IL6_availability,
  "IL6_availability.csv",
  row.names = FALSE
)

write.csv(
  IL6_PP_availability,
  "IL6_PP_availability.csv",
  row.names = FALSE
)

write.csv(
  MI_complete_check,
  "IL6_MI_complete_dataset_audit.csv",
  row.names = FALSE
)

write.csv(
  Final_IL6_contrasts,
  "IL6_Final_contrasts.csv",
  row.names = FALSE
)

write.csv(
  Final_IL6_interaction,
  "IL6_Final_interaction.csv",
  row.names = FALSE
)

write.csv(
  IL6_raw_summary,
  "IL6_raw_summary.csv",
  row.names = FALSE
)

write.csv(
  IL6_PP_raw_summary,
  "IL6_PP_raw_summary.csv",
  row.names = FALSE
)

write.csv(
  MI_result,
  "IL6_MI_ITT_detailed_results.csv",
  row.names = FALSE
)

write.csv(
  IL6_publication_table,
  "IL6_publication_table.csv",
  row.names = FALSE
)


############################################################
# 33. Reproducibility
############################################################

capture.output(
  sessionInfo(),
  file = "IL6_analysis_sessionInfo.txt"
)


############################################################
# 34. FINAL PRINT
############################################################

cat("\n====================================================\n")
cat("IL-6 ANALYSIS COMPLETED\n")
cat("====================================================\n")

cat("\nAvailability:\n")
print(IL6_availability)

cat("\nPP availability:\n")
print(IL6_PP_availability)

cat("\nFinal contrasts:\n")

cat("\nFinal interaction:\n")

cat("\nMI interaction:\n")
print(MI_interaction)

cat("\nObserved ITT raw summary:\n")

cat("\nPP raw summary:\n")

cat("\nPublication-style contrasts:\n")

cat("\nPASS: IL-6 final corrected analysis finished.\n")
############################################################
# END
############################################################
