############################################################
# FINAL MoCA ANALYSIS
#
# 1. Observed-data ITT-MMRM
# 2. PP-MMRM
# 3. MI-ITT-MMRM
#
# Model:
#   MoCA ~ Group * Time + MoCA_T0 + us(Time | ID)
#
# Covariance:
#   Marginal unstructured covariance
#
# Estimation:
#   REML
#
# Inference:
#   Kenward-Roger
#
# MI:
#   MICE predictive mean matching
#   m = 50
#   maxit = 20
#
# MI pooling:
#   Rubin's rules +
#   Barnard-Rubin small-sample df adjustment
#
# Treatment contrast:
#   E - M
############################################################


############################################################
# 0. Packages
############################################################

# 第一次使用可安装：
# install.packages(c(
#   "mmrm",
#   "emmeans",
#   "mice",
#   "dplyr",
#   "tidyr",
#   "tibble"
# ))

library(mmrm)
library(emmeans)
library(mice)
library(dplyr)
library(tidyr)
library(tibble)


############################################################
# 1. Read master dataset
############################################################

dat <- readRDS(
  "Master_RCT_76.rds"
)


############################################################
# 2. Prepare MoCA analysis dataset
############################################################

moca <- dat %>%
  transmute(
    
    ID =
      as.integer(ID),
    
    Group =
      factor(
        Group,
        levels = c("M", "E")
      ),
    
    PP =
      as.logical(PP),
    
    MoCA_T0 =
      as.numeric(MoCA_T0),
    
    MoCA_T4 =
      as.numeric(MoCA_T4),
    
    MoCA_T5 =
      as.numeric(MoCA_T5)
  )


############################################################
# 3. Fundamental checks
############################################################

stopifnot(
  nrow(moca) == 76
)

stopifnot(
  length(unique(moca$ID)) == 76
)

stopifnot(
  sum(moca$Group == "E") == 38
)

stopifnot(
  sum(moca$Group == "M") == 38
)

stopifnot(
  sum(moca$PP & moca$Group == "E") == 30
)

stopifnot(
  sum(moca$PP & moca$Group == "M") == 30
)


# Baseline MoCA should be complete.
# Stop if this is not true.
if (anyNA(moca$MoCA_T0)) {
  
  stop(
    "MoCA_T0 contains missing values. Check the master dataset before analysis."
  )
}


cat("\n")
cat("====================================================\n")
cat("MoCA DATA CHECK\n")
cat("====================================================\n")

cat("\nRandomized N =", nrow(moca), "\n")

cat("\nRandomized group counts:\n")
print(
  table(moca$Group)
)

cat("\nPP group counts:\n")
print(
  table(
    moca$Group,
    moca$PP
  )
)


cat("\nMoCA availability:\n")

availability <- moca %>%
  group_by(Group) %>%
  summarise(
    
    Randomized_N = n(),
    
    T0_available =
      sum(!is.na(MoCA_T0)),
    
    T4_available =
      sum(!is.na(MoCA_T4)),
    
    T5_available =
      sum(!is.na(MoCA_T5)),
    
    Both_T4_T5_missing =
      sum(
        is.na(MoCA_T4) &
          is.na(MoCA_T5)
      ),
    
    .groups = "drop"
  )

print(availability)


############################################################
# 4. Function: wide -> long
############################################################

make_moca_long <- function(dat_wide) {
  
  dat_wide %>%
    
    select(
      ID,
      Group,
      MoCA_T0,
      MoCA_T4,
      MoCA_T5
    ) %>%
    
    pivot_longer(
      
      cols = c(
        MoCA_T4,
        MoCA_T5
      ),
      
      names_to = "Time",
      
      values_to = "MoCA"
    ) %>%
    
    mutate(
      
      ID =
        factor(ID),
      
      Group =
        factor(
          Group,
          levels = c("M", "E")
        ),
      
      Time =
        factor(
          
          Time,
          
          levels = c(
            "MoCA_T4",
            "MoCA_T5"
          ),
          
          labels = c(
            "T4",
            "T5"
          )
        )
    )
}


############################################################
# 5. Function: marginal MMRM
############################################################

fit_moca_mmrm <- function(dat_wide) {
  
  dat_long <-
    make_moca_long(
      dat_wide
    )
  
  
  mmrm(
    
    MoCA ~
      Group * Time +
      MoCA_T0 +
      us(Time | ID),
    
    data = dat_long,
    
    reml = TRUE,
    
    method = "Kenward-Roger"
  )
}


############################################################
# 6. Function: E - M contrasts
############################################################

get_moca_contrasts <- function(fit) {
  
  emm <-
    emmeans(
      fit,
      ~ Group | Time
    )
  
  
  ct <-
    contrast(
      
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
# 7. Fit observed ITT
############################################################

fit_moca_itt <-
  fit_moca_mmrm(
    moca
  )


cat("\n")
cat("====================================================\n")
cat("OBSERVED-DATA ITT-MMRM\n")
cat("====================================================\n")

print(
  summary(fit_moca_itt)
)


############################################################
# 8. ITT joint tests
############################################################

joint_itt <-
  joint_tests(
    fit_moca_itt
  )


cat("\nITT joint tests:\n")
print(joint_itt)


itt_interaction <-
  as.data.frame(
    joint_itt
  ) %>%
  filter(
    `model term` == "Group:Time"
  )


############################################################
# 9. ITT E-M contrasts
############################################################

itt_contrasts <-
  get_moca_contrasts(
    fit_moca_itt
  )


ITT_result <-
  itt_contrasts %>%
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


cat("\nObserved ITT E-M:\n")
print(ITT_result)


############################################################
# 10. ITT covariance
############################################################

cat("\nObserved ITT covariance matrix:\n")

print(
  VarCorr(
    fit_moca_itt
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

moca_pp <-
  moca %>%
  filter(PP)


stopifnot(
  nrow(moca_pp) == 60
)


cat("\n")
cat("====================================================\n")
cat("PP DATA CHECK\n")
cat("====================================================\n")

print(
  moca_pp %>%
    group_by(Group) %>%
    summarise(
      
      N = n(),
      
      T4_available =
        sum(!is.na(MoCA_T4)),
      
      T5_available =
        sum(!is.na(MoCA_T5)),
      
      .groups = "drop"
    )
)


############################################################
# 12. PP model
############################################################

fit_moca_pp <-
  fit_moca_mmrm(
    moca_pp
  )


cat("\n")
cat("====================================================\n")
cat("PP-MMRM MODEL SUMMARY\n")
cat("====================================================\n")

print(
  summary(
    fit_moca_pp
  )
)


############################################################
# 13. PP joint tests
############################################################

joint_pp <-
  joint_tests(
    fit_moca_pp
  )


cat("\nPP joint tests:\n")

print(
  joint_pp
)


pp_interaction <-
  as.data.frame(
    joint_pp
  ) %>%
  
  filter(
    `model term` == "Group:Time"
  )


############################################################
# 14. PP E-M contrasts
############################################################

pp_contrasts <-
  get_moca_contrasts(
    fit_moca_pp
  )


PP_result <-
  pp_contrasts %>%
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


cat("\nPP E-M:\n")

print(
  PP_result
)


############################################################
# 15. PP covariance
############################################################

cat("\nPP covariance matrix:\n")

print(
  VarCorr(
    fit_moca_pp
  )
)


############################################################
# ==========================================================
# PART C
# MI-ITT-MMRM
# ==========================================================
############################################################


############################################################
# 16. MI source dataset
############################################################

imp_data <-
  moca %>%
  select(
    
    ID,
    Group,
    MoCA_T0,
    MoCA_T4,
    MoCA_T5
  )


cat("\n")
cat("====================================================\n")
cat("MI MISSING DATA PATTERN\n")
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

ini <-
  mice(
    
    imp_data,
    
    maxit = 0,
    
    printFlag = FALSE
  )


meth <-
  ini$method


pred <-
  ini$predictorMatrix


############################################################
# 18. MI methods
#
# Do not impute:
#   ID
#   Group
#   baseline MoCA
#
# Impute:
#   T4
#   T5
############################################################

meth["ID"] <-
  ""

meth["Group"] <-
  ""

meth["MoCA_T0"] <-
  ""

meth["MoCA_T4"] <-
  "pmm"

meth["MoCA_T5"] <-
  "pmm"


############################################################
# 19. Predictor matrix
#
# T4:
#   Group + T0 + T5
#
# T5:
#   Group + T0 + T4
############################################################

pred[,] <-
  0


pred[
  "MoCA_T4",
  "Group"
] <- 1


pred[
  "MoCA_T4",
  "MoCA_T0"
] <- 1


pred[
  "MoCA_T4",
  "MoCA_T5"
] <- 1


pred[
  "MoCA_T5",
  "Group"
] <- 1


pred[
  "MoCA_T5",
  "MoCA_T0"
] <- 1


pred[
  "MoCA_T5",
  "MoCA_T4"
] <- 1


# ID never serves as predictor.
pred[, "ID"] <-
  0


cat("\nMICE methods:\n")
print(meth)

cat("\nMICE predictor matrix:\n")
print(pred)


############################################################
# 20. Run multiple imputation
############################################################

set.seed(
  20260907
)


imp_moca <-
  mice(
    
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
cat("MULTIPLE IMPUTATION COMPLETED\n")
cat("====================================================\n")

cat(
  "Number of imputations =",
  imp_moca$m,
  "\n"
)


############################################################
# 21. Check completed data
############################################################

cat("\nMissing values in imputation 1:\n")

print(
  
  colSums(
    
    is.na(
      
      complete(
        imp_moca,
        1
      )
    )
  )
)


if (
  any(
    colSums(
      is.na(
        complete(
          imp_moca,
          1
        )
      )
    ) > 0
  )
) {
  
  stop(
    "Imputed dataset still contains missing values."
  )
}


############################################################
# 22. Optional MICE convergence plots
############################################################

# 打开图形窗口时会显示轨迹图。
# 如暂时不需要可以注释掉。

plot(
  imp_moca
)


############################################################
# 23. Fit MMRM in all 50 imputed datasets
############################################################

fit_moca_mi <-
  vector(
    
    mode = "list",
    
    length = imp_moca$m
  )


for (
  i in seq_len(
    imp_moca$m
  )
) {
  
  dat_i <-
    complete(
      imp_moca,
      i
    )
  
  
  dat_i <-
    dat_i %>%
    mutate(
      
      ID =
        as.integer(ID),
      
      Group =
        factor(
          Group,
          levels = c("M", "E")
        )
    )
  
  
  fit_moca_mi[[i]] <-
    fit_moca_mmrm(
      dat_i
    )
}


cat(
  "\nSuccessfully fitted",
  length(fit_moca_mi),
  "MI MMRMs.\n"
)


############################################################
# 24. Barnard-Rubin pooling function
#
# q = scalar estimates
# u = corresponding complete-data variances
# dfcom = complete-data denominator df
#
# Rubin variance:
#
# T = Ubar + (1 + 1/m)B
#
# Barnard-Rubin:
# combines old Rubin df with finite complete-data df.
############################################################

pool_scalar_BR <- function(
    q,
    u,
    dfcom
) {
  
  m <-
    length(q)
  
  
  if (
    length(u) != m
  ) {
    
    stop(
      "q and u must have the same length."
    )
  }
  
  
  if (
    length(dfcom) > 1
  ) {
    
    # KR df differs slightly between imputations.
    # Use their mean as the complete-data df.
    dfcom_used <-
      mean(
        dfcom,
        na.rm = TRUE
      )
    
  } else {
    
    dfcom_used <-
      dfcom
  }
  
  
  ##########################################################
  # Rubin quantities
  ##########################################################
  
  qbar <-
    mean(q)
  
  
  ubar <-
    mean(u)
  
  
  b <-
    var(q)
  
  
  total_var <-
    ubar +
    (1 + 1 / m) * b
  
  
  se <-
    sqrt(
      total_var
    )
  
  
  ##########################################################
  # Relative increase in variance
  ##########################################################
  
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
      (
        (1 + 1 / m) *
          b
      ) /
      ubar
    
    
    lambda <-
      (
        (1 + 1 / m) *
          b
      ) /
      total_var
  }
  
  
  ##########################################################
  # Old Rubin df
  ##########################################################
  
  if (
    lambda == 0
  ) {
    
    df_old <-
      Inf
    
  } else {
    
    df_old <-
      (
        m - 1
      ) /
      (
        lambda^2
      )
  }
  
  
  ##########################################################
  # Barnard-Rubin observed-data df
  ##########################################################
  
  df_obs <-
    (
      (
        dfcom_used + 1
      ) /
        (
          dfcom_used + 3
        )
    ) *
    dfcom_used *
    (
      1 - lambda
    )
  
  
  ##########################################################
  # Final Barnard-Rubin df
  ##########################################################
  
  if (
    is.infinite(
      df_old
    )
  ) {
    
    df_BR <-
      df_obs
    
  } else {
    
    df_BR <-
      1 /
      (
        1 / df_old +
          1 / df_obs
      )
  }
  
  
  ##########################################################
  # Test
  ##########################################################
  
  t_value <-
    qbar /
    se
  
  
  p_value <-
    2 *
    pt(
      
      abs(
        t_value
      ),
      
      df =
        df_BR,
      
      lower.tail =
        FALSE
    )
  
  
  crit <-
    qt(
      
      0.975,
      
      df =
        df_BR
    )
  
  
  lower <-
    qbar -
    crit * se
  
  
  upper <-
    qbar +
    crit * se
  
  
  ##########################################################
  # FMI
  #
  # Standard finite-df approximation
  ##########################################################
  
  fmi <-
    (
      r +
        2 /
        (
          df_BR + 3
        )
    ) /
    (
      r + 1
    )
  
  
  tibble(
    
    Estimate =
      qbar,
    
    SE =
      se,
    
    DF =
      df_BR,
    
    t_value =
      t_value,
    
    Lower_95CI =
      lower,
    
    Upper_95CI =
      upper,
    
    P_value =
      p_value,
    
    Within_variance =
      ubar,
    
    Between_variance =
      b,
    
    Relative_increase_variance =
      r,
    
    Fraction_missing_information =
      fmi,
    
    Complete_data_DF =
      dfcom_used
  )
}


############################################################
# 25. Storage vectors
############################################################

M <-
  imp_moca$m


T4_est <-
  numeric(M)

T4_var <-
  numeric(M)

T4_dfcom <-
  numeric(M)


T5_est <-
  numeric(M)

T5_var <-
  numeric(M)

T5_dfcom <-
  numeric(M)


INT_est <-
  numeric(M)

INT_var <-
  numeric(M)

INT_dfcom <-
  numeric(M)


############################################################
# 26. Extract results from each imputed dataset
############################################################

for (
  i in seq_len(M)
) {
  
  fit_i <-
    fit_moca_mi[[i]]
  
  
  ##########################################################
  # Fixed effects
  ##########################################################
  
  b <-
    coef(
      fit_i
    )
  
  
  V <-
    as.matrix(
      vcov(
        fit_i
      )
    )
  
  
  ##########################################################
  # T4 E - M
  #
  # Reference time T4:
  # contrast = GroupE
  ##########################################################
  
  c_T4 <-
    rep(
      0,
      length(b)
    )
  
  names(c_T4) <-
    names(b)
  
  c_T4[
    "GroupE"
  ] <- 1
  
  
  T4_est[i] <-
    as.numeric(
      sum(
        c_T4 * b
      )
    )
  
  
  T4_var[i] <-
    as.numeric(
      
      t(c_T4) %*%
        V %*%
        c_T4
    )
  
  
  ##########################################################
  # T5 E - M
  #
  # GroupE + GroupE:TimeT5
  ##########################################################
  
  c_T5 <-
    rep(
      0,
      length(b)
    )
  
  names(c_T5) <-
    names(b)
  
  
  c_T5[
    "GroupE"
  ] <- 1
  
  
  c_T5[
    "GroupE:TimeT5"
  ] <- 1
  
  
  T5_est[i] <-
    as.numeric(
      
      sum(
        c_T5 * b
      )
    )
  
  
  T5_var[i] <-
    as.numeric(
      
      t(c_T5) %*%
        V %*%
        c_T5
    )
  
  
  ##########################################################
  # Obtain KR dfs for T4 and T5 using emmeans
  ##########################################################
  
  emm_i <-
    emmeans(
      fit_i,
      ~ Group | Time
    )
  
  
  diff_i <-
    contrast(
      
      emm_i,
      
      method = list(
        "E - M" = c(-1, 1)
      ),
      
      by = "Time",
      
      adjust = "none"
    )
  
  
  diff_i_df <-
    as.data.frame(
      
      summary(
        diff_i,
        infer = c(TRUE, TRUE)
      )
    )
  
  
  T4_dfcom[i] <-
    diff_i_df$df[
      diff_i_df$Time == "T4"
    ]
  
  
  T5_dfcom[i] <-
    diff_i_df$df[
      diff_i_df$Time == "T5"
    ]
  
  
  ##########################################################
  # Group × Time interaction
  #
  # Only 2 postbaseline visits:
  # interaction is a single coefficient
  ##########################################################
  
  INT_est[i] <-
    b[
      "GroupE:TimeT5"
    ]
  
  
  INT_var[i] <-
    V[
      "GroupE:TimeT5",
      "GroupE:TimeT5"
    ]
  
  
  coef_table_i <-
    as.data.frame(
      summary(
        fit_i
      )$coefficients
    )
  
  
  INT_dfcom[i] <-
    coef_table_i[
      "GroupE:TimeT5",
      "df"
    ]
}


############################################################
# 27. Inspect complete-data KR dfs
############################################################

cat("\n")
cat("====================================================\n")
cat("COMPLETE-DATA KR DF ACROSS IMPUTATIONS\n")
cat("====================================================\n")


cat("\nT4 df:\n")
print(
  summary(
    T4_dfcom
  )
)


cat("\nT5 df:\n")
print(
  summary(
    T5_dfcom
  )
)


cat("\nInteraction df:\n")
print(
  summary(
    INT_dfcom
  )
)


############################################################
# 28. Pool T4
############################################################

MI_T4 <-
  pool_scalar_BR(
    
    q =
      T4_est,
    
    u =
      T4_var,
    
    dfcom =
      T4_dfcom
  ) %>%
  
  mutate(
    
    Analysis =
      "MI-ITT-MMRM",
    
    Time =
      "T4",
    
    Contrast =
      "E - M",
    
    .before = 1
  )


############################################################
# 29. Pool T5
############################################################

MI_T5 <-
  pool_scalar_BR(
    
    q =
      T5_est,
    
    u =
      T5_var,
    
    dfcom =
      T5_dfcom
  ) %>%
  
  mutate(
    
    Analysis =
      "MI-ITT-MMRM",
    
    Time =
      "T5",
    
    Contrast =
      "E - M",
    
    .before = 1
  )


############################################################
# 30. Pool interaction
############################################################

MI_interaction <-
  pool_scalar_BR(
    
    q =
      INT_est,
    
    u =
      INT_var,
    
    dfcom =
      INT_dfcom
  ) %>%
  
  mutate(
    
    Analysis =
      "MI-ITT-MMRM",
    
    Term =
      "Group × Time",
    
    .before = 1
  )


############################################################
# 31. Final MI contrast table
############################################################

MI_result <-
  bind_rows(
    
    MI_T4,
    MI_T5
  ) %>%
  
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
    P_value,
    
    Within_variance,
    Between_variance,
    
    Relative_increase_variance,
    Fraction_missing_information,
    
    Complete_data_DF
  )


cat("\n")
cat("====================================================\n")
cat("MI-ITT-MMRM: E - M\n")
cat("====================================================\n")

print(
  MI_result,
  width = Inf
)


cat("\n")
cat("====================================================\n")
cat("MI-ITT-MMRM: GROUP × TIME\n")
cat("====================================================\n")

print(
  MI_interaction,
  width = Inf
)


############################################################
# ==========================================================
# PART D
# FINAL COMPARISON TABLES
# ==========================================================
############################################################


############################################################
# 32. Combine ITT, PP, MI contrasts
############################################################

MI_result_clean <-
  MI_result %>%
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


Final_MoCA_contrasts <-
  bind_rows(
    
    ITT_result,
    PP_result,
    MI_result_clean
  )


cat("\n")
cat("####################################################\n")
cat("#           FINAL MoCA CONTRAST RESULTS            #\n")
cat("####################################################\n")




############################################################
# 33. Interaction comparison
############################################################

ITT_interaction_final <-
  itt_interaction %>%
  transmute(
    
    Analysis =
      "Observed ITT-MMRM",
    
    Term =
      "Group × Time",
    
    Test =
      "F",
    
    Estimate =
      NA_real_,
    
    SE =
      NA_real_,
    
    Statistic =
      F.ratio,
    
    df1 =
      df1,
    
    df2 =
      df2,
    
    P_value =
      p.value
  )


PP_interaction_final <-
  pp_interaction %>%
  transmute(
    
    Analysis =
      "PP-MMRM",
    
    Term =
      "Group × Time",
    
    Test =
      "F",
    
    Estimate =
      NA_real_,
    
    SE =
      NA_real_,
    
    Statistic =
      F.ratio,
    
    df1 =
      df1,
    
    df2 =
      df2,
    
    P_value =
      p.value
  )


MI_interaction_final <-
  MI_interaction %>%
  transmute(
    
    Analysis =
      "MI-ITT-MMRM",
    
    Term =
      "Group × Time",
    
    Test =
      "Pooled t",
    
    Estimate =
      Estimate,
    
    SE =
      SE,
    
    Statistic =
      t_value,
    
    df1 =
      NA_real_,
    
    df2 =
      DF,
    
    P_value =
      P_value
  )


Final_MoCA_interaction <-
  bind_rows(
    
    ITT_interaction_final,
    PP_interaction_final,
    MI_interaction_final
  )


cat("\n")
cat("####################################################\n")
cat("#        FINAL GROUP × TIME COMPARISON             #\n")
cat("####################################################\n")




############################################################
# 34. Descriptive observed MoCA table
############################################################

moca_long_observed <-
  make_moca_long(
    moca
  )


MoCA_raw_summary <-
  moca_long_observed %>%
  
  filter(
    !is.na(MoCA)
  ) %>%
  
  group_by(
    Time,
    Group
  ) %>%
  
  summarise(
    
    N =
      n(),
    
    Mean =
      mean(MoCA),
    
    SD =
      sd(MoCA),
    
    .groups =
      "drop"
  )


cat("\n")
cat("====================================================\n")
cat("RAW OBSERVED MoCA SUMMARY\n")
cat("====================================================\n")

print(
  MoCA_raw_summary
)


############################################################
# 35. Save all important objects
############################################################

saveRDS(
  fit_moca_itt,
  "MoCA_Observed_ITT_MMRM_fit.rds"
)


saveRDS(
  fit_moca_pp,
  "MoCA_PP_MMRM_fit.rds"
)


saveRDS(
  imp_moca,
  "MoCA_MI_50_mice.rds"
)


saveRDS(
  fit_moca_mi,
  "MoCA_MI_50_MMRM_fits.rds"
)


saveRDS(
  Final_MoCA_contrasts,
  "MoCA_Final_contrasts.rds"
)


saveRDS(
  Final_MoCA_interaction,
  "MoCA_Final_interaction.rds"
)


############################################################
# 36. Export CSV
############################################################

write.csv(
  
  Final_MoCA_contrasts,
  
  "MoCA_Final_contrasts.csv",
  
  row.names = FALSE
)


write.csv(
  
  Final_MoCA_interaction,
  
  "MoCA_Final_interaction.csv",
  
  row.names = FALSE
)


write.csv(
  
  MI_result,
  
  "MoCA_MI_ITT_detailed_results.csv",
  
  row.names = FALSE
)


write.csv(
  
  MoCA_raw_summary,
  
  "MoCA_raw_observed_summary.csv",
  
  row.names = FALSE
)


############################################################
# 37. Save reproducibility information
############################################################

capture.output(
  
  sessionInfo(),
  
  file =
    "MoCA_analysis_sessionInfo.txt"
)


############################################################
# 38. Final output
############################################################

cat("\n")
cat("====================================================\n")
cat("ANALYSIS COMPLETED SUCCESSFULLY\n")
cat("====================================================\n")


cat("\nFinal contrasts:\n")

print(
  Final_MoCA_contrasts,
  width = Inf
)


cat("\nFinal interactions:\n")

print(
  Final_MoCA_interaction,
  width = Inf
)


cat("\nMI detailed result:\n")

print(
  MI_result,
  width = Inf
)


cat("\nMI interaction detailed result:\n")

print(
  MI_interaction,
  width = Inf
)


cat("\nFiles saved:\n")

cat(
  "
MoCA_Observed_ITT_MMRM_fit.rds
MoCA_PP_MMRM_fit.rds
MoCA_MI_50_mice.rds
MoCA_MI_50_MMRM_fits.rds
MoCA_Final_contrasts.rds
MoCA_Final_interaction.rds
MoCA_Final_contrasts.csv
MoCA_Final_interaction.csv
MoCA_MI_ITT_detailed_results.csv
MoCA_raw_observed_summary.csv
MoCA_analysis_sessionInfo.txt
"
)