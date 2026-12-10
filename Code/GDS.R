############################################################
# FINAL GDS-15 ANALYSIS
#
# 1. Observed-data ITT-MMRM
# 2. PP-MMRM
# 3. MI-ITT-MMRM
#
# Model:
#   GDS ~ Group * Time + GDS15_T0 + us(Time | ID)
#
# Covariance:
#   Marginal unstructured covariance
#   NO random intercept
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
# Contrast:
#   E - M
############################################################


############################################################
# 0. Packages
############################################################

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
# 2. Prepare GDS dataset
############################################################

gds <- dat %>%
  transmute(
    
    ID = as.integer(ID),
    
    Group = factor(
      Group,
      levels = c("M", "E")
    ),
    
    PP = as.logical(PP),
    
    GDS15_T0 = as.numeric(GDS15_T0),
    
    GDS15_T4 = as.numeric(GDS15_T4),
    
    GDS15_T5 = as.numeric(GDS15_T5)
  )


############################################################
# 3. Fundamental checks
############################################################

stopifnot(
  nrow(gds) == 76
)

stopifnot(
  length(unique(gds$ID)) == 76
)

stopifnot(
  sum(gds$Group == "E") == 38
)

stopifnot(
  sum(gds$Group == "M") == 38
)

stopifnot(
  sum(gds$PP & gds$Group == "E") == 30
)

stopifnot(
  sum(gds$PP & gds$Group == "M") == 30
)


# Baseline GDS should be complete
if (anyNA(gds$GDS15_T0)) {
  
  stop(
    "GDS15_T0 contains missing values. Check master dataset."
  )
}


cat("\n")
cat("====================================================\n")
cat("GDS-15 DATA CHECK\n")
cat("====================================================\n")

cat("\nRandomized N =", nrow(gds), "\n")


cat("\nGroup counts:\n")
print(
  table(gds$Group)
)


cat("\nPP counts:\n")
print(
  table(
    gds$Group,
    gds$PP
  )
)


cat("\nGDS availability:\n")

GDS_availability <- gds %>%
  group_by(Group) %>%
  summarise(
    
    Randomized_N = n(),
    
    T0_available =
      sum(!is.na(GDS15_T0)),
    
    T4_available =
      sum(!is.na(GDS15_T4)),
    
    T5_available =
      sum(!is.na(GDS15_T5)),
    
    Both_T4_T5_missing =
      sum(
        is.na(GDS15_T4) &
          is.na(GDS15_T5)
      ),
    
    .groups = "drop"
  )

print(GDS_availability)


############################################################
# 4. Function: wide -> long
############################################################

make_gds_long <- function(dat_wide) {
  
  dat_wide %>%
    
    select(
      ID,
      Group,
      GDS15_T0,
      GDS15_T4,
      GDS15_T5
    ) %>%
    
    pivot_longer(
      
      cols = c(
        GDS15_T4,
        GDS15_T5
      ),
      
      names_to = "Time",
      
      values_to = "GDS"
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
          "GDS15_T4",
          "GDS15_T5"
        ),
        
        labels = c(
          "T4",
          "T5"
        )
      )
    )
}


############################################################
# 5. Function: fit marginal MMRM
############################################################

fit_gds_mmrm <- function(dat_wide) {
  
  dat_long <-
    make_gds_long(
      dat_wide
    )
  
  
  mmrm(
    
    GDS ~
      Group * Time +
      GDS15_T0 +
      us(Time | ID),
    
    data = dat_long,
    
    reml = TRUE,
    
    method = "Kenward-Roger"
  )
}


############################################################
# 6. Function: E - M contrasts
############################################################

get_gds_contrasts <- function(fit) {
  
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
# 7. Fit observed-data ITT-MMRM
############################################################

fit_gds_itt <-
  fit_gds_mmrm(
    gds
  )


cat("\n")
cat("====================================================\n")
cat("OBSERVED-DATA ITT GDS-MMRM\n")
cat("====================================================\n")

print(
  summary(fit_gds_itt)
)


############################################################
# 8. ITT joint tests
############################################################

joint_itt <-
  joint_tests(
    fit_gds_itt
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
# 9. ITT E - M contrasts
############################################################

itt_contrasts <-
  get_gds_contrasts(
    fit_gds_itt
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

print(
  ITT_result
)


############################################################
# 10. ITT covariance
############################################################

cat("\nObserved ITT covariance:\n")

print(
  VarCorr(
    fit_gds_itt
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

gds_pp <-
  gds %>%
  filter(PP)


stopifnot(
  nrow(gds_pp) == 60
)


cat("\n")
cat("====================================================\n")
cat("PP GDS DATA CHECK\n")
cat("====================================================\n")


print(
  gds_pp %>%
    group_by(Group) %>%
    summarise(
      
      N = n(),
      
      T0_available =
        sum(!is.na(GDS15_T0)),
      
      T4_available =
        sum(!is.na(GDS15_T4)),
      
      T5_available =
        sum(!is.na(GDS15_T5)),
      
      .groups = "drop"
    )
)


############################################################
# 12. Fit PP-MMRM
############################################################

fit_gds_pp <-
  fit_gds_mmrm(
    gds_pp
  )


cat("\n")
cat("====================================================\n")
cat("PP GDS-MMRM MODEL SUMMARY\n")
cat("====================================================\n")

print(
  summary(
    fit_gds_pp
  )
)


############################################################
# 13. PP joint tests
############################################################

joint_pp <-
  joint_tests(
    fit_gds_pp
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
  get_gds_contrasts(
    fit_gds_pp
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

cat("\nPP covariance:\n")

print(
  VarCorr(
    fit_gds_pp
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
# Do NOT impute:
# ID
# Group
# GDS15_T0
#
# Impute:
# GDS15_T4
# GDS15_T5
#
# Predictors:
#
# T4 <- Group + T0 + T5
# T5 <- Group + T0 + T4
############################################################

imp_data <-
  gds %>%
  select(
    
    ID,
    Group,
    GDS15_T0,
    GDS15_T4,
    GDS15_T5
  )


cat("\n")
cat("====================================================\n")
cat("GDS MI MISSING PATTERN\n")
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
# 18. Imputation method
############################################################

meth["ID"] <-
  ""

meth["Group"] <-
  ""

meth["GDS15_T0"] <-
  ""

meth["GDS15_T4"] <-
  "pmm"

meth["GDS15_T5"] <-
  "pmm"


############################################################
# 19. Predictor matrix
############################################################

pred[,] <- 0


# T4
pred[
  "GDS15_T4",
  "Group"
] <- 1


pred[
  "GDS15_T4",
  "GDS15_T0"
] <- 1


pred[
  "GDS15_T4",
  "GDS15_T5"
] <- 1


# T5
pred[
  "GDS15_T5",
  "Group"
] <- 1


pred[
  "GDS15_T5",
  "GDS15_T0"
] <- 1


pred[
  "GDS15_T5",
  "GDS15_T4"
] <- 1


# ID never predicts
pred[, "ID"] <- 0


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


imp_gds <-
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
cat("GDS MULTIPLE IMPUTATION COMPLETED\n")
cat("====================================================\n")

cat(
  "Number of imputations =",
  imp_gds$m,
  "\n"
)


############################################################
# 21. Check completed dataset
############################################################

cat("\nMissing values in completed dataset 1:\n")

print(
  
  colSums(
    
    is.na(
      
      complete(
        imp_gds,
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
          imp_gds,
          1
        )
      )
    ) > 0
  )
) {
  
  stop(
    "Completed GDS MI dataset still contains missing values."
  )
}


############################################################
# 22. MICE diagnostic plot
############################################################

plot(
  imp_gds
)


############################################################
# 23. Fit MMRM in each imputed dataset
############################################################

fit_gds_mi <-
  vector(
    
    mode = "list",
    
    length = imp_gds$m
  )


for (
  i in seq_len(
    imp_gds$m
  )
) {
  
  dat_i <-
    complete(
      imp_gds,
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
  
  
  fit_gds_mi[[i]] <-
    fit_gds_mmrm(
      dat_i
    )
}


cat(
  "\nSuccessfully fitted",
  length(fit_gds_mi),
  "GDS MI-MMRMs.\n"
)


############################################################
# 24. Barnard-Rubin scalar pooling function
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
      "q and u lengths are inconsistent."
    )
  }
  
  
  ##########################################################
  # Complete-data df
  ##########################################################
  
  if (
    length(dfcom) > 1
  ) {
    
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
    (
      1 + 1 / m
    ) * b
  
  
  se <-
    sqrt(
      total_var
    )
  
  
  ##########################################################
  # Relative increase / lambda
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
        (
          1 + 1 / m
        ) * b
      ) /
      ubar
    
    
    lambda <-
      (
        (
          1 + 1 / m
        ) * b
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
  # Final small-sample df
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
  # Test statistics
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
      df = df_BR
    )
  
  
  lower <-
    qbar -
    crit * se
  
  
  upper <-
    qbar +
    crit * se
  
  
  ##########################################################
  # FMI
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
# 25. Create storage vectors
############################################################

M <-
  imp_gds$m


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
# 26. Extract estimates from every imputed model
############################################################

for (
  i in seq_len(M)
) {
  
  fit_i <-
    fit_gds_mi[[i]]
  
  
  ##########################################################
  # Fixed effects / covariance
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
  # T4 E - M = GroupE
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
  # KR denominator df from emmeans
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
  
  
  diff_df_i <-
    as.data.frame(
      
      summary(
        diff_i,
        infer = c(TRUE, TRUE)
      )
    )
  
  
  T4_dfcom[i] <-
    diff_df_i$df[
      diff_df_i$Time == "T4"
    ]
  
  
  T5_dfcom[i] <-
    diff_df_i$df[
      diff_df_i$Time == "T5"
    ]
  
  
  ##########################################################
  # Group × Time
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
# 27. Check KR complete-data df
############################################################

cat("\n")
cat("====================================================\n")
cat("COMPLETE-DATA KR DF ACROSS GDS IMPUTATIONS\n")
cat("====================================================\n")


cat("\nT4:\n")
print(
  summary(
    T4_dfcom
  )
)


cat("\nT5:\n")
print(
  summary(
    T5_dfcom
  )
)


cat("\nInteraction:\n")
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
# 30. Pool Group × Time interaction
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
# 31. Final MI result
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
cat("GDS MI-ITT-MMRM: E - M\n")
cat("====================================================\n")

print(
  MI_result,
  width = Inf
)


cat("\n")
cat("====================================================\n")
cat("GDS MI-ITT-MMRM: GROUP × TIME\n")
cat("====================================================\n")

print(
  MI_interaction,
  width = Inf
)


############################################################
# ==========================================================
# PART D
# FINAL TABLES
# ==========================================================
############################################################


############################################################
# 32. Combine ITT / PP / MI contrasts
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


Final_GDS_contrasts <-
  bind_rows(
    
    ITT_result,
    
    PP_result,
    
    MI_result_clean
  )


cat("\n")
cat("####################################################\n")
cat("#           FINAL GDS CONTRAST RESULTS             #\n")
cat("####################################################\n")




############################################################
# 33. Combine interaction tests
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


Final_GDS_interaction <-
  bind_rows(
    
    ITT_interaction_final,
    
    PP_interaction_final,
    
    MI_interaction_final
  )


cat("\n")
cat("####################################################\n")
cat("#       FINAL GDS GROUP × TIME RESULTS             #\n")
cat("####################################################\n")




############################################################
# 34. Raw observed descriptive statistics
############################################################

gds_long_observed <-
  make_gds_long(
    gds
  )


GDS_raw_summary <-
  gds_long_observed %>%
  
  filter(
    !is.na(GDS)
  ) %>%
  
  group_by(
    Time,
    Group
  ) %>%
  
  summarise(
    
    N =
      n(),
    
    Mean =
      mean(GDS),
    
    SD =
      sd(GDS),
    
    .groups =
      "drop"
  )


cat("\n")
cat("====================================================\n")
cat("RAW OBSERVED GDS SUMMARY\n")
cat("====================================================\n")

print(
  GDS_raw_summary
)


############################################################
# 35. Save important objects
############################################################

saveRDS(
  fit_gds_itt,
  "GDS_Observed_ITT_MMRM_fit.rds"
)


saveRDS(
  fit_gds_pp,
  "GDS_PP_MMRM_fit.rds"
)


saveRDS(
  imp_gds,
  "GDS_MI_50_mice.rds"
)


saveRDS(
  fit_gds_mi,
  "GDS_MI_50_MMRM_fits.rds"
)


saveRDS(
  Final_GDS_contrasts,
  "GDS_Final_contrasts.rds"
)


saveRDS(
  Final_GDS_interaction,
  "GDS_Final_interaction.rds"
)


############################################################
# 36. Export CSV
############################################################

write.csv(
  
  Final_GDS_contrasts,
  
  "GDS_Final_contrasts.csv",
  
  row.names = FALSE
)


write.csv(
  
  Final_GDS_interaction,
  
  "GDS_Final_interaction.csv",
  
  row.names = FALSE
)


write.csv(
  
  MI_result,
  
  "GDS_MI_ITT_detailed_results.csv",
  
  row.names = FALSE
)


write.csv(
  
  GDS_raw_summary,
  
  "GDS_raw_observed_summary.csv",
  
  row.names = FALSE
)


############################################################
# 37. Reproducibility info
############################################################

capture.output(
  
  sessionInfo(),
  
  file =
    "GDS_analysis_sessionInfo.txt"
)


############################################################
# 38. Final print
############################################################

cat("\n")
cat("====================================================\n")
cat("GDS ANALYSIS COMPLETED\n")
cat("====================================================\n")


cat("\nFinal contrasts:\n")

print(
  Final_GDS_contrasts,
  width = Inf
)


cat("\nFinal interactions:\n")

print(
  Final_GDS_interaction,
  width = Inf
)


cat("\nMI detailed:\n")

print(
  MI_result,
  width = Inf
)


cat("\nMI interaction detailed:\n")

print(
  MI_interaction,
  width = Inf
)