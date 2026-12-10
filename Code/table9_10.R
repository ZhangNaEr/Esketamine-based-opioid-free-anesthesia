############################################################
# FINAL TABLE 9 + TABLE 10 ANALYSIS
#
# Source:
#   Master_RCT_76.rds
#
# TABLE 9:
#   Intraoperative medication consumption
#   - Current Excel / master only
#   - Median (IQR)
#   - Mann-Whitney U for medications used in BOTH groups
#   - Group-specific medications: descriptive only
#   - Sufentanil available; regimen-specific to Group M
#
# TABLE 10:
#   Postoperative adverse events
#   - Current observed AE records only
#   - Missing AE remains missing, NEVER recoded to 0
#   - Fisher exact test
#   - Risk difference E - M with Newcombe 95% CI
#   - Bonferroni correction across 5 AEs
#
# Main populations:
#   Table 9 = all participants with current medication data
#   Table 10 = all participants with current AE data
#
# PP versions are additionally generated for sensitivity/checking.
############################################################


############################################################
# 0. Packages
############################################################

library(dplyr)
library(tidyr)
library(tibble)


############################################################
# 1. Read current master dataset
############################################################

dat <- readRDS("Master_RCT_76.rds")

stopifnot(
  "Sufentanil_ug" %in% names(dat)
)


############################################################
# 2. Basic checks
############################################################

dat <- dat %>%
  mutate(
    Group = factor(Group, levels = c("M", "E")),
    PP = as.logical(PP)
  )


stopifnot(
  nrow(dat) == 76,
  length(unique(dat$ID)) == 76,
  sum(dat$Group == "E") == 38,
  sum(dat$Group == "M") == 38,
  sum(dat$PP & dat$Group == "E") == 30,
  sum(dat$PP & dat$Group == "M") == 30
)


cat("\n====================================================\n")
cat("MASTER DATA CHECK\n")
cat("====================================================\n")

print(
  table(dat$Group)
)

print(
  table(dat$Group, dat$PP)
)


############################################################
# 3. Helper:
#    automatically identify current master variable names
############################################################

pick_var <- function(data,
                     candidates,
                     label,
                     required = TRUE) {
  
  hit <- candidates[
    candidates %in% names(data)
  ]
  
  
  if (length(hit) == 0) {
    
    if (required) {
      
      stop(
        paste0(
          "\nCannot find variable for: ",
          label,
          "\nTried: ",
          paste(candidates, collapse = ", "),
          "\n\nPlease run names(dat) and check the master variable name."
        )
      )
      
    } else {
      
      return(NA_character_)
    }
  }
  
  
  if (length(hit) > 1) {
    
    cat(
      "\nMultiple candidates found for",
      label,
      ":",
      paste(hit, collapse = ", "),
      "\nUsing:",
      hit[1],
      "\n"
    )
  }
  
  
  hit[1]
}


############################################################
# ==========================================================
# PART A
# TABLE 9
# INTRAOPERATIVE MEDICATION CONSUMPTION
# ==========================================================
############################################################


############################################################
# 4. Identify medication variables
############################################################

v_esketamine <- pick_var(
  dat,
  c(
    "Esketamine_mg",
    "Esketamine",
    "Esketaminemg"
  ),
  "Esketamine"
)


v_propofol <- pick_var(
  dat,
  c(
    "Propofol_mg",
    "Propofol",
    "Propofolmg"
  ),
  "Propofol"
)


v_etomidate <- pick_var(
  dat,
  c(
    "Etomidate_mg",
    "Etomidate",
    "Etomidatemg"
  ),
  "Etomidate"
)


v_dex <- pick_var(
  dat,
  c(
    "Dexmedetomidine_ug",
    "Dexmedetomidine",
    "Dexmedetomidineug",
    "Dexmedetomidineµg"
  ),
  "Dexmedetomidine"
)


v_remi <- pick_var(
  dat,
  c(
    "Remifentanil_mg",
    "Remifentanil",
    "Remifentanilmg",
    "Remifentanil_ug"
  ),
  "Remifentanil"
)


v_suf <- pick_var(
  dat,
  c(
    "Sufentanil_ug",
    "Sufentanil",
    "Sufentanilug",
    "Sufentanilµg"
  ),
  "Sufentanil"
)


v_norepi <- pick_var(
  dat,
  c(
    "Norepinephrine_ug",
    "Norepinephrine",
    "Norepinephrineug",
    "Norepinephrineµg"
  ),
  "Norepinephrine"
)


v_atropine <- pick_var(
  dat,
  c(
    "Atropine_mg",
    "Atropine",
    "Atropinemg"
  ),
  "Atropine"
)


cat("\n====================================================\n")
cat("TABLE 9 VARIABLE MAPPING\n")
cat("====================================================\n")

Medication_variable_mapping <- tibble(
  
  Medication = c(
    "Esketamine",
    "Propofol",
    "Etomidate",
    "Dexmedetomidine",
    "Sufentanil",
    "Remifentanil",
    "Norepinephrine",
    "Atropine"
  ),
  
  Master_variable = c(
    v_esketamine,
    v_propofol,
    v_etomidate,
    v_dex,
    v_suf,
    v_remi,
    v_norepi,
    v_atropine
  )
)

print(
  Medication_variable_mapping
)


############################################################
# 5. Build medication analysis dataset
############################################################

med <- dat %>%
  transmute(
    
    ID = ID,
    
    Group = factor(
      Group,
      levels = c("M", "E")
    ),
    
    PP = PP,
    
    Esketamine =
      as.numeric(.data[[v_esketamine]]),
    
    Propofol =
      as.numeric(.data[[v_propofol]]),
    
    Etomidate =
      as.numeric(.data[[v_etomidate]]),
    
    Dexmedetomidine =
      as.numeric(.data[[v_dex]]),
    
    Remifentanil =
      as.numeric(.data[[v_remi]]),
    
    Norepinephrine =
      as.numeric(.data[[v_norepi]]),
    
    Atropine =
      as.numeric(.data[[v_atropine]])
  )


############################################################
# 6. Medication availability audit
############################################################

cat("\n====================================================\n")
cat("TABLE 9 MEDICATION AVAILABILITY\n")
cat("====================================================\n")


Medication_availability <- med %>%
  group_by(Group) %>%
  summarise(
    
    Randomized_N = n(),
    
    Esketamine_N =
      sum(!is.na(Esketamine)),
    
    Propofol_N =
      sum(!is.na(Propofol)),
    
    Etomidate_N =
      sum(!is.na(Etomidate)),
    
    Dexmedetomidine_N =
      sum(!is.na(Dexmedetomidine)),
    
    Remifentanil_N =
      sum(!is.na(Remifentanil)),
    
    Norepinephrine_N =
      sum(!is.na(Norepinephrine)),
    
    Atropine_N =
      sum(!is.na(Atropine)),
    
    .groups = "drop"
  )


print(
  Medication_availability
)


############################################################
# Expected from current master:
#
# Propofol availability:
#   E = 33
#   M = 34
#
# This is our main current medication analysis set.
############################################################


############################################################
# 7. Check group-specific medication structure
############################################################

cat("\nEsketamine observed by group:\n")

print(
  table(
    med$Group,
    !is.na(med$Esketamine)
  )
)


cat("\nSufentanil observed by group:\n")

print(
  table(
    med$Group,
    !is.na(med$Sufentanil)
  )
)

cat("\nRemifentanil observed by group:\n")

print(
  table(
    med$Group,
    !is.na(med$Remifentanil)
  )
)


############################################################
# IMPORTANT:
#
# Current regimen should normally show:
#
# Esketamine:
#   E observed
#   M structural NA
#
# Sufentanil:
#   M observed
#   E structural NA
#
# Remifentanil:
#   M observed
#   E structural NA
#
# Structural missingness is NOT coded as zero.
############################################################


############################################################
# 8. Median / IQR formatter
############################################################

format_median_iqr <- function(x,
                              digits = 2) {
  
  x <- x[
    !is.na(x)
  ]
  
  
  if (length(x) == 0) {
    
    return("—")
  }
  
  
  q <- quantile(
    x,
    probs = c(0.25, 0.50, 0.75),
    names = FALSE,
    type = 7
  )
  
  
  paste0(
    
    formatC(
      q[2],
      format = "f",
      digits = digits
    ),
    
    " (",
    
    formatC(
      q[1],
      format = "f",
      digits = digits
    ),
    
    ", ",
    
    formatC(
      q[3],
      format = "f",
      digits = digits
    ),
    
    ")"
  )
}


############################################################
# 9. Calculate Mann-Whitney U manually
#
# SPSS typically reports the smaller of the two U values.
############################################################

mann_whitney_test <- function(xE,
                              xM) {
  
  xE <- xE[
    !is.na(xE)
  ]
  
  xM <- xM[
    !is.na(xM)
  ]
  
  
  nE <- length(xE)
  
  nM <- length(xM)
  
  
  if (
    nE == 0 ||
    nM == 0
  ) {
    
    return(
      tibble(
        U = NA_real_,
        P_value = NA_real_
      )
    )
  }
  
  
  all_x <- c(
    xE,
    xM
  )
  
  
  r <- rank(
    all_x,
    ties.method = "average"
  )
  
  
  R_E <- sum(
    r[
      seq_len(nE)
    ]
  )
  
  
  U_E <-
    R_E -
    nE * (nE + 1) / 2
  
  
  U_M <-
    nE * nM -
    U_E
  
  
  U_small <-
    min(
      U_E,
      U_M
    )
  
  
  wt <- wilcox.test(
    
    xE,
    xM,
    
    alternative = "two.sided",
    
    exact = FALSE,
    
    correct = FALSE
  )
  
  
  tibble(
    
    U =
      U_small,
    
    P_value =
      wt$p.value
  )
}


############################################################
# 10. Table 9 analysis function
############################################################

make_table9 <- function(data,
                        analysis_name,
                        denominator_E = 38,
                        denominator_M = 38) {
  
  medication_info <- tribble(
    
    ~Variable,
    ~Medication,
    ~Unit,
    ~Comparison,
    
    "Esketamine",
    "Esketamine",
    "mg",
    "E only",
    
    "Propofol",
    "Propofol",
    "mg",
    "Both",
    
    "Etomidate",
    "Etomidate",
    "mg",
    "Both",
    
    "Dexmedetomidine",
    "Dexmedetomidine",
    "µg",
    "Both",
    
    "Remifentanil",
    "Remifentanil",
    "mg",
    "M only",
    
    "Norepinephrine",
    "Norepinephrine",
    "µg",
    "Both",
    
    "Atropine",
    "Atropine",
    "mg",
    "Both"
  )
  
  
  out <- vector(
    "list",
    nrow(medication_info)
  )
  
  
  for (
    i in seq_len(
      nrow(medication_info)
    )
  ) {
    
    v <-
      medication_info$Variable[i]
    
    
    xE <- data[
      data$Group == "E",
      v
    ][[1]]
    
    
    xM <- data[
      data$Group == "M",
      v
    ][[1]]
    
    
    nE <-
      sum(
        !is.na(xE)
      )
    
    
    nM <-
      sum(
        !is.na(xM)
      )
    
    
    descE <-
      format_median_iqr(
        xE
      )
    
    
    descM <-
      format_median_iqr(
        xM
      )
    
    
    if (
      medication_info$Comparison[i] == "Both"
    ) {
      
      test <-
        mann_whitney_test(
          xE,
          xM
        )
      
      
      U <-
        test$U
      
      
      p <-
        test$P_value
      
    } else {
      
      U <-
        NA_real_
      
      
      p <-
        NA_real_
    }
    
    
    out[[i]] <- tibble(
      
      Analysis =
        analysis_name,
      
      Medication =
        medication_info$Medication[i],
      
      Unit =
        medication_info$Unit[i],
      
      Group_E_n_N =
        paste0(
          nE,
          "/",
          denominator_E
        ),
      
      Group_E_Median_IQR =
        descE,
      
      Group_M_n_N =
        paste0(
          nM,
          "/",
          denominator_M
        ),
      
      Group_M_Median_IQR =
        descM,
      
      U =
        U,
      
      P_value =
        p
    )
  }
  
  
  bind_rows(
    out
  )
}


############################################################
# 11. MAIN TABLE 9
#
# Use current observed medication data.
#
# No imputation.
#
# Denominator remains randomized N=38/group;
# n/N explicitly shows how many actually had medication data.
############################################################

Table9_current <- make_table9(
  
  med,
  
  analysis_name =
    "Current observed medication set",
  
  denominator_E = 38,
  
  denominator_M = 38
)


cat("\n####################################################\n")
cat("#       TABLE 9 - CURRENT MASTER RESULTS           #\n")
cat("####################################################\n")




############################################################
# 12. PP version of Table 9
############################################################

med_pp <- med %>%
  filter(
    PP
  )


stopifnot(
  sum(med_pp$Group == "E") == 30,
  sum(med_pp$Group == "M") == 30
)


Table9_PP <- make_table9(
  
  med_pp,
  
  analysis_name =
    "PP",
  
  denominator_E = 30,
  
  denominator_M = 30
)


cat("\n####################################################\n")
cat("#              TABLE 9 - PP CHECK                 #\n")
cat("####################################################\n")




############################################################
# ==========================================================
# PART B
# TABLE 10
# POSTOPERATIVE ADVERSE EVENTS
# ==========================================================
############################################################


############################################################
# 13. Prepare CURRENT adverse-event dataset
#
# Exact variables in Master_RCT_76.rds:
#
# Adverse_event_code
# Adverse_event_label
# Hypotension
# Nausea_vomiting
# Pruritus
# Somnolence
# Delirium
# adverse_event_data_available
#
# IMPORTANT:
# Missing AE stays missing.
# NEVER recode missing AE as "No event".
############################################################

ae <- dat %>%
  transmute(
    
    ID = ID,
    
    Group = factor(
      Group,
      levels = c("M", "E")
    ),
    
    PP = as.logical(PP),
    
    AE_code =
      as.numeric(Adverse_event_code),
    
    AE_label =
      Adverse_event_label,
    
    AE_available =
      adverse_event_data_available,
    
    Hypotension =
      as.integer(Hypotension),
    
    NauseaVomiting =
      as.integer(Nausea_vomiting),
    
    Pruritus =
      as.integer(Pruritus),
    
    Somnolence =
      as.integer(Somnolence),
    
    Delirium =
      as.integer(Delirium)
  )


############################################################
# 14. Audit AE coding
############################################################

cat("\n====================================================\n")
cat("CURRENT AE CODE FREQUENCY\n")
cat("====================================================\n")


print(
  table(
    ae$Group,
    ae$AE_code,
    useNA = "ifany"
  )
)


cat("\nAE labels:\n")

print(
  table(
    ae$Group,
    ae$AE_label,
    useNA = "ifany"
  )
)


############################################################
# 15. Check AE observed / missing counts
############################################################

AE_availability <- ae %>%
  group_by(Group) %>%
  summarise(
    
    Randomized_N =
      n(),
    
    AE_observed_N =
      sum(
        !is.na(AE_code)
      ),
    
    AE_missing_N =
      sum(
        is.na(AE_code)
      ),
    
    .groups =
      "drop"
  )


cat("\n====================================================\n")
cat("TABLE 10 AE AVAILABILITY\n")
cat("====================================================\n")

print(
  AE_availability
)


############################################################
# Expected current master:
#
# Group E:
#   observed = 32
#   missing  = 6
#
# Group M:
#   observed = 32
#   missing  = 6
############################################################


############################################################
# 16. Check derived binary variables
#
# IMPORTANT:
# Missing AE participants should remain NA across these
# derived AE variables.
############################################################

cat("\nDerived AE indicators:\n")

for (
  v in c(
    "Hypotension",
    "NauseaVomiting",
    "Pruritus",
    "Somnolence",
    "Delirium"
  )
) {
  
  cat("\n", v, "\n")
  
  print(
    table(
      ae$Group,
      ae[[v]],
      useNA = "ifany"
    )
  )
}


############################################################
# 17. Derive Any AE
############################################################

ae <- ae %>%
  mutate(
    
    AnyAE =
      case_when(
        
        is.na(AE_code) ~
          NA_integer_,
        
        AE_code == 0 ~
          0L,
        
        TRUE ~
          1L
      )
  )


############################################################
# 18. Wilson CI for one proportion
############################################################

wilson_ci <- function(
    x,
    n,
    conf.level = 0.95
) {
  
  if (n <= 0) {
    
    return(
      c(
        lower = NA_real_,
        upper = NA_real_
      )
    )
  }
  
  
  z <- qnorm(
    1 -
      (1 - conf.level) / 2
  )
  
  
  p <- x / n
  
  
  den <-
    1 +
    z^2 / n
  
  
  center <-
    (
      p +
        z^2 / (2 * n)
    ) /
    den
  
  
  half <-
    z *
    sqrt(
      p * (1 - p) / n +
        z^2 / (4 * n^2)
    ) /
    den
  
  
  c(
    
    lower =
      max(
        0,
        center - half
      ),
    
    upper =
      min(
        1,
        center + half
      )
  )
}


############################################################
# 19. Newcombe CI for risk difference
#
# RD = E - M
############################################################

newcombe_rd_ci <- function(
    xE,
    nE,
    xM,
    nM,
    conf.level = 0.95
) {
  
  pE <- xE / nE
  pM <- xM / nM
  
  rd <- pE - pM
  
  ciE <- unname(
    wilson_ci(
      xE,
      nE,
      conf.level
    )
  )
  
  ciM <- unname(
    wilson_ci(
      xM,
      nM,
      conf.level
    )
  )
  
  lower <-
    rd -
    sqrt(
      (pE - ciE[1])^2 +
        (ciM[2] - pM)^2
    )
  
  upper <-
    rd +
    sqrt(
      (ciE[2] - pE)^2 +
        (pM - ciM[1])^2
    )
  
  c(
    RD = unname(rd),
    Lower = unname(lower),
    Upper = unname(upper)
  )
}


############################################################
# 20. Analyze one AE
############################################################

analyse_ae <- function(
    data,
    variable,
    label
) {
  
  ##########################################################
  # Only participants with observed AE information
  ##########################################################
  
  tmp <- data %>%
    filter(
      !is.na(
        .data[[variable]]
      )
    )
  
  
  E <- tmp %>%
    filter(
      Group == "E"
    )
  
  
  M <- tmp %>%
    filter(
      Group == "M"
    )
  
  
  nE <- nrow(E)
  
  nM <- nrow(M)
  
  
  xE <- sum(
    E[[variable]] == 1
  )
  
  
  xM <- sum(
    M[[variable]] == 1
  )
  
  
  ##########################################################
  # 2 x 2 table
  ##########################################################
  
  tab <- matrix(
    
    c(
      xE,
      nE - xE,
      xM,
      nM - xM
    ),
    
    nrow = 2,
    
    byrow = TRUE,
    
    dimnames = list(
      
      Group =
        c(
          "E",
          "M"
        ),
      
      Outcome =
        c(
          "Event",
          "No_event"
        )
    )
  )
  
  
  ##########################################################
  # Two-sided Fisher exact test
  ##########################################################
  
  ft <- fisher.test(
    tab,
    alternative = "two.sided"
  )
  
  
  ##########################################################
  # Risk difference E - M
  ##########################################################
  
  rd <- newcombe_rd_ci(
    
    xE = xE,
    nE = nE,
    
    xM = xM,
    nM = nM
  )
  
  
  tibble(
    
    Adverse_event =
      label,
    
    Group_E_n =
      xE,
    
    Group_E_N =
      nE,
    
    Group_E_percent =
      100 * xE / nE,
    
    Group_M_n =
      xM,
    
    Group_M_N =
      nM,
    
    Group_M_percent =
      100 * xM / nM,
    
    Risk_difference_percent =
      100 *
      unname(
        rd["RD"]
      ),
    
    RD_Lower_95CI_percent =
      100 *
      unname(
        rd["Lower"]
      ),
    
    RD_Upper_95CI_percent =
      100 *
      unname(
        rd["Upper"]
      ),
    
    Fisher_P =
      ft$p.value
  )
}


############################################################
# 21. Function to generate Table 10
############################################################

make_table10 <- function(
    data,
    analysis_name
) {
  
  events <- tribble(
    
    ~Variable,
    ~Label,
    
    "Hypotension",
    "Hypotension",
    
    "NauseaVomiting",
    "Nausea and vomiting",
    
    "Pruritus",
    "Pruritus",
    
    "Somnolence",
    "Somnolence",
    
    "Delirium",
    "Delirium"
  )
  
  
  out <- vector(
    "list",
    nrow(events)
  )
  
  
  for (
    i in seq_len(
      nrow(events)
    )
  ) {
    
    out[[i]] <- analyse_ae(
      
      data = data,
      
      variable =
        events$Variable[i],
      
      label =
        events$Label[i]
    )
  }
  
  
  out <- bind_rows(
    out
  )
  
  
  ##########################################################
  # Bonferroni:
  # five predefined AE comparisons
  ##########################################################
  
  out <- out %>%
    mutate(
      
      Bonferroni_P =
        pmin(
          Fisher_P * 5,
          1
        ),
      
      Analysis =
        analysis_name,
      
      .before = 1
    )
  
  
  out
}


############################################################
# 22. CURRENT OBSERVED SAFETY SET
#
# This is based on actual current AE data.
#
# Expected:
#   E = 32
#   M = 32
############################################################

Table10_current <- make_table10(
  
  ae,
  
  analysis_name =
    "Current observed safety set"
)


cat("\n####################################################\n")
cat("#       TABLE 10 - CURRENT SAFETY SET              #\n")
cat("####################################################\n")




############################################################
# 23. PP version
############################################################

ae_pp <- ae %>%
  filter(
    PP
  )


cat("\nPP AE availability:\n")

print(
  ae_pp %>%
    group_by(Group) %>%
    summarise(
      
      PP_N =
        n(),
      
      AE_observed_N =
        sum(
          !is.na(AE_code)
        ),
      
      AE_missing_N =
        sum(
          is.na(AE_code)
        ),
      
      .groups = "drop"
    )
)


Table10_PP <- make_table10(
  
  ae_pp,
  
  analysis_name =
    "PP"
)


cat("\n####################################################\n")
cat("#              TABLE 10 - PP                      #\n")
cat("####################################################\n")




############################################################
# 24. Manuscript-ready current Table 10
############################################################

Table10_manuscript <- Table10_current %>%
  mutate(
    
    Group_E =
      sprintf(
        "%d/%d (%.1f%%)",
        Group_E_n,
        Group_E_N,
        Group_E_percent
      ),
    
    Group_M =
      sprintf(
        "%d/%d (%.1f%%)",
        Group_M_n,
        Group_M_N,
        Group_M_percent
      ),
    
    Risk_difference_95CI =
      sprintf(
        "%.1f (%.1f, %.1f)",
        Risk_difference_percent,
        RD_Lower_95CI_percent,
        RD_Upper_95CI_percent
      )
  ) %>%
  
  select(
    
    Adverse_event,
    
    Group_E,
    
    Group_M,
    
    Risk_difference_95CI,
    
    Fisher_P,
    
    Bonferroni_P
  )


cat("\n####################################################\n")
cat("#          TABLE 10 MANUSCRIPT FORMAT             #\n")
cat("####################################################\n")




############################################################
# 25. Any recorded AE
#
# Additional audit only.
# NOT one of the five Bonferroni comparisons.
############################################################

AnyAE_result <- analyse_ae(
  
  ae,
  
  variable =
    "AnyAE",
  
  label =
    "Any recorded adverse event"
)


cat("\n====================================================\n")
cat("ANY RECORDED AE - AUDIT ONLY\n")
cat("====================================================\n")



############################################################
# 26. Save
############################################################

write.csv(
  
  Table10_current,
  
  "Table10_current_AE_results.csv",
  
  row.names = FALSE
)


write.csv(
  
  Table10_PP,
  
  "Table10_PP_AE_results.csv",
  
  row.names = FALSE
)


write.csv(
  
  Table10_manuscript,
  
  "Table10_manuscript_format.csv",
  
  row.names = FALSE
)


write.csv(
  
  AE_availability,
  
  "Table10_AE_availability.csv",
  
  row.names = FALSE
)


saveRDS(
  
  list(
    
    Table10_current =
      Table10_current,
    
    Table10_PP =
      Table10_PP,
    
    Table10_manuscript =
      Table10_manuscript,
    
    AE_availability =
      AE_availability,
    
    AnyAE_result =
      AnyAE_result
  ),
  
  "Table10_final_analysis.rds"
)


############################################################
# 27. FINAL PRINT
############################################################

cat("\n====================================================\n")
cat("TABLE 10 ANALYSIS COMPLETED\n")
cat("====================================================\n")


cat("\nAE coding:\n")

print(
  table(
    ae$Group,
    ae$AE_code,
    useNA = "ifany"
  )
)


cat("\nAvailability:\n")

print(
  AE_availability
)


cat("\nCurrent safety results:\n")



cat("\nPP results:\n")



cat("\nAny AE:\n")

