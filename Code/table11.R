############################################################
# FINAL TABLE 11 ANALYSIS
#
# Updated master compatibility:
#   Compatible with the revised Master_RCT_76.rds containing
#   fasting glucose, HbA1c, and Sufentanil. Table 11 outcome
#   variables and statistical methods are unchanged.
#
# Outcomes:
#   1. Number of PCIA button presses within 48 h
#   2. Number of rescue analgesic requests within 48 h
#
# Source:
#   Master_RCT_76.rds
#
# Main analysis:
#   Participants with available postoperative analgesia data
#
# Statistics:
#   Median (IQR)
#   Mann-Whitney U test
#   Two-sided asymptotic P
#   Standardized Z
#
# Missing values:
#   Remain NA
#   No imputation
############################################################


############################################################
# 0. Packages
############################################################

library(dplyr)
library(tibble)


############################################################
# 1. Read master
############################################################

dat <- readRDS("Master_RCT_76.rds")


dat <- dat %>%
  mutate(
    
    Group = factor(
      Group,
      levels = c("M", "E")
    ),
    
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


############################################################
# 2. Find variable names
############################################################
############################################################
# 2. Automatically identify Table 11 variables
############################################################

cat("\n====================================================\n")
cat("POSSIBLE TABLE 11 VARIABLES IN MASTER\n")
cat("====================================================\n")

candidate_names <- names(dat)[
  grepl(
    "PCIA|rescue|analges",
    names(dat),
    ignore.case = TRUE
  )
]

print(candidate_names)


############################################################
# Helper:
# Find numeric outcome variable while excluding
# availability / missingness / flag variables
############################################################

find_outcome_var <- function(
    data,
    include_pattern,
    label
) {
  
  nm <- names(data)
  
  hits <- nm[
    grepl(
      include_pattern,
      nm,
      ignore.case = TRUE
    )
  ]
  
  # Exclude metadata variables
  hits <- hits[
    !grepl(
      "available|availability|missing|flag|status|data_available",
      hits,
      ignore.case = TRUE
    )
  ]
  
  # Keep numeric/integer variables only
  hits <- hits[
    sapply(
      data[hits],
      function(x) {
        is.numeric(x) ||
          is.integer(x)
      }
    )
  ]
  
  cat(
    "\nCandidate variables for",
    label,
    ":\n"
  )
  
  print(hits)
  
  
  if (length(hits) == 0) {
    
    stop(
      paste0(
        "No numeric variable found for ",
        label,
        ". Please inspect candidate_names."
      )
    )
  }
  
  
  ##########################################################
  # Prefer variables having approximately 64 observed values
  # because current PCIA/rescue data are expected in
  # E=32 + M=32 participants.
  ##########################################################
  
  n_obs <- sapply(
    data[hits],
    function(x) sum(!is.na(x))
  )
  
  
  candidate_table <- data.frame(
    Variable = hits,
    Observed_N = n_obs
  )
  
  
  cat(
    "\nObserved counts for candidate variables:\n"
  )
  
  print(candidate_table)
  
  
  # Prefer N = 64
  preferred <- hits[
    n_obs == 64
  ]
  
  
  if (length(preferred) == 1) {
    
    cat(
      "\nSelected:",
      preferred,
      "\n"
    )
    
    return(preferred)
  }
  
  
  if (length(hits) == 1) {
    
    cat(
      "\nSelected:",
      hits,
      "\n"
    )
    
    return(hits)
  }
  
  
  stop(
    paste0(
      "More than one possible variable found for ",
      label,
      ". See printed candidate table."
    )
  )
}


############################################################
# PCIA button presses
############################################################

v_pcia <- find_outcome_var(
  
  dat,
  
  include_pattern =
    "PCIA",
  
  label =
    "PCIA button presses"
)


############################################################
# Rescue analgesic requests
############################################################

v_rescue <- find_outcome_var(
  
  dat,
  
  include_pattern =
    "rescue.*analg|analg.*rescue",
  
  label =
    "rescue analgesic requests"
)


cat("\n====================================================\n")
cat("FINAL TABLE 11 VARIABLE MAPPING\n")
cat("====================================================\n")

cat(
  "PCIA =",
  v_pcia,
  "\n"
)

cat(
  "Rescue analgesia =",
  v_rescue,
  "\n"
)


############################################################
# 3. Prepare analysis dataset
############################################################

tab11_dat <- dat %>%
  transmute(
    
    ID = ID,
    
    Group = factor(
      Group,
      levels = c("M", "E")
    ),
    
    PP = PP,
    
    PCIA =
      as.numeric(
        .data[[v_pcia]]
      ),
    
    Rescue =
      as.numeric(
        .data[[v_rescue]]
      )
  )


############################################################
# 4. Availability audit
############################################################

Table11_availability <- tab11_dat %>%
  group_by(Group) %>%
  summarise(
    
    Randomized_N =
      n(),
    
    PCIA_N =
      sum(
        !is.na(PCIA)
      ),
    
    PCIA_missing =
      sum(
        is.na(PCIA)
      ),
    
    Rescue_N =
      sum(
        !is.na(Rescue)
      ),
    
    Rescue_missing =
      sum(
        is.na(Rescue)
      ),
    
    .groups = "drop"
  )


cat("\n====================================================\n")
cat("TABLE 11 AVAILABILITY\n")
cat("====================================================\n")

print(
  Table11_availability
)


############################################################
# Expected current master:
#
# Group E:
#   PCIA   = 32
#   Rescue = 32
#
# Group M:
#   PCIA   = 32
#   Rescue = 32
############################################################


############################################################
# 5. Raw value audit
############################################################

cat("\nPCIA values by group:\n")

print(
  table(
    tab11_dat$Group,
    tab11_dat$PCIA,
    useNA = "ifany"
  )
)


cat("\nRescue analgesic values by group:\n")

print(
  table(
    tab11_dat$Group,
    tab11_dat$Rescue,
    useNA = "ifany"
  )
)


############################################################
# 6. Median (IQR) formatter
############################################################

format_median_iqr <- function(
    x,
    digits = 2
) {
  
  x <- x[
    !is.na(x)
  ]
  
  
  if (length(x) == 0) {
    
    return("—")
  }
  
  
  q <- quantile(
    
    x,
    
    probs = c(
      0.25,
      0.50,
      0.75
    ),
    
    names = FALSE,
    
    type = 7
  )
  
  
  ##########################################################
  # Remove unnecessary trailing zeros for count outcomes
  ##########################################################
  
  fmt <- function(z) {
    
    if (
      abs(z - round(z)) <
      1e-10
    ) {
      
      return(
        as.character(
          round(z)
        )
      )
      
    }
    
    
    formatC(
      z,
      format = "f",
      digits = digits
    )
  }
  
  
  paste0(
    
    fmt(q[2]),
    
    " (",
    
    fmt(q[1]),
    
    ", ",
    
    fmt(q[3]),
    
    ")"
  )
}


############################################################
# 7. Mann-Whitney U + asymptotic P + signed Z
#
# R wilcox.test:
#   exact = FALSE
#   correct = FALSE
#
# This matches the intended two-sided asymptotic test.
#
# Z sign:
#   based on E versus M mean ranks.
#   Negative Z means E tends to have lower ranks.
############################################################

mann_whitney_full <- function(
    xE,
    xM
) {
  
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
        
        nE = nE,
        
        nM = nM,
        
        U = NA_real_,
        
        Z = NA_real_,
        
        P_value = NA_real_
      )
    )
  }
  
  
  ##########################################################
  # Combined ranks
  ##########################################################
  
  all_x <- c(
    xE,
    xM
  )
  
  
  ranks <- rank(
    all_x,
    ties.method = "average"
  )
  
  
  rank_E <- ranks[
    seq_len(nE)
  ]
  
  
  rank_M <- ranks[
    nE + seq_len(nM)
  ]
  
  
  R_E <- sum(
    rank_E
  )
  
  
  U_E <-
    R_E -
    nE * (nE + 1) / 2
  
  
  U_M <-
    nE * nM -
    U_E
  
  
  ##########################################################
  # Report smaller U, same convention as Table 9
  ##########################################################
  
  U_report <- min(
    U_E,
    U_M
  )
  
  
  ##########################################################
  # Two-sided asymptotic Wilcoxon test
  ##########################################################
  
  wt <- wilcox.test(
    
    xE,
    xM,
    
    alternative = "two.sided",
    
    exact = FALSE,
    
    correct = FALSE
  )
  
  
  p <- wt$p.value
  
  
  ##########################################################
  # Recover |Z| from the two-sided P
  ##########################################################
  
  abs_z <- qnorm(
    1 - p / 2
  )
  
  
  ##########################################################
  # Signed Z:
  #
  # E lower mean rank than M -> negative
  # E higher mean rank than M -> positive
  ##########################################################
  
  rank_direction <- sign(
    mean(rank_E) -
      mean(rank_M)
  )
  
  
  if (
    rank_direction == 0
  ) {
    
    Z <- 0
    
  } else {
    
    Z <-
      rank_direction *
      abs_z
  }
  
  
  tibble(
    
    nE =
      nE,
    
    nM =
      nM,
    
    U =
      U_report,
    
    Z =
      Z,
    
    P_value =
      p
  )
}


############################################################
# 8. Single outcome analysis
############################################################

analyse_table11_outcome <- function(
    data,
    variable,
    label,
    denominator_E,
    denominator_M
) {
  
  xE <- data[
    data$Group == "E",
    variable
  ][[1]]
  
  
  xM <- data[
    data$Group == "M",
    variable
  ][[1]]
  
  
  test <- mann_whitney_full(
    xE,
    xM
  )
  
  
  tibble(
    
    Outcome =
      label,
    
    Group_E_n_N =
      paste0(
        test$nE,
        "/",
        denominator_E
      ),
    
    Group_E_Median_IQR =
      format_median_iqr(
        xE
      ),
    
    Group_M_n_N =
      paste0(
        test$nM,
        "/",
        denominator_M
      ),
    
    Group_M_Median_IQR =
      format_median_iqr(
        xM
      ),
    
    U =
      test$U,
    
    Z =
      test$Z,
    
    P_value =
      test$P_value
  )
}


############################################################
# 9. Create Table 11 function
############################################################

make_table11 <- function(
    data,
    analysis_name,
    denominator_E,
    denominator_M
) {
  
  bind_rows(
    
    analyse_table11_outcome(
      
      data,
      
      variable =
        "PCIA",
      
      label =
        "Number of PCIA button presses",
      
      denominator_E =
        denominator_E,
      
      denominator_M =
        denominator_M
    ),
    
    
    analyse_table11_outcome(
      
      data,
      
      variable =
        "Rescue",
      
      label =
        "Number of rescue analgesic requests",
      
      denominator_E =
        denominator_E,
      
      denominator_M =
        denominator_M
    )
    
  ) %>%
    
    mutate(
      
      Analysis =
        analysis_name,
      
      .before = 1
    )
}


############################################################
# ==========================================================
# PART A
# CURRENT OBSERVED POSTOPERATIVE SET
# ==========================================================
############################################################


############################################################
# 10. Main current Table 11
############################################################

Table11_current <- make_table11(
  
  tab11_dat,
  
  analysis_name =
    "Current observed postoperative set",
  
  denominator_E =
    38,
  
  denominator_M =
    38
)


cat("\n####################################################\n")
cat("#       TABLE 11 - CURRENT MASTER RESULTS          #\n")
cat("####################################################\n")


print(
  Table11_current,
  width = Inf
)


############################################################
# ==========================================================
# PART B
# PP CHECK
# ==========================================================
############################################################


############################################################
# 11. PP dataset
############################################################

tab11_pp <- tab11_dat %>%
  filter(
    PP
  )


stopifnot(
  sum(tab11_pp$Group == "E") == 30,
  sum(tab11_pp$Group == "M") == 30
)


Table11_PP <- make_table11(
  
  tab11_pp,
  
  analysis_name =
    "PP",
  
  denominator_E =
    30,
  
  denominator_M =
    30
)


cat("\n####################################################\n")
cat("#              TABLE 11 - PP CHECK                #\n")
cat("####################################################\n")


print(
  Table11_PP,
  width = Inf
)


############################################################
# 12. Manuscript-ready main Table 11
############################################################

Table11_manuscript <- Table11_current %>%
  transmute(
    
    Outcome =
      Outcome,
    
    `Group E, n/N` =
      Group_E_n_N,
    
    `Group E, median (IQR)` =
      Group_E_Median_IQR,
    
    `Group M, n/N` =
      Group_M_n_N,
    
    `Group M, median (IQR)` =
      Group_M_Median_IQR,
    
    Z =
      round(
        Z,
        3
      ),
    
    P =
      P_value
  )


cat("\n####################################################\n")
cat("#       TABLE 11 - MANUSCRIPT FORMAT              #\n")
cat("####################################################\n")


print(
  Table11_manuscript,
  width = Inf
)


############################################################
# 13. Descriptive raw summaries
############################################################

Table11_raw_summary <- bind_rows(
  
  tab11_dat %>%
    group_by(Group) %>%
    summarise(
      
      Outcome =
        "PCIA button presses",
      
      N =
        sum(
          !is.na(PCIA)
        ),
      
      Mean =
        mean(
          PCIA,
          na.rm = TRUE
        ),
      
      SD =
        sd(
          PCIA,
          na.rm = TRUE
        ),
      
      Median =
        median(
          PCIA,
          na.rm = TRUE
        ),
      
      Q1 =
        quantile(
          PCIA,
          0.25,
          na.rm = TRUE
        ),
      
      Q3 =
        quantile(
          PCIA,
          0.75,
          na.rm = TRUE
        ),
      
      Min =
        min(
          PCIA,
          na.rm = TRUE
        ),
      
      Max =
        max(
          PCIA,
          na.rm = TRUE
        ),
      
      .groups =
        "drop"
    ),
  
  
  tab11_dat %>%
    group_by(Group) %>%
    summarise(
      
      Outcome =
        "Rescue analgesic requests",
      
      N =
        sum(
          !is.na(Rescue)
        ),
      
      Mean =
        mean(
          Rescue,
          na.rm = TRUE
        ),
      
      SD =
        sd(
          Rescue,
          na.rm = TRUE
        ),
      
      Median =
        median(
          Rescue,
          na.rm = TRUE
        ),
      
      Q1 =
        quantile(
          Rescue,
          0.25,
          na.rm = TRUE
        ),
      
      Q3 =
        quantile(
          Rescue,
          0.75,
          na.rm = TRUE
        ),
      
      Min =
        min(
          Rescue,
          na.rm = TRUE
        ),
      
      Max =
        max(
          Rescue,
          na.rm = TRUE
        ),
      
      .groups =
        "drop"
    )
)


cat("\n====================================================\n")
cat("TABLE 11 RAW SUMMARY\n")
cat("====================================================\n")


print(
  Table11_raw_summary,
  width = Inf
)


############################################################
# 14. Save results
############################################################

write.csv(
  
  Table11_current,
  
  "Table11_current_results.csv",
  
  row.names = FALSE
)


write.csv(
  
  Table11_PP,
  
  "Table11_PP_results.csv",
  
  row.names = FALSE
)


write.csv(
  
  Table11_manuscript,
  
  "Table11_manuscript_format.csv",
  
  row.names = FALSE
)


write.csv(
  
  Table11_availability,
  
  "Table11_availability.csv",
  
  row.names = FALSE
)


write.csv(
  
  Table11_raw_summary,
  
  "Table11_raw_summary.csv",
  
  row.names = FALSE
)


saveRDS(
  
  list(
    
    Table11_current =
      Table11_current,
    
    Table11_PP =
      Table11_PP,
    
    Table11_manuscript =
      Table11_manuscript,
    
    Table11_availability =
      Table11_availability,
    
    Table11_raw_summary =
      Table11_raw_summary
  ),
  
  "Table11_final_analysis.rds"
)


############################################################
# 15. Reproducibility
############################################################

capture.output(
  
  sessionInfo(),
  
  file =
    "Table11_sessionInfo.txt"
)


############################################################
# 16. FINAL PRINT
############################################################

cat("\n====================================================\n")
cat("TABLE 11 ANALYSIS COMPLETED\n")
cat("====================================================\n")


cat("\nAvailability:\n")

print(
  Table11_availability
)


cat("\nCurrent results:\n")

print(
  Table11_current,
  width = Inf
)


cat("\nPP check:\n")

print(
  Table11_PP,
  width = Inf
)


cat("\nManuscript table:\n")

print(
  Table11_manuscript,
  width = Inf
)