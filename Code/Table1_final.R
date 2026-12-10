############################################################
# FINAL TABLE 1 ANALYSIS
# Current source: Master_RCT_76.rds
#
# Panel A: ITT population (E=38, M=38)
#   Baseline characteristics only
#
# Panel B: PP population (E=30, M=30)
#   Baseline + perioperative characteristics
#
# Continuous variables:
#   mean ± SD; independent-samples Student t test
#
# Categorical variables:
#   n (%); Pearson chi-square test without Yates correction
############################################################

library(dplyr)
library(tibble)

############################################################
# 1. Read current master data
############################################################

dat <- readRDS("Master_RCT_76.rds")

stopifnot(
  all(
    c(
      "Fasting_glucose_mmol_L",
      "HbA1c_percent"
    ) %in% names(dat)
  )
)

stopifnot(
  nrow(dat) == 76,
  sum(dat$Group == "E") == 38,
  sum(dat$Group == "M") == 38,
  sum(dat$PP & dat$Group == "E") == 30,
  sum(dat$PP & dat$Group == "M") == 30
)

dat <- dat %>%
  mutate(
    Group = factor(Group, levels = c("E", "M")),
    PP = as.logical(PP),

    Gender_f = factor(
      Gender_code,
      levels = c(1, 2),
      labels = c("Male", "Female")
    ),

    ASA_f = factor(
      ASA_code,
      levels = c(1, 2, 3),
      labels = c("I", "II", "III")
    ),

    Education_f = factor(
      Education_code,
      levels = c(1, 2, 3, 4),
      labels = c(
        "Illiterate",
        "Primary school",
        "Junior high school",
        "Senior high school and above"
      )
    ),

    Side_f = factor(
      Surgical_side_code,
      levels = c(1, 2),
      labels = c("Left", "Right")
    )
  )

itt <- dat
pp  <- dat %>% filter(PP)

############################################################
# 2. Formatting helpers
############################################################

fmt_mean_sd <- function(x) {
  sprintf("%.2f±%.2f", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
}

fmt_p <- function(p) {
  ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
}

fmt_stat <- function(x) {
  sprintf("%.3f", x)
}

############################################################
# 3. Continuous-variable row
############################################################

continuous_row <- function(data, variable, label) {

  xE <- data %>%
    filter(Group == "E") %>%
    pull(all_of(variable))

  xM <- data %>%
    filter(Group == "M") %>%
    pull(all_of(variable))

  xE <- xE[!is.na(xE)]
  xM <- xM[!is.na(xM)]

  tt <- t.test(
    xE,
    xM,
    var.equal = TRUE
  )

  tibble(
    Characteristic = label,
    `Group E` = fmt_mean_sd(xE),
    `Group M` = fmt_mean_sd(xM),
    `t/χ²` = fmt_stat(unname(tt$statistic)),
    P = fmt_p(tt$p.value)
  )
}

############################################################
# 4. Categorical-variable block
############################################################

categorical_block <- function(data, variable, label) {

  x <- data[[variable]]
  g <- data$Group

  tab <- table(
    g,
    x,
    useNA = "no"
  )

  # Pearson chi-square WITHOUT Yates correction
  cs <- suppressWarnings(
    chisq.test(
      tab,
      correct = FALSE
    )
  )

  header <- tibble(
    Characteristic = label,
    `Group E` = "",
    `Group M` = "",
    `t/χ²` = fmt_stat(unname(cs$statistic)),
    P = fmt_p(cs$p.value)
  )

  levs <- levels(x)

  rows <- lapply(
    levs,
    function(lev) {

      nE <- sum(g == "E" & x == lev, na.rm = TRUE)
      nM <- sum(g == "M" & x == lev, na.rm = TRUE)

      denE <- sum(g == "E" & !is.na(x))
      denM <- sum(g == "M" & !is.na(x))

      tibble(
        Characteristic = paste0("  ", lev),
        `Group E` = sprintf("%d(%.1f)", nE, 100 * nE / denE),
        `Group M` = sprintf("%d(%.1f)", nM, 100 * nM / denM),
        `t/χ²` = "",
        P = ""
      )
    }
  )

  bind_rows(
    header,
    bind_rows(rows)
  )
}

############################################################
# 5. PANEL A — ITT
############################################################

Table1A_ITT <- bind_rows(

  continuous_row(
    itt,
    "Age_years",
    "Age (years)"
  ),

  categorical_block(
    itt,
    "Gender_f",
    "Gender, n (%)"
  ),

  continuous_row(
    itt,
    "BMI_kg_m2",
    "BMI (kg/m²)"
  ),

  continuous_row(
    itt,
    "Fasting_glucose_mmol_L",
    "Fasting blood glucose (mmol/L)"
  ),

  continuous_row(
    itt,
    "HbA1c_percent",
    "Glycated hemoglobin (HbA1c), %"
  ),

  categorical_block(
    itt,
    "ASA_f",
    "ASA classification, n (%)"
  ),

  categorical_block(
    itt,
    "Education_f",
    "Education level, n (%)"
  ),

  categorical_block(
    itt,
    "Side_f",
    "Surgical side, n (%)"
  )
)

############################################################
# 6. PANEL B — PP
############################################################

Table1B_PP <- bind_rows(

  continuous_row(
    pp,
    "Age_years",
    "Age (years)"
  ),

  categorical_block(
    pp,
    "Gender_f",
    "Gender, n (%)"
  ),

  continuous_row(
    pp,
    "BMI_kg_m2",
    "BMI (kg/m²)"
  ),

  continuous_row(
    pp,
    "Fasting_glucose_mmol_L",
    "Fasting blood glucose (mmol/L)"
  ),

  continuous_row(
    pp,
    "HbA1c_percent",
    "Glycated hemoglobin (HbA1c), %"
  ),

  categorical_block(
    pp,
    "ASA_f",
    "ASA classification, n (%)"
  ),

  categorical_block(
    pp,
    "Education_f",
    "Education level, n (%)"
  ),

  categorical_block(
    pp,
    "Side_f",
    "Surgical side, n (%)"
  ),

  continuous_row(
    pp,
    "Operation_time_min",
    "Operation time (min)"
  ),

  continuous_row(
    pp,
    "Blood_loss_mL",
    "Intraoperative blood loss (mL)"
  ),

  continuous_row(
    pp,
    "Fluid_infusion_mL",
    "Intraoperative fluid infusion volume (mL)"
  )
)

############################################################
# 7. Audit sample sizes / missingness
############################################################

cat("\n====================================================\n")
cat("TABLE 1 SAMPLE-SIZE CHECK\n")
cat("====================================================\n")

cat(
  "ITT: E =",
  sum(itt$Group == "E"),
  "; M =",
  sum(itt$Group == "M"),
  "; total =",
  nrow(itt),
  "\n"
)

cat(
  "PP: E =",
  sum(pp$Group == "E"),
  "; M =",
  sum(pp$Group == "M"),
  "; total =",
  nrow(pp),
  "\n"
)

cat("\nBaseline glucose/HbA1c availability:\n")

print(
  itt %>%
    group_by(Group) %>%
    summarise(
      Randomized_N = n(),
      Fasting_glucose_N = sum(!is.na(Fasting_glucose_mmol_L)),
      HbA1c_N = sum(!is.na(HbA1c_percent)),
      .groups = "drop"
    )
)

cat("\nPP perioperative-data availability:\n")

print(
  pp %>%
    group_by(Group) %>%
    summarise(
      N = n(),
      Fasting_glucose_N = sum(!is.na(Fasting_glucose_mmol_L)),
      HbA1c_N = sum(!is.na(HbA1c_percent)),
      Operation_time_N = sum(!is.na(Operation_time_min)),
      Blood_loss_N = sum(!is.na(Blood_loss_mL)),
      Fluid_infusion_N = sum(!is.na(Fluid_infusion_mL)),
      .groups = "drop"
    )
)

############################################################
# 8. Print final tables
############################################################

cat("\n\n############################################################\n")
cat("# PANEL A. INTENTION-TO-TREAT POPULATION\n")
cat("############################################################\n")

print(
  Table1A_ITT,
  n = Inf
)

cat("\n\n############################################################\n")
cat("# PANEL B. PER-PROTOCOL POPULATION AND PERIOPERATIVE DATA\n")
cat("############################################################\n")

print(
  Table1B_PP,
  n = Inf
)

############################################################
# 9. Save results
############################################################

write.csv(
  Table1A_ITT,
  "Table1A_ITT_final.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  Table1B_PP,
  "Table1B_PP_final.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

saveRDS(
  list(
    Panel_A_ITT = Table1A_ITT,
    Panel_B_PP = Table1B_PP
  ),
  "Table1_final_results.rds"
)

############################################################
# END
############################################################
