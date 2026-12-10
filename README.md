# Statistical Analysis Code, Data, and Results

This repository contains the code, data, and results for a randomized trial comparing an esketamine-based opioid-free anesthetic–analgesic regimen with an opioid-based regimen in older adults with type 2 diabetes undergoing total hip arthroplasty.

## Repository contents

- **Code:** scripts for statistical analyses and result generation.
- **Data:** study data used in the analyses.
- **Results:** statistical outputs and tables supporting the manuscript.

## Statistical analyses

The primary outcome is the Montreal Cognitive Assessment (MoCA) score at 24 hours after surgery. Other outcomes include MoCA at 48 hours, pain scores, GDS-15 scores, and serum biomarkers.

The statistical methods described in the manuscript include baseline-adjusted mixed models for repeated measures (MMRM), per-protocol analyses, and multiple-imputation sensitivity analyses.

## Reproducing the analyses

Analyses were implemented in R. The main packages described in the manuscript are `mmrm`, `emmeans`, and `mice`.

1. Download or clone this repository.
2. Install the packages required by the analysis scripts.
3. Update local file paths where needed and run the relevant scripts.

Please refer to the manuscript for the study design, outcome definitions, analysis populations, and interpretation of the results.
