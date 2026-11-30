# Replication: Exley & Kessler (2022), "The Gender Gap in Self-Promotion"

Problem Set 3, Empirical Methods

## Folder structure
- replication-code.R: produces all tables and figures in the report
- data/: the data used (see "Data source" below)
- output/tables/: tables (.csv, .tex, .docx, .xlsx)
- output/figures/: figures (.pdf, .png)

## How to run
1. Set the working directory in R to this repository folder.
2. Install the packages once:
   install.packages(c("haven", "dplyr", "tidyr", "ggplot2", "sandwich", "lmtest",
                      "survival", "patchwork", "officer", "flextable", "openxlsx"))
3. Run replication-code.R. The output/ folder is created automatically.

## Data source
Exley, Christine L., and Judd B. Kessler. 2022. "Replication Data for: 'The Gender Gap in Self-Promotion.'" Harvard Dataverse. https://doi.org/10.7910/DVN/YSWKHY

This repository contains only our own code. The authors' code is not included.
