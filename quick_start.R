# ============================================================================
# QUICK START
# Reads ALL PDB files in /pdb folder
# Outputs ONE Excel file with everything combined
# ============================================================================

library(tidyverse)
library(openxlsx)

source("analyze_structure.R")

cat("\n=============================================\n")
cat("  PROCESSING ALL PDB FILES IN /pdb FOLDER\n")
cat("=============================================\n\n")

results <- analyze_all_pdbs("pdb")

cat("\nDone.\n")
