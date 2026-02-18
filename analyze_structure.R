# ============================================================================
# analyze_structure.R
# Reads ALL PDB files inside /pdb folder
# Outputs ONE Excel file with all histidine bond lengths + bond angles
# ============================================================================

library(tidyverse)
library(openxlsx)

source("extract_histidine_tables.R")

analyze_all_pdbs <- function(pdb_dir = "pdb", output_dir = "output") {
  
  if (!dir.exists(pdb_dir)) {
    stop("Folder 'pdb/' not found.")
  }
  
  if (!dir.exists(output_dir)) {
    dir.create(output_dir)
  }
  
  pdb_files <- list.files(pdb_dir, pattern = "\\.pdb$", full.names = TRUE)
  
  if (length(pdb_files) == 0) {
    stop("No .pdb files found in /pdb folder.")
  }
  
  cat("Found", length(pdb_files), "PDB files\n\n")
  
  all_bonds <- list()
  all_angles <- list()
  
  for (file in pdb_files) {
    
    pdb_code <- basename(file)
    cat("Processing:", pdb_code, "\n")
    
    res <- extract_histidine_tables_from_file(file, pdb_code)
    
    all_bonds[[pdb_code]] <- res$bond_lengths
    all_angles[[pdb_code]] <- res$bond_angles
  }
  
  combined_bonds <- bind_rows(all_bonds)
  combined_angles <- bind_rows(all_angles)
  
  output_file <- file.path(output_dir, "All_Histidine_Data.xlsx")
  
  wb <- createWorkbook()
  
  addWorksheet(wb, "Bond_Lengths")
  writeData(wb, "Bond_Lengths", combined_bonds)
  
  addWorksheet(wb, "Bond_Angles")
  writeData(wb, "Bond_Angles", combined_angles)
  
  saveWorkbook(wb, output_file, overwrite = TRUE)
  
  cat("\nSaved combined Excel file:\n")
  cat("✓", output_file, "\n")
  
  return(list(
    bond_lengths = combined_bonds,
    bond_angles = combined_angles
  ))
}
