# =========================
# extract_histidine_tables.R
# =========================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

# -------------------------
# Basic geometry helpers
# -------------------------

.dist <- function(a, b) {
  sqrt(sum((a - b)^2))
}

.angle_deg <- function(a, b, c) {
  # Angle ABC, in degrees, where b is the vertex.
  ba <- a - b
  bc <- c - b
  denom <- sqrt(sum(ba^2)) * sqrt(sum(bc^2))
  if (denom == 0) return(NA_real_)
  cosang <- sum(ba * bc) / denom
  cosang <- max(-1, min(1, cosang))
  acos(cosang) * 180 / pi
}

.is_histidine <- function(resname) {
  # Common histidine residue names
  resname %in% c("HIS", "HID", "HIE", "HIP", "HSD", "HSE", "HSP")
}

# -------------------------
# PDB reader (fixed-width)
# Keeps altLocs instead of collapsing them
# -------------------------

read_pdb_atoms_simple <- function(pdb_file) {
  
  lines <- readLines(pdb_file, warn = FALSE)
  
  # Use first MODEL only if multiple models exist
  endmdl_idx <- which(startsWith(lines, "ENDMDL"))
  if (length(endmdl_idx) > 0) {
    lines <- lines[seq_len(endmdl_idx[1])]
  }
  
  keep <- startsWith(lines, "ATOM  ") | startsWith(lines, "HETATM")
  lines <- lines[keep]
  
  if (length(lines) == 0) {
    stop("No ATOM/HETATM records found in file: ", pdb_file)
  }
  
  ssub <- function(x, a, b) {
    x <- ifelse(nchar(x) < a, "", x)
    substring(x, a, b)
  }
  
  df <- tibble(
    atom    = trimws(ssub(lines, 13, 16)),
    altloc  = trimws(ssub(lines, 17, 17)),  # altLoc column
    resname = trimws(ssub(lines, 18, 20)),
    chain   = trimws(ssub(lines, 22, 22)),
    resno   = suppressWarnings(as.integer(trimws(ssub(lines, 23, 26)))),
    icode   = trimws(ssub(lines, 27, 27)),
    x       = suppressWarnings(as.numeric(trimws(ssub(lines, 31, 38)))),
    y       = suppressWarnings(as.numeric(trimws(ssub(lines, 39, 46)))),
    z       = suppressWarnings(as.numeric(trimws(ssub(lines, 47, 54))))
  ) %>%
    filter(!is.na(resno), !is.na(x), !is.na(y), !is.na(z)) %>%
    mutate(
      altloc = ifelse(is.na(altloc), "", altloc),
      icode  = ifelse(is.na(icode), "", icode),
      chain  = ifelse(is.na(chain) | chain == "", " ", chain),
      alt_rank = case_when(
        altloc == ""  ~ 0,   # blank is best
        altloc == "A" ~ 1,   # A is next-best
        TRUE          ~ 2
      )
    )
  
  # IMPORTANT:
  # We do NOT collapse altLocs here.
  # That is the whole point of the fix: allow multiple conformers.
  df
}

# -------------------------
# altLoc-aware coordinate getter
# -------------------------

.get_coord_alt <- function(atoms, chain_id, resno_val, atom_name, icode_val = "", altloc_val = "") {
  
  hit <- atoms %>%
    filter(.data$chain == chain_id,
           .data$resno == resno_val,
           .data$icode == icode_val,
           .data$atom == atom_name)
  
  if (nrow(hit) == 0) return(NULL)
  
  # If altloc_val == "", prefer blank, then A, then others
  if (altloc_val == "") {
    hit <- hit %>% arrange(.data$alt_rank)
    return(c(hit$x[1], hit$y[1], hit$z[1]))
  }
  
  # Otherwise, require the requested altloc for that atom
  hit2 <- hit %>% filter(.data$altloc == altloc_val)
  if (nrow(hit2) == 0) return(NULL)
  
  c(hit2$x[1], hit2$y[1], hit2$z[1])
}

# -------------------------
# Main extractor for one PDB file
# Returns both bond lengths and bond angles tables
# -------------------------

extract_histidine_tables_from_file <- function(pdb_file, pdb_code = basename(pdb_file)) {
  
  atoms <- read_pdb_atoms_simple(pdb_file)
  
  his_res <- atoms %>%
    filter(.is_histidine(.data$resname)) %>%
    distinct(chain, resno, icode) %>%
    arrange(chain, resno, icode)
  
  sidechain_atoms <- c("CB", "CG", "ND1", "CD2", "CE1", "NE2")
  
  # ---------------- Bond Lengths ----------------
  
  bond_rows <- lapply(seq_len(nrow(his_res)), function(k) {
    
    chain_id <- his_res$chain[k]
    r <- his_res$resno[k]
    ic <- his_res$icode[k]
    
    # Determine which altLoc conformers exist for sidechain atoms in this residue
    alts_present <- atoms %>%
      filter(.data$chain == chain_id,
             .data$resno == r,
             .data$icode == ic,
             .data$atom %in% sidechain_atoms,
             .data$altloc != "") %>%
      distinct(.data$altloc) %>%
      pull(.data$altloc)
    
    conformers <- if (length(alts_present) == 0) "" else sort(unique(alts_present))
    
    out <- lapply(conformers, function(alt) {
      
      # Backbone: use best available (blank preferred), altloc_val = ""
      N  <- .get_coord_alt(atoms, chain_id, r,     "N",  ic, "")
      CA <- .get_coord_alt(atoms, chain_id, r,     "CA", ic, "")
      C  <- .get_coord_alt(atoms, chain_id, r,     "C",  ic, "")
      Nn <- .get_coord_alt(atoms, chain_id, r + 1, "N",  "", "")
      
      # Sidechain: enforce a specific altLoc if present
      CB  <- .get_coord_alt(atoms, chain_id, r, "CB",  ic, alt)
      CG  <- .get_coord_alt(atoms, chain_id, r, "CG",  ic, alt)
      CD2 <- .get_coord_alt(atoms, chain_id, r, "CD2", ic, alt)
      NE2 <- .get_coord_alt(atoms, chain_id, r, "NE2", ic, alt)
      CE1 <- .get_coord_alt(atoms, chain_id, r, "CE1", ic, alt)
      ND1 <- .get_coord_alt(atoms, chain_id, r, "ND1", ic, alt)
      
      # Require all atoms
      if (any(sapply(list(N, CA, C, Nn, CB, CG, CD2, NE2, CE1, ND1), is.null))) {
        return(NULL)
      }
      
      chain_label <- if (alt == "") chain_id else paste0(chain_id, " (alt ", alt, ")")
      
      tibble(
        `pdb code` = pdb_code,
        chain = chain_label,
        `residue number` = r,
        `NH-CA`   = round(.dist(N, CA), 3),
        `CA-CO`   = round(.dist(CA, C), 3),
        `CO-NH`   = round(.dist(C, Nn), 3),
        `CA-CB`   = round(.dist(CA, CB), 3),
        `CB-CG`   = round(.dist(CB, CG), 3),
        `CG-CD2`  = round(.dist(CG, CD2), 3),
        `CD2-NE2` = round(.dist(CD2, NE2), 3),
        `NE2-CE1` = round(.dist(NE2, CE1), 3),
        `CE1-ND1` = round(.dist(CE1, ND1), 3),
        `ND1-CG`  = round(.dist(ND1, CG), 3)
      )
    })
    
    bind_rows(out)
  })
  
  bond_lengths <- bind_rows(bond_rows)
  
  # ---------------- Bond Angles ----------------
  
  angle_rows <- lapply(seq_len(nrow(his_res)), function(k) {
    
    chain_id <- his_res$chain[k]
    r <- his_res$resno[k]
    ic <- his_res$icode[k]
    
    alts_present <- atoms %>%
      filter(.data$chain == chain_id,
             .data$resno == r,
             .data$icode == ic,
             .data$atom %in% sidechain_atoms,
             .data$altloc != "") %>%
      distinct(.data$altloc) %>%
      pull(.data$altloc)
    
    conformers <- if (length(alts_present) == 0) "" else sort(unique(alts_present))
    
    out <- lapply(conformers, function(alt) {
      
      # Backbone: best available
      Cp <- .get_coord_alt(atoms, chain_id, r - 1, "C",  "", "")
      N  <- .get_coord_alt(atoms, chain_id, r,     "N",  ic, "")
      CA <- .get_coord_alt(atoms, chain_id, r,     "CA", ic, "")
      C  <- .get_coord_alt(atoms, chain_id, r,     "C",  ic, "")
      Nn <- .get_coord_alt(atoms, chain_id, r + 1, "N",  "", "")
      
      # Sidechain: specific altLoc if present
      CB  <- .get_coord_alt(atoms, chain_id, r, "CB",  ic, alt)
      CG  <- .get_coord_alt(atoms, chain_id, r, "CG",  ic, alt)
      CD2 <- .get_coord_alt(atoms, chain_id, r, "CD2", ic, alt)
      NE2 <- .get_coord_alt(atoms, chain_id, r, "NE2", ic, alt)
      CE1 <- .get_coord_alt(atoms, chain_id, r, "CE1", ic, alt)
      ND1 <- .get_coord_alt(atoms, chain_id, r, "ND1", ic, alt)
      
      if (any(sapply(list(Cp, N, CA, C, Nn, CB, CG, CD2, NE2, CE1, ND1), is.null))) {
        return(NULL)
      }
      
      chain_label <- if (alt == "") chain_id else paste0(chain_id, " (alt ", alt, ")")
      
      tibble(
        `pdb code` = pdb_code,
        chain = chain_label,
        `residue number` = r,
        `CO-NH-CA`    = round(.angle_deg(Cp, N, CA), 2),
        `NH-CA-CO`    = round(.angle_deg(N, CA, C), 2),
        `NH-CA-CB`    = round(.angle_deg(N, CA, CB), 2),
        `CA-CO-NH`    = round(.angle_deg(CA, C, Nn), 2),
        `CA-CB-CG`    = round(.angle_deg(CA, CB, CG), 2),
        `CB-CG-CD2`   = round(.angle_deg(CB, CG, CD2), 2),
        `CG-CD2-NE2`  = round(.angle_deg(CG, CD2, NE2), 2),
        `CD2-NE2-CE1` = round(.angle_deg(CD2, NE2, CE1), 2),
        `NE2-CE1-ND1` = round(.angle_deg(NE2, CE1, ND1), 2),
        `CE1-ND1-CG`  = round(.angle_deg(CE1, ND1, CG), 2),
        `ND1-CG-CB`   = round(.angle_deg(ND1, CG, CB), 2)
      )
    })
    
    bind_rows(out)
  })
  
  bond_angles <- bind_rows(angle_rows)
  
  list(
    bond_lengths = bond_lengths,
    bond_angles  = bond_angles
  )
}
