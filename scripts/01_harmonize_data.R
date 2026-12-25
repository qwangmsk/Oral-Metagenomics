#!/usr/bin/env Rscript
# ==============================================================================
# 01_harmonize_data.R
# Master IPD Harmonization & 18-Bridge Calibration across Studies 1, 2, and 3
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(openxlsx)
})

ws  <- "/Users/qwang/Library/CloudStorage/OneDrive-MeharryMedicalCollege/Publications/Genomics/Metagenomics4"
raw <- file.path(ws, "data_raw")
out <- file.path(ws, "data_harmonized")
tab_dir <- file.path(ws, "tables")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# Helper: Exact Novogene Matrix Reader (fixes missing trailing 'Description' hdr)
# ------------------------------------------------------------------------------
read_novogene_mat <- function(fp) {
  con <- file(fp, "r")
  hdr <- strsplit(readLines(con, n = 1), "\t", fixed = TRUE)[[1]]
  close(con)
  dt <- fread(fp, sep = "\t", header = FALSE, skip = 1, quote = "")
  if (ncol(dt) == length(hdr) + 1) {
    setnames(dt, c(hdr, "Description"))
  } else if (ncol(dt) == length(hdr)) {
    setnames(dt, hdr)
  } else {
    stop("Column mismatch in ", fp, ": hdr=", length(hdr), " data=", ncol(dt))
  }
  dt
}

read_gene_num <- function(fp) {
  lines <- readLines(fp, warn = FALSE)
  samps <- strsplit(lines[1], "\t", fixed = TRUE)[[1]][-1]
  nums  <- as.numeric(strsplit(lines[2], "\t", fixed = TRUE)[[1]][-1])
  setNames(nums, samps)
}

# ------------------------------------------------------------------------------
# 1. Build Master Clinical & Sample Metadata (269 profiles across 212 subjects)
# ------------------------------------------------------------------------------
cat("1. Building Master Participant & Sample Metadata...\n")

gn1 <- read_gene_num(file.path(raw, "study1/gene.num.txt"))
gn2 <- read_gene_num(file.path(raw, "study2/gene.num.txt"))
gn3 <- read_gene_num(file.path(raw, "study3/gene.num_fig.xls"))

# Study 1 clinical metadata (30 Untreated Periodontitis samples: P70-P248)
# Note coding in clinical-data.xlsx legend: Gender (1=Male, 2=Female); Race (1=Caucasian [CA], 2=Black [AA], 3=Hispanic [HA])
clin1_raw <- as.data.table(read_excel(file.path(raw, "study1/clinical-data.xlsx"), sheet = 1))
clin1_raw <- clin1_raw[!is.na(`SAMPLE #`)]
clin1_dt <- clin1_raw[, .(
  Sample_ID   = paste0("P", as.integer(`SAMPLE #`)),
  Subject_ID  = paste0("PT_", as.integer(`SAMPLE #`)),
  S1_Age      = suppressWarnings(as.numeric(as.character(Age))),
  S1_Sex      = fifelse(as.character(Gender) == "1", "Male",
                fifelse(as.character(Gender) == "2", "Female", NA_character_)),
  S1_Race     = fcase(as.character(Race) == "1", "CA",
                      as.character(Race) == "2", "AA",
                      as.character(Race) == "3", "HA", default = NA_character_),
  S1_BOP_pct  = suppressWarnings(as.numeric(as.character(BOP))),
  S1_PI_pct   = suppressWarnings(as.numeric(as.character(Plaque))),
  S1_Teeth    = suppressWarnings(as.numeric(as.character(`TEETH#`))),
  S1_Income   = suppressWarnings(as.numeric(as.character(Income)))
)]

# Study 1 WBI G1/G2 group (<1 vs >100 S. cristatus / P. gingivalis ratio by qPCR)
wbi1 <- as.data.table(read_excel(file.path(raw, "study1/WBI_form.xlsx"), sheet = 1))
s1_grp_dt <- wbi1[grepl("^P[0-9]+$", ...2), .(Sample_ID = ...2, S1_Group = ...5)]

# Study 2 metadata (161 Intact Periodontium samples: H*)
m2_clean <- as.data.table(read_excel(file.path(raw, "study2/meta_data_161.xlsx"), sheet = "clean"))
m2_clean[, Sample_ID := paste0("H", SampleNo)]
m2_clean[, Subject_ID := paste0("H_", SampleNo)]
m2_clean[, Sex := ifelse(Gender == 1, "Male", ifelse(Gender == 2, "Female", NA_character_))]
m2_clean[, Race_Group := fcase(Race == 1, "AA", Race == 2, "CA", Race == 3, "HA", default = NA_character_)]

# Study 3 metadata (39 paired Periodontitis patients: P* pre-SRP and M* post-SRP)
spss3 <- as.data.table(read_excel(file.path(raw, "study3/spss_clinical_7_17_2026.xlsx"), sheet = 1))
spss3 <- spss3[!is.na(SAMPLE_NUM)]
spss3[, num_str := as.character(as.integer(SAMPLE_NUM))]
spss3[, Subject_ID := paste0("PT_", num_str)]
spss3[, Sex := ifelse(GENDER == 1 | Gender == "Male", "Male",
               ifelse(GENDER == 2 | Gender == "Female", "Female", NA_character_))]
spss3[, Race_Group := fcase(Race == 1, "AA", Race == 2, "CA", Race == 3, "HA", default = NA_character_)]

num_clean <- function(x) suppressWarnings(as.numeric(as.character(x)))

# Read taxonomic tables to verify exact sample lists & Others fraction
tax_s1 <- read_novogene_mat(file.path(raw, "study1/tax_relative_s.xls"))
tax_s2 <- read_novogene_mat(file.path(raw, "study2/tax_relative_s.xls"))
tax_s3 <- read_novogene_mat(file.path(raw, "study3/tax_relative_s.xls"))

s1_ids <- setdiff(names(tax_s1), c("species", "Description"))
s2_ids <- setdiff(names(tax_s2), c("species", "Description"))
s3_ids <- setdiff(names(tax_s3), c("species", "Description"))

bridge_ids <- sort(intersect(s1_ids, s3_ids))
cat(sprintf("   Verified sample counts: Study1=%d, Study2=%d, Study3=%d | Bridge overlap=%d\n",
            length(s1_ids), length(s2_ids), length(s3_ids), length(bridge_ids)))

# Construct rows for Study 1 (30 P profiles)
meta_s1 <- data.table(
  Profile_ID = paste0("S1_", s1_ids),
  Sample_ID  = s1_ids,
  Subject_ID = paste0("PT_", sub("^P", "", s1_ids)),
  Study      = "Study1",
  Clinical_State = "P",
  State_Label = "Periodontitis (Pre-SRP)",
  Pipeline_Batch = "NR2018",
  Raw_Gene_Count = gn1[s1_ids],
  Unannotated_Species_Frac = as.numeric(tax_s1[species == "Others", ..s1_ids])
)
meta_s1 <- merge(meta_s1, s1_grp_dt, by = "Sample_ID", all.x = TRUE, sort = FALSE)
# Harmonize baseline clinical covariates across Study 3 (39 patients) and Study 1 (30 patients, 18 overlapping):
# Keep published Study 3 records authoritative for all 39 Study 3 participants so paired P/M demographics match Study 3,
# backfill any missing baseline chart entries (BOP, PI, Teeth, Income) among the 18 bridge subjects from Study 1 clinical-data.xlsx,
# and populate all 12 Study 1-unique untreated periodontitis patients directly from Study 1 clinical-data.xlsx.
spss3_base <- spss3[, .(
  Subject_ID,
  Age = num_clean(Age),
  Sex,
  Race = Race_Group,
  BOP_pct = num_clean(BASE_BOP_PERCENT),
  PI_pct  = num_clean(BASE_PLAQUE_PERCENT),
  Tooth_Count = num_clean(BASE_TotalTeeth),
  PD_sampled_mm = num_clean(`PD sample sites B mm`),
  CAL_sampled_mm = num_clean(`CAL sample sites B mm`),
  PD_le3_pct = num_clean(BASE_PD_SCORE_3N_BELOW_PERCENT),
  PD_4_5_pct = num_clean(BASE_PD_SCORE_4_5_PERCENT),
  PD_ge6_pct = num_clean(BASE_PD_SCORE_6ABOVE_PERCENT),
  Bone_loss_pct = num_clean(`Bone loss B%`)
)]
spss3_base <- merge(spss3_base, clin1_dt[, .(Subject_ID, S1_BOP_pct, S1_PI_pct, S1_Teeth, S1_Income)],
                    by = "Subject_ID", all.x = TRUE, sort = FALSE)
spss3_base[, `:=`(
  BOP_pct     = fifelse(!is.na(BOP_pct), BOP_pct, S1_BOP_pct),
  PI_pct      = fifelse(!is.na(PI_pct), PI_pct, S1_PI_pct),
  Tooth_Count = fifelse(!is.na(Tooth_Count), Tooth_Count, S1_Teeth),
  Income      = S1_Income
)]
spss3_base[, c("S1_BOP_pct", "S1_PI_pct", "S1_Teeth", "S1_Income") := NULL]

clin1_only_base <- clin1_dt[!Subject_ID %in% spss3_base$Subject_ID, .(
  Subject_ID,
  Age = S1_Age,
  Sex = S1_Sex,
  Race = S1_Race,
  BOP_pct = S1_BOP_pct,
  PI_pct  = S1_PI_pct,
  Tooth_Count = S1_Teeth,
  PD_sampled_mm = NA_real_,
  CAL_sampled_mm = NA_real_,
  PD_le3_pct = NA_real_,
  PD_4_5_pct = NA_real_,
  PD_ge6_pct = NA_real_,
  Bone_loss_pct = NA_real_,
  Income = S1_Income
)]
perio_base_all <- rbindlist(list(spss3_base, clin1_only_base), use.names = TRUE)
meta_s1 <- merge(meta_s1, perio_base_all, by = "Subject_ID", all.x = TRUE, sort = FALSE)

# Construct rows for Study 2 (161 H profiles)
meta_s2 <- data.table(
  Profile_ID = paste0("S2_", s2_ids),
  Sample_ID  = s2_ids,
  Subject_ID = paste0("H_", sub("^H", "", s2_ids)),
  Study      = "Study2",
  Clinical_State = "H",
  State_Label = "Intact Periodontium (Health/Gingivitis)",
  Pipeline_Batch = "NR2018",
  S1_Group   = NA_character_,
  Raw_Gene_Count = gn2[s2_ids],
  Unannotated_Species_Frac = as.numeric(tax_s2[species == "Others", ..s2_ids])
)
m2_sub <- m2_clean[, .(
  Sample_ID,
  Age = num_clean(Age),
  Sex,
  Race = Race_Group,
  BOP_pct = num_clean(BOP),
  PI_pct  = num_clean(Plague),
  Tooth_Count = num_clean(ToothNo),
  PD_sampled_mm = NA_real_,
  CAL_sampled_mm = 0,
  PD_le3_pct = 100,
  PD_4_5_pct = 0,
  PD_ge6_pct = 0,
  Bone_loss_pct = 0,
  Income = num_clean(Income)
)]
meta_s2 <- merge(meta_s2, m2_sub, by = "Sample_ID", all.x = TRUE, sort = FALSE)

# Construct rows for Study 3 (39 P + 39 M = 78 profiles)
s3_p_ids <- grep("^P", s3_ids, value = TRUE)
s3_m_ids <- grep("^M", s3_ids, value = TRUE)

meta_s3_p <- data.table(
  Profile_ID = paste0("S3_", s3_p_ids),
  Sample_ID  = s3_p_ids,
  Subject_ID = paste0("PT_", sub("^P", "", s3_p_ids)),
  Study      = "Study3",
  Clinical_State = "P",
  State_Label = "Periodontitis (Pre-SRP)",
  Pipeline_Batch = "MicroNR2024",
  Raw_Gene_Count = gn3[s3_p_ids],
  Unannotated_Species_Frac = as.numeric(tax_s3[species == "Others", ..s3_p_ids])
)
meta_s3_p <- merge(meta_s3_p, s1_grp_dt, by = "Sample_ID", all.x = TRUE, sort = FALSE)
meta_s3_p <- merge(meta_s3_p, spss3_base, by = "Subject_ID", all.x = TRUE, sort = FALSE)

spss3_maint <- spss3[, .(
  Subject_ID,
  Age = num_clean(Age),
  Sex,
  Race = Race_Group,
  BOP_pct = num_clean(M1_BOP_PERCENT),
  PI_pct  = num_clean(M1_PLAQUE_PERCENT),
  Tooth_Count = num_clean(`M1_Total Teeth`),
  PD_sampled_mm = num_clean(`PD sample sites M mm`),
  CAL_sampled_mm = num_clean(`CAL sample sites M mm`),
  PD_le3_pct = num_clean(M1_PD_SCORE_3N_BELOW_PERCENT),
  PD_4_5_pct = num_clean(M1_PD_SCORE_4_5_PERCENT),
  PD_ge6_pct = num_clean(M1_PD_SCORE_6ABOVE_PERCENT),
  Bone_loss_pct = NA_real_
)]
meta_s3_m <- data.table(
  Profile_ID = paste0("S3_", s3_m_ids),
  Sample_ID  = s3_m_ids,
  Subject_ID = paste0("PT_", sub("^M", "", s3_m_ids)),
  Study      = "Study3",
  Clinical_State = "M",
  State_Label = "Post-SRP Maintenance (3-4 mo)",
  Pipeline_Batch = "MicroNR2024",
  S1_Group   = NA_character_,
  Raw_Gene_Count = gn3[s3_m_ids],
  Unannotated_Species_Frac = as.numeric(tax_s3[species == "Others", ..s3_m_ids])
)
meta_s3_m <- merge(meta_s3_m, spss3_maint, by = "Subject_ID", all.x = TRUE, sort = FALSE)
meta_s3_m[, Income := NA_real_]

col_order <- c("Profile_ID", "Sample_ID", "Subject_ID", "Study", "Clinical_State", "State_Label",
               "Pipeline_Batch", "Age", "Sex", "Race", "BOP_pct", "PI_pct", "Tooth_Count",
               "PD_sampled_mm", "CAL_sampled_mm", "PD_le3_pct", "PD_4_5_pct", "PD_ge6_pct",
               "Bone_loss_pct", "Income", "S1_Group", "Raw_Gene_Count", "Unannotated_Species_Frac")

master_meta <- rbindlist(list(
  meta_s2[, ..col_order],
  meta_s1[, ..col_order],
  meta_s3_p[, ..col_order],
  meta_s3_m[, ..col_order]
))

master_meta[, Is_Bridge_Sample := (Sample_ID %in% bridge_ids) & (Clinical_State == "P")]
# Primary unique biological set (251 samples):
# Keep all 161 H (Study2), 12 non-overlapping P (Study1), 39 P (Study3, paired with M), and 39 M (Study3)
master_meta[, Primary_Unique_251 := !(Study == "Study1" & Is_Bridge_Sample)]
# Sensitivity unique set (251 samples) preferring NR2018 for the 18 bridge P samples:
master_meta[, NR2018_Pref_Unique_251 := !(Study == "Study3" & Is_Bridge_Sample)]

cat(sprintf("   Total profiles=%d | Unique subjects=%d | Primary_Unique_251=%d (H=%d, P=%d, M=%d)\n",
            nrow(master_meta), uniqueN(master_meta$Subject_ID),
            sum(master_meta$Primary_Unique_251),
            sum(master_meta$Primary_Unique_251 & master_meta$Clinical_State == "H"),
            sum(master_meta$Primary_Unique_251 & master_meta$Clinical_State == "P"),
            sum(master_meta$Primary_Unique_251 & master_meta$Clinical_State == "M")))

# ------------------------------------------------------------------------------
# 2. Taxonomic Synonym Mapping (NR2018 -> MicroNR2024 modern NCBI nomenclature)
# ------------------------------------------------------------------------------
cat("2. Harmonizing NCBI Taxonomic Nomenclature & Running 18-Bridge Calibration...\n")

extract_sp <- function(x) sub("^.*;s__", "", x)
sp1 <- extract_sp(tax_s1[species != "Others"]$species)
sp2 <- extract_sp(tax_s2[species != "Others"]$species)
sp3 <- extract_sp(tax_s3[species != "Others"]$species)
sp12 <- union(sp1, sp2)

# Find 1-to-1 NCBI genus reclassifications where old binomial is only in NR2018 and new binomial is in MicroNR2024
epithet_of <- function(x) sub("^\\[?[A-Za-z]+\\]?\\s+", "", x)
reclass_pairs <- list(
  c("Prevotella", "Segatella"),
  c("Prevotella", "Hoylesella"),
  c("Prevotella", "Xylanibacter"),
  c("Prevotella", "Leyella"),
  c("Prevotella", "Palleniella"),
  c("Bacteroides", "Phocaeicola"),
  c("Actinomyces", "Schaalia"),
  c("Actinomyces", "Pauljensenia"),
  c("Actinomyces", "Boudabousia"),
  c("Actinomyces", "Winkia"),
  c("Lactobacillus", "Fructilactobacillus"),
  c("Lactobacillus", "Limosilactobacillus"),
  c("Lactobacillus", "Lacticaseibacillus"),
  c("Lactobacillus", "Ligilactobacillus"),
  c("Lactobacillus", "Lactiplantibacillus"),
  c("Lactobacillus", "Levilactobacillus"),
  c("Lactobacillus", "Latilactobacillus"),
  c("Lactobacillus", "Lentilactobacillus"),
  c("Propionibacterium", "Cutibacterium"),
  c("Propionibacterium", "Pseudopropionibacterium"),
  c("Propionibacterium", "Arachnia"),
  c("Atopobium", "Lancefieldella"),
  c("Eubacterium", "[Eubacterium]")
)

syn_list <- list()
s12_only <- setdiff(sp12, sp3)
s3_only  <- setdiff(sp3, sp12)

for (pr in reclass_pairs) {
  old_g <- pr[1]; new_g <- pr[2]
  cand_old <- s12_only[startsWith(s12_only, paste0(old_g, " "))]
  cand_new <- s3_only[startsWith(s3_only, paste0(new_g, " "))]
  for (o in cand_old) {
    ep <- epithet_of(o)
    if (!grepl("^(sp\\.|bacterium)", ep)) {
      target <- paste0(new_g, " ", ep)
      if (target %in% cand_new) {
        syn_list[[o]] <- data.table(Old_NR2018_Name = o, Harmonized_NCBI2024_Name = target, Rule = paste0(old_g, " -> ", new_g))
      }
    }
  }
}
syn_dt <- rbindlist(syn_list)
cat(sprintf("   Identified %d exact 1-to-1 NCBI nomenclature reclassifications (e.g., %s)\n",
            nrow(syn_dt), paste(head(paste0(syn_dt$Old_NR2018_Name, "->", syn_dt$Harmonized_NCBI2024_Name), 4), collapse="; ")))
fwrite(syn_dt, file.path(out, "ncbi_species_synonyms.tsv"), sep = "\t")

map_sp_names <- function(nms, syn_dt) {
  idx <- match(nms, syn_dt$Old_NR2018_Name)
  ifelse(!is.na(idx), syn_dt$Harmonized_NCBI2024_Name[idx], nms)
}

build_species_mat <- function(dt, prefix, syn_dt) {
  d <- dt[species != "Others"]
  samps <- setdiff(names(d), c("species", "Description"))
  sp_nm <- map_sp_names(extract_sp(d$species), syn_dt)
  mat <- as.matrix(d[, ..samps])
  colnames(mat) <- paste0(prefix, "_", samps)
  rownames(mat) <- sp_nm
  if (any(duplicated(rownames(mat)))) {
    mat <- rowsum(mat, rownames(mat))
  }
  # Also store lineage description
  lin_dt <- unique(data.table(Species = sp_nm, Lineage = d$Description), by = "Species")
  list(mat = mat, lineage = lin_dt)
}

b1 <- build_species_mat(tax_s1, "S1", syn_dt)
b2 <- build_species_mat(tax_s2, "S2", syn_dt)
b3 <- build_species_mat(tax_s3, "S3", syn_dt)

# Merge full union matrix (TSS over all classified species)
all_sp <- sort(Reduce(union, list(rownames(b1$mat), rownames(b2$mat), rownames(b3$mat))))
fill_mat <- function(m, rows) {
  out_m <- matrix(0, nrow = length(rows), ncol = ncol(m), dimnames = list(rows, colnames(m)))
  out_m[rownames(m), ] <- m
  sweep(out_m, 2, colSums(out_m), "/")
}
sp_union_tss <- cbind(
  fill_mat(b2$mat, all_sp),
  fill_mat(b1$mat, all_sp),
  fill_mat(b3$mat, all_sp)
)[, master_meta$Profile_ID]

# Shared cross-database species core (species present in BOTH NR2018 [S1 U S2] and MicroNR2024 [S3])
nr2018_sp <- union(rownames(b1$mat), rownames(b2$mat))
shared_sp <- sort(intersect(nr2018_sp, rownames(b3$mat)))
cat(sprintf("   Total union harmonized species=%d | Shared cross-DB species=%d\n",
            length(all_sp), length(shared_sp)))

# ------------------------------------------------------------------------------
# Generic Bridge-Anchored CLR + Softmax Calibration Function
# ------------------------------------------------------------------------------
bridge_calibrate <- function(raw_mat, meta_dt, pseudocount = 1e-6) {
  # TSS normalize over the shared feature set
  tss_mat <- sweep(raw_mat, 2, colSums(raw_mat), "/")
  log_mat <- log(tss_mat + pseudocount)
  clr_mat <- sweep(log_mat, 2, colMeans(log_mat), "-")
  
  # Exact 18 bridge pairs: S1_P* (NR2018) vs S3_P* (MicroNR2024)
  br_s1 <- paste0("S1_", bridge_ids)
  br_s3 <- paste0("S3_", bridge_ids)
  
  # Feature-wise paired mean offset (MicroNR2024 - NR2018) on the 18 identical samples
  delta_clr <- rowMeans(clr_mat[, br_s3, drop = FALSE] - clr_mat[, br_s1, drop = FALSE])
  
  # Subtract delta_clr ONLY from MicroNR2024 profiles (re-centering CLR so row sum = 0 per sample)
  clr_cal <- clr_mat
  is_m24  <- which(meta_dt$Pipeline_Batch == "MicroNR2024")
  clr_cal[, is_m24] <- sweep(clr_cal[, is_m24, drop = FALSE], 1, delta_clr, "-")
  clr_cal[, is_m24] <- sweep(clr_cal[, is_m24, drop = FALSE], 2, colMeans(clr_cal[, is_m24, drop = FALSE]), "-")
  
  # Softmax back to compositional simplex (strictly >0 and colSums == 1)
  exp_mat <- exp(clr_cal)
  tss_cal <- sweep(exp_mat, 2, colSums(exp_mat), "/")
  
  # Out-of-sample Leave-One-Out Cross-Validation (LOOCV) across the 18 bridge pairs:
  # For each bridge specimen b = 1..18, estimate offsets from the remaining 17 pairs and evaluate on held-out b
  tss_s3_loocv <- matrix(0, nrow = nrow(clr_mat), ncol = length(br_s3), dimnames = list(rownames(clr_mat), br_s3))
  clr_s3_loocv <- matrix(0, nrow = nrow(clr_mat), ncol = length(br_s3), dimnames = list(rownames(clr_mat), br_s3))
  for (b in seq_along(br_s3)) {
    delta_loo <- rowMeans(clr_mat[, br_s3[-b], drop = FALSE] - clr_mat[, br_s1[-b], drop = FALSE])
    cb_loo    <- clr_mat[, br_s3[b]] - delta_loo
    cb_loo    <- cb_loo - mean(cb_loo)
    clr_s3_loocv[, b] <- cb_loo
    eb_loo    <- exp(cb_loo - max(cb_loo))
    tss_s3_loocv[, b] <- eb_loo / sum(eb_loo)
  }

  # Compute bridge diagnostics before, in-sample after, and out-of-sample LOOCV after calibration
  bc_dist_pair <- function(m, c1, c2) {
    sapply(seq_along(c1), function(i) 0.5 * sum(abs(m[, c1[i]] - m[, c2[i]])))
  }
  ait_dist_pair <- function(cm, c1, c2) {
    sapply(seq_along(c1), function(i) sqrt(sum((cm[, c1[i]] - cm[, c2[i]])^2)))
  }
  bc_vec_before <- bc_dist_pair(tss_mat, br_s1, br_s3)
  bc_vec_after  <- bc_dist_pair(tss_cal, br_s1, br_s3)
  bc_vec_loocv  <- sapply(seq_along(br_s1), function(i) 0.5 * sum(abs(tss_cal[, br_s1[i]] - tss_s3_loocv[, i])))
  ait_vec_before <- ait_dist_pair(clr_mat, br_s1, br_s3)
  ait_vec_after  <- ait_dist_pair(clr_cal, br_s1, br_s3)
  ait_vec_loocv  <- sapply(seq_along(br_s1), function(i) sqrt(sum((clr_cal[, br_s1[i]] - clr_s3_loocv[, i])^2)))

  diag_stats <- list(
    bc_self_before  = median(bc_vec_before),
    bc_self_after   = median(bc_vec_after),
    bc_self_loocv   = median(bc_vec_loocv),
    ait_self_before = median(ait_vec_before),
    ait_self_after  = median(ait_vec_after),
    ait_self_loocv  = median(ait_vec_loocv),
    per_bridge = data.table(
      Sample_ID = bridge_ids,
      BC_Before = round(bc_vec_before, 4),
      BC_InSample_Cal = round(bc_vec_after, 4),
      BC_LOOCV_Cal = round(bc_vec_loocv, 4),
      Aitchison_Before = round(ait_vec_before, 2),
      Aitchison_InSample_Cal = round(ait_vec_after, 2),
      Aitchison_LOOCV_Cal = round(ait_vec_loocv, 2)
    ),
    delta_clr       = delta_clr
  )
  list(tss_unadj = tss_mat, clr_unadj = clr_mat, tss_cal = tss_cal, clr_cal = clr_cal, diag = diag_stats)
}

sp_shared_raw <- cbind(
  b2$mat[match(shared_sp, rownames(b2$mat)), , drop = FALSE],
  b1$mat[match(shared_sp, rownames(b1$mat)), , drop = FALSE],
  b3$mat[match(shared_sp, rownames(b3$mat)), , drop = FALSE]
)
sp_shared_raw[is.na(sp_shared_raw)] <- 0
rownames(sp_shared_raw) <- shared_sp
sp_shared_raw <- sp_shared_raw[, master_meta$Profile_ID]

sp_cal <- bridge_calibrate(sp_shared_raw, master_meta, pseudocount = 1e-6)
cat(sprintf("   18-Bridge Species Calibration: Median paired Bray-Curtis %.3f -> %.3f (in-sample) / %.3f (LOOCV) | Aitchison %.2f -> %.2f (in-sample) / %.2f (LOOCV)\n",
            sp_cal$diag$bc_self_before, sp_cal$diag$bc_self_after, sp_cal$diag$bc_self_loocv,
            sp_cal$diag$ait_self_before, sp_cal$diag$ait_self_after, sp_cal$diag$ait_self_loocv))

# Compute S. cristatus / P. gingivalis ratio & diversity metrics on harmonized matrices and attach to master_meta!
pg_cal <- sp_cal$tss_cal["Porphyromonas gingivalis", ]
sc_cal <- sp_cal$tss_cal["Streptococcus cristatus", ]
pg_raw <- sp_cal$tss_unadj["Porphyromonas gingivalis", ]
sc_raw <- sp_cal$tss_unadj["Streptococcus cristatus", ]

master_meta[, Pg_RelAbund_Cal := pg_cal[Profile_ID]]
master_meta[, Sc_RelAbund_Cal := sc_cal[Profile_ID]]
master_meta[, Log2_Sc_Pg_Ratio_Cal := log2((sc_cal[Profile_ID] + 1e-6) / (pg_cal[Profile_ID] + 1e-6))]
master_meta[, Log2_Sc_Pg_Ratio_Raw := log2((sc_raw[Profile_ID] + 1e-6) / (pg_raw[Profile_ID] + 1e-6))]

# Alpha diversity metrics on shared species:
# Per Section 4.4, species richness is defined as the number of species with nonzero abundance (> 0)
# among the 7,795 shared species BEFORE pseudocount addition and CLR/softmax calibration, with
# MicroNR 2024.03 raw nonzero counts aligned to the MicroNR 2018 scale via the 18-bridge log10 offset.
calc_alpha <- function(mat) {
  shannon <- apply(mat, 2, function(p) {
    p <- p[p > 0]; p <- p / sum(p)
    -sum(p * log(p))
  })
  simpson <- apply(mat, 2, function(p) {
    p <- p[p > 0]; p <- p / sum(p)
    1 - sum(p^2)
  })
  data.table(Shannon = shannon, Simpson = simpson)
}

alpha_cal <- calc_alpha(sp_cal$tss_cal)
alpha_raw <- calc_alpha(sp_cal$tss_unadj)
rich_raw_nz <- colSums(sp_cal$tss_unadj > 0)
delta_rich  <- mean(log10(rich_raw_nz[paste0("S3_", bridge_ids)]) - log10(rich_raw_nz[paste0("S1_", bridge_ids)]))
master_meta[, `:=`(
  Species_Richness_Raw = rich_raw_nz[Profile_ID],
  Species_Richness_Cal = ifelse(Pipeline_Batch == "MicroNR2024",
                                10^(log10(rich_raw_nz[Profile_ID]) - delta_rich),
                                rich_raw_nz[Profile_ID]),
  Shannon_Species_Cal  = alpha_cal$Shannon,
  Simpson_Species_Cal  = alpha_cal$Simpson,
  Shannon_Species_Raw  = alpha_raw$Shannon,
  Simpson_Species_Raw  = alpha_raw$Simpson
)]

# Bridge-calibrated log10 Gene Richness
log_gn <- log10(master_meta$Raw_Gene_Count)
names(log_gn) <- master_meta$Profile_ID
delta_gn <- mean(log_gn[paste0("S3_", bridge_ids)] - log_gn[paste0("S1_", bridge_ids)])
master_meta[, Gene_Count_Cal := ifelse(Pipeline_Batch == "MicroNR2024",
                                       10^(log10(Raw_Gene_Count) - delta_gn),
                                       Raw_Gene_Count)]

# ------------------------------------------------------------------------------
# 3. Harmonize Genus, Phylum, CAZy, KEGG, and eggNOG Matrices
# ------------------------------------------------------------------------------
cat("3. Harmonizing Genus, Phylum, CAZy, KEGG, and eggNOG Matrices...\n")

harmonize_generic <- function(fn, clean_fn = identity, pseudocount = 1e-6) {
  d1 <- read_novogene_mat(file.path(raw, "study1", fn))
  d2 <- read_novogene_mat(file.path(raw, "study2", fn))
  d3 <- read_novogene_mat(file.path(raw, "study3", fn))
  id_col <- names(d1)[1]
  
  prep <- function(d, pref) {
    d <- d[get(id_col) != "Others"]
    samps <- setdiff(names(d), c(id_col, "Description"))
    rn <- clean_fn(d[[1]])
    m <- as.matrix(d[, ..samps])
    colnames(m) <- paste0(pref, "_", samps)
    rownames(m) <- rn
    if (any(duplicated(rn))) m <- rowsum(m, rn)
    m
  }
  m1 <- prep(d1, "S1"); m2 <- prep(d2, "S2"); m3 <- prep(d3, "S3")
  shared <- sort(intersect(union(rownames(m1), rownames(m2)), rownames(m3)))
  comb <- cbind(
    m2[match(shared, rownames(m2)), , drop = FALSE],
    m1[match(shared, rownames(m1)), , drop = FALSE],
    m3[match(shared, rownames(m3)), , drop = FALSE]
  )
  comb[is.na(comb)] <- 0
  rownames(comb) <- shared
  comb <- comb[, master_meta$Profile_ID, drop = FALSE]
  bridge_calibrate(comb, master_meta, pseudocount = pseudocount)
}

genus_cal  <- harmonize_generic("tax_relative_g.xls", function(x) sub("^.*;g__", "", x), 1e-6)
phylum_cal <- harmonize_generic("tax_relative_p.xls", function(x) sub("^.*;p__", "", x), 1e-6)
cazy_l1    <- harmonize_generic("cazy_relative_level1.xls", identity, 1e-6)
cazy_l2    <- harmonize_generic("cazy_relative_level2.xls", identity, 1e-6)
cazy_ec    <- harmonize_generic("cazy_relative_ec.xls", identity, 1e-6)
kegg_l1    <- harmonize_generic("kegg_relative_level1.xls", identity, 1e-6)
kegg_l2    <- harmonize_generic("kegg_relative_level2.xls", identity, 1e-6)
kegg_l3    <- harmonize_generic("kegg_relative_level3.xls", identity, 1e-6)
eggnog_l1  <- harmonize_generic("eggnog_relative_level1.xls", identity, 1e-6)

cat(sprintf("   Harmonized feature counts: Genus=%d, Phylum=%d, CAZy_L2=%d, CAZy_EC=%d, KEGG_L2=%d, KEGG_L3=%d, eggNOG_L1=%d\n",
            nrow(genus_cal$tss_cal), nrow(phylum_cal$tss_cal),
            nrow(cazy_l2$tss_cal), nrow(cazy_ec$tss_cal),
            nrow(kegg_l2$tss_cal), nrow(kegg_l3$tss_cal), nrow(eggnog_l1$tss_cal)))

# Also harmonize CARD Resistance Genes across Study 1 (30 P) and Study 2 (161 H) [both NR2018!]
card1 <- read_novogene_mat(file.path(raw, "study1/card_relative_aro.xls"))
card2 <- read_novogene_mat(file.path(raw, "study2/card_relative_aro.xls"))
c_id1 <- names(card1)[1]; c_id2 <- names(card2)[1]
c1_s <- setdiff(names(card1), c(c_id1, "ARO_Name", "Description"))
c2_s <- setdiff(names(card2), c(c_id2, "ARO_Name", "Description"))
# Use ARO_Name if present, else first col
nm1 <- if ("ARO_Name" %in% names(card1)) card1$ARO_Name else card1[[1]]
nm2 <- if ("ARO_Name" %in% names(card2)) card2$ARO_Name else card2[[1]]
keep1 <- nm1 != "Others"; keep2 <- nm2 != "Others"
cm1 <- rowsum(as.matrix(card1[keep1, ..c1_s]), nm1[keep1]); colnames(cm1) <- paste0("S1_", colnames(cm1))
cm2 <- rowsum(as.matrix(card2[keep2, ..c2_s]), nm2[keep2]); colnames(cm2) <- paste0("S2_", colnames(cm2))
all_aro <- sort(union(rownames(cm1), rownames(cm2)))
card_mat <- matrix(0, nrow = length(all_aro), ncol = ncol(cm1) + ncol(cm2),
                   dimnames = list(all_aro, c(colnames(cm2), colnames(cm1))))
card_mat[rownames(cm2), colnames(cm2)] <- cm2
card_mat[rownames(cm1), colnames(cm1)] <- cm1

# Save all harmonized objects
lineage_all <- unique(rbindlist(list(b3$lineage, b2$lineage, b1$lineage)), by = "Species")

tmp_rds <- tempfile(fileext = ".rds")
saveRDS(list(
  meta = master_meta,
  bridge_ids = bridge_ids,
  synonyms = syn_dt,
  lineage = lineage_all,
  species_union_tss = sp_union_tss,
  species = sp_cal,
  genus   = genus_cal,
  phylum  = phylum_cal,
  cazy_l1 = cazy_l1,
  cazy_l2 = cazy_l2,
  cazy_ec = cazy_ec,
  kegg_l1 = kegg_l1,
  kegg_l2 = kegg_l2,
  kegg_l3 = kegg_l3,
  eggnog_l1 = eggnog_l1,
  card_nr2018 = card_mat
), tmp_rds)
dst_rds <- file.path(out, "harmonized_meta_analysis_data.rds")
if (file.exists(dst_rds)) unlink(dst_rds)
file.copy(tmp_rds, dst_rds, overwrite = TRUE)

tmp_tsv <- tempfile(fileext = ".tsv")
fwrite(master_meta, tmp_tsv, sep = "\t")
dst_tsv <- file.path(out, "master_metadata.tsv")
if (file.exists(dst_tsv)) unlink(dst_tsv)
file.copy(tmp_tsv, dst_tsv, overwrite = TRUE)

tmp_xlsx <- tempfile(fileext = ".xlsx")
write.xlsx(master_meta, tmp_xlsx, overwrite = TRUE)
dst_xlsx <- file.path(tab_dir, "Table_S1_Master_Cohort_Metadata.xlsx")
if (file.exists(dst_xlsx)) unlink(dst_xlsx)
file.copy(tmp_xlsx, dst_xlsx, overwrite = TRUE)
cat("Saved harmonized_meta_analysis_data.rds and Table_S1_Master_Cohort_Metadata.xlsx successfully!\n")

