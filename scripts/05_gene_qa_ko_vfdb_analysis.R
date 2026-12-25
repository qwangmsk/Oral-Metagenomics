#!/usr/bin/env Rscript
# ==============================================================================
# 05_gene_qa_ko_vfdb_analysis.R
# Complete Sequencing & Assembly QA, Host-DNA & Read-GC Dynamics, Gene Catalog,
# Phylum/Genus Mixed Models, Individual KEGG KO Ortholog Meta-Analysis,
# Study 3 Paired VFDB Remodeling, Figure 7, and Master Supplementary Tables (S1 & S4)
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
  library(limma)
  library(nlme)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

ws      <- "/Users/qwang/Library/CloudStorage/OneDrive-MeharryMedicalCollege/Publications/Genomics/Metagenomics4"
raw_d   <- file.path(ws, "data_raw")
qa_d    <- file.path(raw_d, "qa_stats")
harm_d  <- file.path(ws, "data_harmonized")
fig_dir <- file.path(ws, "figures")
tab_dir <- file.path(ws, "tables")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

cat("1. Loading harmonized R objects...\n")
dat  <- readRDS(file.path(harm_d, "harmonized_meta_analysis_data.rds"))
eco  <- readRDS(file.path(harm_d, "ecological_and_species_results.rds"))
func <- readRDS(file.path(harm_d, "functional_and_ml_results.rds"))

meta_all   <- copy(eco$meta_all)
bridge_ids <- dat$bridge_ids

num_clean <- function(x) as.numeric(gsub(",", "", trimws(as.character(x))))

# ==============================================================================
# 2. Parse Per-Sample Sequencing QA, Non-Host Ratio, Assembly QA & SRA Accessions
# ==============================================================================
cat("2. Parsing sequencing QA, host-DNA fraction, assembly QA & SRA accessions...\n")

# --- Clean sequencing stats (colClasses="character" prevents comma-decimal misparsing) ---
cl1 <- fread(file.path(qa_d, "study1/clean_statistic.xls"), colClasses = "character")
setnames(cl1, 1, "Sample_ID")
qa_cl1 <- cl1[, .(
  Profile_ID     = paste0("S1_", Sample_ID),
  Insert_Size_bp = num_clean(`InsertSize(bp)`),
  Raw_Data_Gbp   = num_clean(RawData) / 1000,
  Clean_Data_Gbp = num_clean(CleanData) / 1000,
  Clean_Q20_pct  = num_clean(Clean_Q20),
  Clean_Q30_pct  = num_clean(Clean_Q30),
  Clean_GC_pct   = num_clean(`Clean_GC(%)`),
  Effective_pct  = num_clean(`Effective(%)`),
  NonHost_Data_Gbp = NA_real_,
  NonHost_Source   = "Cohort summary (21.56% microbial)"
)]

cl2 <- fread(file.path(qa_d, "study2/clean_statistic.xls"), colClasses = "character")
setnames(cl2, 1, "Sample_ID")
# Extract per-sample compressed FASTQ non-host vs clean byte ratio from checkSize.xls
cs2 <- fread(file.path(qa_d, "study2/checkSize.xls"), header = FALSE, col.names = c("Bytes", "Path"))
cs2[, Bytes := as.numeric(Bytes)]
cs2_clean <- cs2[grepl("^\\./01\\.CleanData/", Path)]
cs2_clean[, Sample_ID := sub("^\\./01\\.CleanData/([^/]+)/.*$", "\\1", Path)]
cs2_clean[, Is_NoHost := grepl("\\.nohost\\.fq[12]\\.gz$", Path)]
cs2_clean[, Is_CleanTotal := grepl("_350\\.fq[12]\\.gz$", Path)]
cs2_sum <- cs2_clean[, .(
  NoHost_Bytes = sum(Bytes[Is_NoHost], na.rm = TRUE),
  Clean_Bytes  = sum(Bytes[Is_CleanTotal], na.rm = TRUE)
), by = Sample_ID]
cs2_sum[, NonHost_Frac_Est := ifelse(Clean_Bytes > 0 & NoHost_Bytes > 0, NoHost_Bytes / Clean_Bytes, NA_real_)]

qa_cl2 <- merge(cl2, cs2_sum[, .(Sample_ID, NonHost_Frac_Est)], by = "Sample_ID", all.x = TRUE, sort = FALSE)
qa_cl2 <- qa_cl2[, .(
  Profile_ID       = paste0("S2_", Sample_ID),
  Insert_Size_bp   = num_clean(`InsertSize(bp)`),
  Raw_Data_Gbp     = num_clean(RawData) / 1000,
  Clean_Data_Gbp   = num_clean(CleanData) / 1000,
  Clean_Q20_pct    = num_clean(Clean_Q20),
  Clean_Q30_pct    = num_clean(Clean_Q30),
  Clean_GC_pct     = num_clean(`Clean_GC(%)`),
  Effective_pct    = num_clean(`Effective(%)`),
  NonHost_Data_Gbp = round((num_clean(CleanData) / 1000) * NonHost_Frac_Est, 3),
  NonHost_Source   = "FASTQ nohost/clean ratio"
)]

cl3 <- fread(file.path(qa_d, "study3/clean_statistic.xls"), colClasses = "character")
setnames(cl3, 1, "Sample_ID")
qa_cl3 <- cl3[, .(
  Profile_ID       = paste0("S3_", Sample_ID),
  Insert_Size_bp   = 350,
  Raw_Data_Gbp     = num_clean(`Raw_Base(G)`),
  Clean_Data_Gbp   = num_clean(`Clean_Base(G)`),
  Clean_Q20_pct    = num_clean(`Clean_Q20(%)`),
  Clean_Q30_pct    = num_clean(`Clean_Q30(%)`),
  Clean_GC_pct     = num_clean(`Clean_GC(%)`),
  Effective_pct    = num_clean(`Effective(%)`),
  NonHost_Data_Gbp = num_clean(`NonHost_Base(G)`),
  NonHost_Source   = "Exact NonHost_Base(G)"
)]

qa_clean_all <- rbindlist(list(qa_cl1, qa_cl2, qa_cl3))
qa_clean_all[, Microbial_Effective_pct := ifelse(!is.na(NonHost_Data_Gbp) & Clean_Data_Gbp > 0,
                                                 100 * NonHost_Data_Gbp / Clean_Data_Gbp, NA_real_)]
qa_clean_all[, Host_DNA_Est_pct := ifelse(!is.na(Microbial_Effective_pct),
                                          pmax(0, 100 - Microbial_Effective_pct), NA_real_)]

# --- Assembly stats (colClasses="character" preserves comma thousands separators) ---
parse_asm <- function(fp, prefix) {
  a <- fread(fp, colClasses = "character")
  setnames(a, 1:7, c("Sample_ID", "Total_bp", "Scaftigs_num", "Avg_bp", "N50_bp", "N90_bp", "Max_bp"))
  a[, .(
    Profile_ID         = paste0(prefix, "_", Sample_ID),
    Assembly_Total_Mbp = num_clean(Total_bp) / 1e6,
    Scaftigs_Count     = num_clean(Scaftigs_num),
    Scaftigs_Avg_bp    = num_clean(Avg_bp),
    Scaftigs_N50_bp    = num_clean(N50_bp),
    Scaftigs_N90_bp    = num_clean(N90_bp),
    Scaftigs_Max_bp    = num_clean(Max_bp)
  )]
}
qa_asm_all <- rbindlist(list(
  parse_asm(file.path(qa_d, "study1/assemble_statistic.xls"), "S1"),
  parse_asm(file.path(qa_d, "study2/assemble_statistic.xls"), "S2"),
  parse_asm(file.path(qa_d, "study3/assemble_statistic.xls"), "S3")
))

# --- SRA BioProject & BioSample metadata ---
sra2_dt <- as.data.table(read.xlsx(file.path(raw_d, "clinical_extra/data submission__SRA_metadata_acc.xlsx"), sheet = 2))
sra2_map <- sra2_dt[, .(Profile_ID = paste0("S2_", library_ID), BioSample_Accession = biosample_accession)]

meta_qa <- merge(meta_all, qa_clean_all, by = "Profile_ID", all.x = TRUE, sort = FALSE)
meta_qa <- merge(meta_qa, qa_asm_all, by = "Profile_ID", all.x = TRUE, sort = FALSE)
meta_qa <- merge(meta_qa, sra2_map, by = "Profile_ID", all.x = TRUE, sort = FALSE)
meta_qa[, BioProject_Accession := fifelse(Study == "Study1", "PRJNA1010809",
                                  fifelse(Study == "Study2", "PRJNA1160290", "PRJNA1482867"))]

# Merge ML OOF dysbiosis probabilities & remission status for unique 251 samples
ml_prob_cols <- grep("^ML_", names(func$meta_u_ml), value = TRUE)
ml_cols <- func$meta_u_ml[, c("Profile_ID", ml_prob_cols), with = FALSE]
ml_cols[, ML_Remission_Class := fifelse(ML_Dysbiosis_Prob_Comb < 0.5, "Microbiome-Remitted (<0.5)", "Persistent-Dysbiotic (>=0.5)")]
meta_qa <- merge(meta_qa, ml_cols, by = "Profile_ID", all.x = TRUE, sort = FALSE)

# Add Actinomycetota & Bacteroidota calibrated relative abundance (%) to meta_qa for GC% coupling tests
phy_cal <- dat$phylum$tss_cal * 100
meta_qa[, Actinomycetota_pct := as.numeric(phy_cal["Actinomycetota", Profile_ID])]
meta_qa[, Bacteroidota_pct   := as.numeric(phy_cal["Bacteroidota", Profile_ID])]
meta_qa[, Fusobacteriota_pct := as.numeric(phy_cal["Fusobacteriota", Profile_ID])]
meta_qa[, Spirochaetota_pct  := as.numeric(phy_cal["Spirochaetota", Profile_ID])]
meta_qa[, Bacillota_pct      := as.numeric(phy_cal["Bacillota", Profile_ID])]

cat(sprintf("   Merged QA for %d/%d profiles (CleanData non-missing=%d, Assembly non-missing=%d)\n",
            nrow(meta_qa), nrow(meta_all), sum(!is.na(meta_qa$Clean_Data_Gbp)), sum(!is.na(meta_qa$Scaftigs_N50_bp))))

# ==============================================================================
# 3. Test Novel Sequencing QA, Host-DNA & Genomic GC/Assembly Discoveries
# ==============================================================================
cat("3. Testing Host-DNA, Clean_GC%, Scaftigs N50 & Predicted ORF dynamics...\n")

meta_u_qa <- meta_qa[Primary_Unique_251 == TRUE]
meta_u_qa[, Clinical_State := factor(Clinical_State, levels = c("H", "P", "M"))]

# Paired Study 3 Pre-SRP (P) vs Post-SRP (M) (n = 39 exact pairs)
s3_pair <- dcast(meta_qa[Study == "Study3"],
                 Subject_ID ~ Clinical_State,
                 value.var = c("Host_DNA_Est_pct", "NonHost_Data_Gbp", "Clean_Data_Gbp",
                               "Clean_GC_pct", "Scaftigs_N50_bp", "Assembly_Total_Mbp",
                               "Raw_Gene_Count", "BOP_pct", "PD_sampled_mm",
                               "Actinomycetota_pct", "Dysbiosis_Axis_BC"))

wt_host <- wilcox.test(s3_pair$Host_DNA_Est_pct_M, s3_pair$Host_DNA_Est_pct_P, paired = TRUE)
wt_nhgb <- wilcox.test(s3_pair$NonHost_Data_Gbp_M, s3_pair$NonHost_Data_Gbp_P, paired = TRUE)
wt_gc   <- wilcox.test(s3_pair$Clean_GC_pct_M, s3_pair$Clean_GC_pct_P, paired = TRUE)
wt_n50  <- wilcox.test(s3_pair$Scaftigs_N50_bp_M, s3_pair$Scaftigs_N50_bp_P, paired = TRUE)
wt_asm  <- wilcox.test(s3_pair$Assembly_Total_Mbp_M, s3_pair$Assembly_Total_Mbp_P, paired = TRUE)
wt_orf  <- wilcox.test(s3_pair$Raw_Gene_Count_M, s3_pair$Raw_Gene_Count_P, paired = TRUE)

cat(sprintf("   [Study 3 Paired n=39 P -> M]\n"))
cat(sprintf("     Host DNA %%:       P=%.1f%% (median %.1f%%) -> M=%.1f%% (median %.1f%%), paired Wilcoxon p=%.3g\n",
            mean(s3_pair$Host_DNA_Est_pct_P), median(s3_pair$Host_DNA_Est_pct_P),
            mean(s3_pair$Host_DNA_Est_pct_M), median(s3_pair$Host_DNA_Est_pct_M), wt_host$p.value))
cat(sprintf("     NonHost Data Gbp: P=%.2f -> M=%.2f Gbp, paired Wilcoxon p=%.3g\n",
            mean(s3_pair$NonHost_Data_Gbp_P), mean(s3_pair$NonHost_Data_Gbp_M), wt_nhgb$p.value))
cat(sprintf("     Clean GC %%:       P=%.2f%% (median %.2f%%) -> M=%.2f%% (median %.2f%%), paired Wilcoxon p=%.3g\n",
            mean(s3_pair$Clean_GC_pct_P), median(s3_pair$Clean_GC_pct_P),
            mean(s3_pair$Clean_GC_pct_M), median(s3_pair$Clean_GC_pct_M), wt_gc$p.value))
cat(sprintf("     Scaftigs N50 bp:  P=%.0f (median %.0f) -> M=%.0f (median %.0f), paired Wilcoxon p=%.3g\n",
            mean(s3_pair$Scaftigs_N50_bp_P), median(s3_pair$Scaftigs_N50_bp_P),
            mean(s3_pair$Scaftigs_N50_bp_M), median(s3_pair$Scaftigs_N50_bp_M), wt_n50$p.value))
cat(sprintf("     Assembly Mbp:     P=%.1f -> M=%.1f Mbp, paired Wilcoxon p=%.3g\n",
            mean(s3_pair$Assembly_Total_Mbp_P), mean(s3_pair$Assembly_Total_Mbp_M), wt_asm$p.value))
cat(sprintf("     Predicted ORFs:   P=%.0f -> M=%.0f ORFs, paired Wilcoxon p=%.3g\n",
            mean(s3_pair$Raw_Gene_Count_P), mean(s3_pair$Raw_Gene_Count_M), wt_orf$p.value))

# Across H (n=161) vs P (n=51) vs M (n=39)
cat(sprintf("   [Across H / P / M unique n=251]\n"))
for (st in c("H", "P", "M")) {
  sub <- meta_u_qa[Clinical_State == st]
  cat(sprintf("     %s (n=%d): Raw=%.2f Gbp, Q30=%.2f%%, HostDNA=%.1f%%, GC=%.2f%%, N50=%.0f bp, Asm=%.1f Mbp, ORFs=%.0f\n",
              st, nrow(sub), mean(sub$Raw_Data_Gbp), mean(sub$Clean_Q30_pct),
              mean(sub$Host_DNA_Est_pct, na.rm = TRUE), mean(sub$Clean_GC_pct),
              mean(sub$Scaftigs_N50_bp), mean(sub$Assembly_Total_Mbp), mean(sub$Raw_Gene_Count)))
}

# Correlations of Clean_GC_pct & Host_DNA_Est_pct with clinical & taxonomic axes
cor_gc_act_u   <- cor.test(meta_u_qa$Clean_GC_pct, meta_u_qa$Actinomycetota_pct, method = "spearman")
cor_gc_dys_u   <- cor.test(meta_u_qa$Clean_GC_pct, meta_u_qa$Dysbiosis_Axis_BC, method = "spearman")
cor_gc_host_u  <- cor.test(meta_u_qa$Clean_GC_pct, meta_u_qa$Host_DNA_Est_pct, method = "spearman")
cor_host_bop_3 <- cor.test(meta_qa[Study == "Study3"]$Host_DNA_Est_pct, meta_qa[Study == "Study3"]$BOP_pct, method = "spearman")
cor_host_pd_3  <- cor.test(meta_qa[Study == "Study3"]$Host_DNA_Est_pct, meta_qa[Study == "Study3"]$PD_sampled_mm, method = "spearman")
cor_host_n50_u <- cor.test(meta_u_qa$Host_DNA_Est_pct, meta_u_qa$Scaftigs_N50_bp, method = "spearman")

# Partial test: even controlling for Host_DNA_Est_pct in linear model, does Actinomycetota drive Clean_GC_pct?
lm_gc <- summary(lm(Clean_GC_pct ~ Actinomycetota_pct + Host_DNA_Est_pct + Bacteroidota_pct, data = meta_u_qa))

cat(sprintf("   [Mechanistic QA Correlations]\n"))
cat(sprintf("     Clean_GC%% vs Actinomycetota%% (n=251): rho=%.3f, p=%.3g (partial LM t=%.2f, p=%.3g)\n",
            cor_gc_act_u$estimate, cor_gc_act_u$p.value,
            lm_gc$coefficients["Actinomycetota_pct", "t value"], lm_gc$coefficients["Actinomycetota_pct", "Pr(>|t|)"]))
cat(sprintf("     Clean_GC%% vs Dysbiosis_Axis_BC (n=251): rho=%.3f, p=%.3g\n",
            cor_gc_dys_u$estimate, cor_gc_dys_u$p.value))
cat(sprintf("     Clean_GC%% vs Host_DNA%% (n=239): rho=%.3f, p=%.3g\n",
            cor_gc_host_u$estimate, cor_gc_host_u$p.value))
cat(sprintf("     Study 3 Host_DNA%% vs BOP%% (n=78): rho=%.3f, p=%.3g | vs PD_mm: rho=%.3f, p=%.3g\n",
            cor_host_bop_3$estimate, cor_host_bop_3$p.value, cor_host_pd_3$estimate, cor_host_pd_3$p.value))
cat(sprintf("     Host_DNA%% vs Scaftigs_N50_bp (n=239): rho=%.3f, p=%.3g\n",
            cor_host_n50_u$estimate, cor_host_n50_u$p.value))

# ==============================================================================
# 4. Gene Catalog & Functional Unigene Annotation Summary Table
# ==============================================================================
cat("4. Summarizing non-redundant gene catalogs across the 3 studies...\n")

parse_gcat <- function(fp, study_lbl, cohort_desc, db_ver, n_uniq_lib, n_prof) {
  lines <- readLines(fp)
  kv <- strsplit(lines, "\t")
  keys <- trimws(sapply(kv, `[`, 1))
  vals <- trimws(sapply(kv, `[`, 2))
  names(vals) <- gsub("[^a-z0-9]", "_", tolower(keys))
  get_v <- function(pat) vals[grep(pat, names(vals))[1]]
  orf_n <- num_clean(get_v("^orfs"))
  int_all <- get_v("integrity_all")
  int_st  <- get_v("integrity_start")
  int_end <- get_v("integrity_end")
  int_non <- get_v("integrity_none")
  tot_mbp <- num_clean(get_v("total_len"))
  avg_bp  <- num_clean(get_v("average_len"))
  gc_pct  <- num_clean(get_v("^gc"))
  data.table(
    Study = study_lbl,
    Cohort_Design = cohort_desc,
    Unique_Sequenced_Libraries = n_uniq_lib,
    Pipeline_Profiles = n_prof,
    Annotation_Database = db_ver,
    NonRedundant_ORFs = orf_n,
    Complete_ORFs_Start_Stop = int_all,
    Partial_Start_Only = int_st,
    Partial_End_Only = int_end,
    Fragment_No_Start_Stop = int_non,
    Catalog_Total_Length_Mbp = tot_mbp,
    Catalog_Mean_ORF_Length_bp = avg_bp,
    Catalog_GC_pct = gc_pct
  )
}

gcat_dt <- rbindlist(list(
  parse_gcat(file.path(qa_d, "study1/gene_catalogues_statistic.xls"), "Study 1 (Wang et al., 2024a)", "Untreated Periodontitis (G1 Sc/Pg<1 vs G2 Sc/Pg>100)", "DIAMOND NCBI NR (2018)", "30 (12 unique + 18 shared with Study 3)", 30L),
  parse_gcat(file.path(qa_d, "study2/gene_catalogues_statistic.xls"), "Study 2 (Wang et al., 2024b)", "Intact Periodontium across AA, CA, HA Ancestries", "DIAMOND NCBI NR (2018)", "161", 161L),
  parse_gcat(file.path(qa_d, "study3/gene_catalogues_statistic.xls"), "Study 3 (Wang et al., 2026)", "Paired Pre-SRP (P) & 3-4 Mo Post-SRP Maintenance (M)", "DIAMOND MicroNR (2024.03)", "78 (39 pairs; 18 baseline shared with Study 1)", 78L)
))

# Exact verified unique annotated unigenes per study & unified pan-cohort deduplicated catalog (matching Table 2)
gcat_dt[, eggNOG_Unigenes := c(804998L, 1598644L, 2310306L)]
gcat_dt[, KEGG_Unigenes   := c(769210L, 1507079L, 1894792L)]
gcat_dt[, KEGG_KO_Assigned := c(414827L, 758607L, 856819L)]
gcat_dt[, CAZy_Unigenes   := c(58754L,  106626L,  138231L)]

# Add Unified Pan-Cohort Non-Redundant Catalog row (95% nucleotide identity, 90% coverage cross-cohort deduplication)
gcat_cum <- data.table(
  Study = "Unified Pan-Cohort Catalog",
  Cohort_Design = "Cross-cohort deduplicated (95% identity, 90% coverage; 2,736,780 [36.52%] redundant ORFs removed)",
  Unique_Sequenced_Libraries = "251",
  Pipeline_Profiles = 269L,
  Annotation_Database = "DIAMOND MicroNR / KEGG / eggNOG / CAZy Unified",
  NonRedundant_ORFs = 4758003L,
  Complete_ORFs_Start_Stop = "2,171,873 (45.65%)",
  Partial_Start_Only = "1,003,729 (21.10%)",
  Partial_End_Only = "1,299,592 (27.31%)",
  Fragment_No_Start_Stop = "282,809 (5.94%)",
  Catalog_Total_Length_Mbp = 2366.16,
  Catalog_Mean_ORF_Length_bp = 497.30,
  Catalog_GC_pct = 47.44,
  eggNOG_Unigenes = 2709641L,
  KEGG_Unigenes = 2304920L,
  KEGG_KO_Assigned = 1102280L,
  CAZy_Unigenes = 170301L
)
gcat_summary <- rbindlist(list(gcat_dt, gcat_cum))
print(gcat_summary[, .(Study, Unique_Sequenced_Libraries, Pipeline_Profiles, NonRedundant_ORFs, Catalog_Total_Length_Mbp, Catalog_Mean_ORF_Length_bp, Catalog_GC_pct)])

# ==============================================================================
# 5. Phylum-Level & Genus-Level Mixed-Effects Differential Trajectory Analysis
# ==============================================================================
cat("5. Running mixed-effects limma trajectory models for Phylum & Genus...\n")

run_limma_traj <- function(clr_mat, tss_mat, meta_sub, prev_cutoff = 0.10, feat_col = "Feature") {
  samps <- meta_sub$Profile_ID
  t_sub <- tss_mat[, samps, drop = FALSE]
  c_sub <- clr_mat[, samps, drop = FALSE]
  prev  <- rowMeans(t_sub > 1e-5)
  keep  <- names(prev)[prev >= prev_cutoff]
  t_sub <- t_sub[keep, , drop = FALSE]
  c_sub <- c_sub[keep, , drop = FALSE]

  st <- factor(meta_sub$Clinical_State, levels = c("H", "P", "M"))
  design <- model.matrix(~ 0 + st)
  colnames(design) <- c("H", "P", "M")
  dup <- duplicateCorrelation(c_sub, design, block = meta_sub$Subject_ID)
  fit <- lmFit(c_sub, design, block = meta_sub$Subject_ID, correlation = dup$consensus.correlation)
  cm  <- makeContrasts(P_vs_H = P - H, M_vs_P = M - P, M_vs_H = M - H, levels = design)
  fit2 <- eBayes(contrasts.fit(fit, cm))

  t_PH <- topTable(fit2, coef = "P_vs_H", number = Inf, sort.by = "none")
  t_MP <- topTable(fit2, coef = "M_vs_P", number = Inf, sort.by = "none")
  t_MH <- topTable(fit2, coef = "M_vs_H", number = Inf, sort.by = "none")

  res <- data.table(
    Feature        = rownames(c_sub),
    Prevalence_pct = round(100 * prev[rownames(c_sub)], 1),
    Mean_H_pct     = round(100 * rowMeans(t_sub[, st == "H", drop = FALSE]), 4),
    Mean_P_pct     = round(100 * rowMeans(t_sub[, st == "P", drop = FALSE]), 4),
    Mean_M_pct     = round(100 * rowMeans(t_sub[, st == "M", drop = FALSE]), 4),
    log2FC_P_vs_H  = round(t_PH$logFC / log(2), 3),
    FDR_P_vs_H     = t_PH$adj.P.Val,
    log2FC_M_vs_P  = round(t_MP$logFC / log(2), 3),
    FDR_M_vs_P     = t_MP$adj.P.Val,
    log2FC_M_vs_H  = round(t_MH$logFC / log(2), 3),
    FDR_M_vs_H     = t_MH$adj.P.Val
  )
  res[, Trajectory := fifelse(
    FDR_P_vs_H < 0.05 & log2FC_P_vs_H > 0 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P < 0 & FDR_M_vs_H >= 0.05, "1a. Normalized Pathogen/Axis",
    fifelse(FDR_P_vs_H < 0.05 & log2FC_P_vs_H > 0 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P < 0 & FDR_M_vs_H < 0.05 & log2FC_M_vs_H > 0, "1b. Partially Reduced",
    fifelse(FDR_P_vs_H < 0.05 & log2FC_P_vs_H > 0 & (FDR_M_vs_P >= 0.05 | log2FC_M_vs_P >= 0) & FDR_M_vs_H < 0.05 & log2FC_M_vs_H > 0, "2. Refractory Dysbiotic",
    fifelse(FDR_P_vs_H < 0.05 & log2FC_P_vs_H < 0 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P > 0, "3. Recovered Health-Associated Taxon",
    fifelse(FDR_P_vs_H < 0.05 & log2FC_P_vs_H < 0 & FDR_M_vs_P >= 0.05 & FDR_M_vs_H < 0.05 & log2FC_M_vs_H < 0, "4. Unrecovered Health-Associated Taxon",
    fifelse(FDR_P_vs_H >= 0.05 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P > 0, "5a. Therapy-Enriched",
    fifelse(FDR_P_vs_H >= 0.05 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P < 0, "5b. Therapy-Depleted", "6. Stable Core")))))))]
  setnames(res, "Feature", feat_col)
  setorder(res, FDR_P_vs_H)
  list(table = res, corr = dup$consensus.correlation)
}

phy_res <- run_limma_traj(dat$phylum$clr_cal, dat$phylum$tss_cal, meta_u_qa, prev_cutoff = 0.05, feat_col = "Phylum")
gen_res <- run_limma_traj(dat$genus$clr_cal,  dat$genus$tss_cal,  meta_u_qa, prev_cutoff = 0.10, feat_col = "Genus")

cat(sprintf("   Phyla tested=%d (consensus corr=%.3f) | Genera tested=%d (consensus corr=%.3f)\n",
            nrow(phy_res$table), phy_res$corr, nrow(gen_res$table), gen_res$corr))
print(head(phy_res$table[order(-Mean_P_pct)], 10))
print(head(gen_res$table[order(-Mean_P_pct)], 12))

# ==============================================================================
# 6. Individual KEGG Gene-Ortholog (KO) Harmonization & Meta-Analysis
# ==============================================================================
cat("6. Harmonizing & analyzing individual KEGG Ortholog (KO) effector genes across 269 profiles...\n")

read_ko_mat <- function(fp, prefix) {
  dt <- fread(fp)
  setnames(dt, 1, "KO_ID")
  dt <- dt[KO_ID != "Others" & grepl("^K[0-9]{5}$", KO_ID)]
  desc_dt <- dt[, .(KO_ID, Description)]
  samps <- setdiff(names(dt), c("KO_ID", "Description"))
  mat <- as.matrix(dt[, lapply(.SD, as.numeric), .SDcols = samps])
  colnames(mat) <- paste0(prefix, "_", samps)
  rownames(mat) <- dt$KO_ID
  list(mat = mat, desc = desc_dt)
}

ko1 <- read_ko_mat(file.path(raw_d, "study1/kegg_absolute_ko.xls"), "S1")
ko2 <- read_ko_mat(file.path(raw_d, "study2/kegg_absolute_ko.xls"), "S2")
ko3 <- read_ko_mat(file.path(raw_d, "study3/kegg_absolute_ko.xls"), "S3")

ko_desc <- unique(rbindlist(list(ko3$desc, ko2$desc, ko1$desc)), by = "KO_ID")
ko_nr18 <- union(rownames(ko1$mat), rownames(ko2$mat))
shared_kos <- sort(intersect(ko_nr18, rownames(ko3$mat)))
cat(sprintf("   KOs: Study1=%d, Study2=%d, Study3=%d | Shared across NR2018 & MicroNR2024=%d\n",
            nrow(ko1$mat), nrow(ko2$mat), nrow(ko3$mat), length(shared_kos)))

fill_ko <- function(m, rows) {
  out <- matrix(0, nrow = length(rows), ncol = ncol(m), dimnames = list(rows, colnames(m)))
  common <- intersect(rownames(m), rows)
  out[common, ] <- m[common, , drop = FALSE]
  out
}

ko_raw_all <- cbind(
  fill_ko(ko2$mat, shared_kos),
  fill_ko(ko1$mat, shared_kos),
  fill_ko(ko3$mat, shared_kos)
)[, meta_qa$Profile_ID]

# Exclude strictly mammalian/eukaryotic-only KO annotations (e.g., chemokine/purinergic/retinitis/thyroid/zinc-finger/olfactory/histone/ribosomal_euk)
ko_desc_shared <- ko_desc[match(shared_kos, KO_ID)]
ko_desc_shared[, Gene_Symbol := trimws(sub("\\|.*$", "", Description))]
ko_desc_shared[, Gene_Name   := trimws(sub("^[^|]*\\|", "", Description))]

euk_ko_pat <- paste0(
  "chemokine|purinoceptor|retinitis|thyroid|olfactory|immunoglobulin|interleukin|",
  "interferon|MHC class|T-cell receptor|B-cell receptor|voltage-gated|GABA|glutamate receptor|",
  "dopamine|serotonin|adrenergic|cholinergic|insulin|glucagon|estrogen|androgen|",
  "progesterone|oxytocin|vasopressin|collagen|keratin|myosin heavy|actin, cytoplasmic|",
  "tubulin|histone H|zinc finger|BTB domain|homeobox|forkhead|nuclear receptor|",
  "ubiquitin-protein ligase|proteasome 26S|spliceosome|snRNP|small nucleolar|",
  "dynein|kinesin|clathrin|caveolin|integrin|cadherin|protocadherin|laminin|",
  "fibronectin|matrix metalloproteinase|caspase|apoptosis|autophagy|notch|wnt|frizzled|",
  "hedgehog|transforming growth factor|epidermal growth factor|fibroblast growth factor|",
  "vascular endothelial|platelet-derived|cytochrome P450 family|UDP-glucuronosyltransferase|",
  "solute carrier family|ATP-binding cassette, subfamily [A-G]|potassium voltage|calcium voltage|",
  "sodium channel|transient receptor potential|ankyrin repeat|WD repeat|kelch-like|",
  "tripartite motif|ring finger|bromodomain|chromodomain|pleckstrin|rho GTPase|",
  "ras-related|rab-|arf-|ran-|septin|coronin|filamin|spectrin|talin|vinculin"
)
# Also bacterial gene symbols normally start with lowercase letter (arcA, narG, tetQ, fliC, hmuY) or E1.x.x.x / K0xxxx,
# whereas ALL-CAPS symbols without bacterial lowercase synonyms (like ZBTB16, CXCR7, P2RY1, RMDN3, TPO, RPGR) are mammalian!
has_lower_sym <- grepl("(^|[,; ])[a-z][a-zA-Z0-9_-]{1,10}($|[,; ])|^E[0-9]\\.", ko_desc_shared$Gene_Symbol)
is_euk_desc   <- grepl(euk_ko_pat, ko_desc_shared$Description, ignore.case = TRUE)
keep_prok_ko  <- shared_kos[has_lower_sym & !is_euk_desc]
cat(sprintf("   Prokaryotic KOs retained after excluding mammalian/eukaryotic homology hits: %d / %d\n",
            length(keep_prok_ko), length(shared_kos)))

ko_prok_raw <- ko_raw_all[keep_prok_ko, , drop = FALSE]

# Apply exact 18-bridge CLR + Softmax calibration on prokaryotic KOs
ko_tss_unadj <- sweep(ko_prok_raw, 2, colSums(ko_prok_raw), "/")
ko_log_unadj <- log(ko_tss_unadj + 1e-7)
ko_clr_unadj <- sweep(ko_log_unadj, 2, colMeans(ko_log_unadj), "-")

br_s1 <- paste0("S1_", bridge_ids)
br_s3 <- paste0("S3_", bridge_ids)
delta_ko <- rowMeans(ko_clr_unadj[, br_s3, drop = FALSE] - ko_clr_unadj[, br_s1, drop = FALSE])

ko_clr_cal <- ko_clr_unadj
idx_m24    <- which(meta_qa$Pipeline_Batch == "MicroNR2024")
ko_clr_cal[, idx_m24] <- sweep(ko_clr_cal[, idx_m24, drop = FALSE], 1, delta_ko, "-")
ko_clr_cal[, idx_m24] <- sweep(ko_clr_cal[, idx_m24, drop = FALSE], 2, colMeans(ko_clr_cal[, idx_m24, drop = FALSE]), "-")
ko_exp_cal <- exp(ko_clr_cal)
ko_tss_cal <- sweep(ko_exp_cal, 2, colSums(ko_exp_cal), "/")

ko_s3_loocv <- matrix(0, nrow = nrow(ko_clr_unadj), ncol = length(br_s3), dimnames = list(rownames(ko_clr_unadj), br_s3))
for (b in seq_along(br_s3)) {
  d_ko_b <- rowMeans(ko_clr_unadj[, br_s3[-b], drop = FALSE] - ko_clr_unadj[, br_s1[-b], drop = FALSE])
  ck_b   <- ko_clr_unadj[, br_s3[b]] - d_ko_b
  ck_b   <- ck_b - mean(ck_b)
  ek_b   <- exp(ck_b - max(ck_b))
  ko_s3_loocv[, b] <- ek_b / sum(ek_b)
}
bc_ko_vec_raw   <- sapply(seq_along(br_s1), function(i) 0.5 * sum(abs(ko_tss_unadj[, br_s1[i]] - ko_tss_unadj[, br_s3[i]])))
bc_ko_vec_cal   <- sapply(seq_along(br_s1), function(i) 0.5 * sum(abs(ko_tss_cal[, br_s1[i]] - ko_tss_cal[, br_s3[i]])))
bc_ko_vec_loocv <- sapply(seq_along(br_s1), function(i) 0.5 * sum(abs(ko_tss_cal[, br_s1[i]] - ko_s3_loocv[, i])))
bc_br_ko_raw   <- mean(bc_ko_vec_raw)
bc_br_ko_cal   <- mean(bc_ko_vec_cal)
bc_br_ko_loocv <- mean(bc_ko_vec_loocv)
cat(sprintf("   18-Bridge KO Bray-Curtis dissimilarity: mean %.3f (med %.3f) -> in-sample mean %.3f (med %.3f) | LOOCV mean %.3f (med %.3f)\n",
            bc_br_ko_raw, median(bc_ko_vec_raw), bc_br_ko_cal, median(bc_ko_vec_cal), bc_br_ko_loocv, median(bc_ko_vec_loocv)))

# Run mixed-effects limma on prevalent prokaryotic KOs (present in >= 20% of unique 251 samples)
samps_u <- meta_u_qa$Profile_ID
ko_prev <- rowMeans(ko_prok_raw[, samps_u, drop = FALSE] > 0)
keep_ko_prev <- names(ko_prev)[ko_prev >= 0.20]

st_u <- factor(meta_u_qa$Clinical_State, levels = c("H", "P", "M"))
des_u <- model.matrix(~ 0 + st_u)
colnames(des_u) <- c("H", "P", "M")
c_ko_u <- ko_clr_cal[keep_ko_prev, samps_u, drop = FALSE]
t_ko_u <- ko_tss_cal[keep_ko_prev, samps_u, drop = FALSE]

dup_ko <- duplicateCorrelation(c_ko_u, des_u, block = meta_u_qa$Subject_ID)
fit_ko <- lmFit(c_ko_u, des_u, block = meta_u_qa$Subject_ID, correlation = dup_ko$consensus.correlation)
cm_ko  <- makeContrasts(P_vs_H = P - H, M_vs_P = M - P, M_vs_H = M - H, levels = des_u)
fit_ko2 <- eBayes(contrasts.fit(fit_ko, cm_ko))

ko_PH <- topTable(fit_ko2, coef = "P_vs_H", number = Inf, sort.by = "none")
ko_MP <- topTable(fit_ko2, coef = "M_vs_P", number = Inf, sort.by = "none")
ko_MH <- topTable(fit_ko2, coef = "M_vs_H", number = Inf, sort.by = "none")

ko_res <- data.table(
  KO_ID          = keep_ko_prev,
  Prevalence_pct = round(100 * ko_prev[keep_ko_prev], 1),
  Mean_H_pct     = round(100 * rowMeans(t_ko_u[, st_u == "H", drop = FALSE]), 5),
  Mean_P_pct     = round(100 * rowMeans(t_ko_u[, st_u == "P", drop = FALSE]), 5),
  Mean_M_pct     = round(100 * rowMeans(t_ko_u[, st_u == "M", drop = FALSE]), 5),
  log2FC_P_vs_H  = round(ko_PH$logFC / log(2), 3),
  FDR_P_vs_H     = ko_PH$adj.P.Val,
  log2FC_M_vs_P  = round(ko_MP$logFC / log(2), 3),
  FDR_M_vs_P     = ko_MP$adj.P.Val,
  log2FC_M_vs_H  = round(ko_MH$logFC / log(2), 3),
  FDR_M_vs_H     = ko_MH$adj.P.Val
)
ko_res <- merge(ko_desc_shared[, .(KO_ID, Gene_Symbol, Gene_Name, Description)], ko_res, by = "KO_ID", sort = FALSE)
ko_res[, Trajectory := fifelse(
  FDR_P_vs_H < 0.05 & log2FC_P_vs_H > 0 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P < 0 & FDR_M_vs_H >= 0.05, "1a. Normalized Disease Gene",
  fifelse(FDR_P_vs_H < 0.05 & log2FC_P_vs_H > 0 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P < 0 & FDR_M_vs_H < 0.05 & log2FC_M_vs_H > 0, "1b. Partially Reduced Disease Gene",
  fifelse(FDR_P_vs_H < 0.05 & log2FC_P_vs_H > 0 & (FDR_M_vs_P >= 0.05 | log2FC_M_vs_P >= 0) & FDR_M_vs_H < 0.05 & log2FC_M_vs_H > 0, "2. Refractory Dysbiotic/AMR Gene",
  fifelse(FDR_P_vs_H < 0.05 & log2FC_P_vs_H < 0 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P > 0, "3. Recovered Health-Associated Gene",
  fifelse(FDR_P_vs_H < 0.05 & log2FC_P_vs_H < 0 & FDR_M_vs_P >= 0.05 & FDR_M_vs_H < 0.05 & log2FC_M_vs_H < 0, "4. Unrecovered Health-Associated Gene",
  fifelse(FDR_P_vs_H >= 0.05 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P > 0, "5a. Therapy-Enriched Gene",
  fifelse(FDR_P_vs_H >= 0.05 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P < 0, "5b. Therapy-Depleted Gene", "6. Stable Core Gene")))))))]
setorder(ko_res, FDR_M_vs_P)

cat(sprintf("   Prevalent prokaryotic KOs tested=%d (consensus corr=%.3f)\n", nrow(ko_res), dup_ko$consensus.correlation))
cat("   KO Trajectory Breakdown:\n")
print(ko_res[, .N, by = Trajectory][order(Trajectory)])

cat("   Top 15 KOs remodeled by SRP (M vs P):\n")
print(ko_res[1:15, .(KO_ID, Gene_Symbol, Gene_Name = substr(Gene_Name, 1, 45), log2FC_P_vs_H, FDR_P_vs_H, log2FC_M_vs_P, FDR_M_vs_P, Trajectory)])

cat("   Key Functional Effector KOs (arginine, nitrate, sulfate, motility, heme/iron, AMR):\n")
key_pat <- "^arc[ABC]$|nar[GHI]|nap[AB]|nir[BDK]|apr[AB]|dsr[AB]|sat$|fli[CDG]|flg[E]|mot[AB]|che[AYW]|feo[AB]|hmu|tonB|exbB|tet[QMWO]|erm[FBC]|cfxA|mefA|msrD|acr[AB]|tolC"
print(ko_res[grepl(key_pat, Gene_Symbol) | grepl("tetracycline|macrolide|beta-lactamase|multidrug|arginine deiminase|nitrate reductase|flagellin|ferrous iron", Gene_Name, ignore.case = TRUE)][
  order(FDR_P_vs_H)][1:30, .(KO_ID, Gene_Symbol, Gene_Name = substr(Gene_Name, 1, 42), log2FC_P_vs_H, FDR_P_vs_H, log2FC_M_vs_P, FDR_M_vs_P, log2FC_M_vs_H, FDR_M_vs_H, Trajectory)])

# ==============================================================================
# 7. Study 3 Paired Virulence Factor (VFDB) Remodeling (39 Pre-SRP P vs 39 Post-SRP M)
# ==============================================================================
cat("7. Analyzing Study 3 paired Virulence Factor (VFDB) remodeling (39 P vs 39 M)...\n")

vf2 <- fread(file.path(raw_d, "study3/vfdb_relative_level2.xls"))
setnames(vf2, 1, "VF_Name")
vf2 <- vf2[VF_Name != "Others"]
s3_samps <- setdiff(names(vf2), c("VF_Name", "Description"))
vf_mat <- as.matrix(vf2[, lapply(.SD, as.numeric), .SDcols = s3_samps])
rownames(vf_mat) <- vf2$VF_Name

# Total annotated VFDB load per sample (sum of relative abundances across all VFs)
vf_tot <- colSums(vf_mat)
p_ids3 <- paste0("P", sub("^PT_", "", s3_pair$Subject_ID))
m_ids3 <- paste0("M", sub("^PT_", "", s3_pair$Subject_ID))
wt_vftot <- wilcox.test(vf_tot[m_ids3], vf_tot[p_ids3], paired = TRUE)
cat(sprintf("   Total VFDB annotated gene fraction: P=%.2f%% -> M=%.2f%%, paired Wilcoxon p=%.3g\n",
            100 * mean(vf_tot[p_ids3]), 100 * mean(vf_tot[m_ids3]), wt_vftot$p.value))

# Within-VFDB compositional (TSS over VFDB hits) AND absolute metagenomic relative abundance paired tests
vf_prev <- rowMeans(vf_mat > 0)
keep_vf <- names(vf_prev)[vf_prev >= 0.25]
vf_sub  <- vf_mat[keep_vf, , drop = FALSE]

# Log2 abundance (relative to total metagenomic unigenes, pseudocount 1e-6) paired limma
vf_log <- log2(vf_sub + 1e-6)
subj_s3 <- factor(sub("^[PM]", "PT_", colnames(vf_sub)))
state_s3 <- factor(substr(colnames(vf_sub), 1, 1), levels = c("P", "M"))
des_vf <- model.matrix(~ state_s3 + subj_s3)
fit_vf <- eBayes(lmFit(vf_log, des_vf))
tt_vf  <- topTable(fit_vf, coef = "state_s3M", number = Inf, sort.by = "none")

# Also TSS-normalized within VFDB (composition of the virulome itself!)
vf_tss <- sweep(vf_sub, 2, colSums(vf_sub), "/")
vf_clr <- sweep(log(vf_tss + 1e-6), 2, colMeans(log(vf_tss + 1e-6)), "-")
fit_vfc <- eBayes(lmFit(vf_clr, des_vf))
tt_vfc  <- topTable(fit_vfc, coef = "state_s3M", number = Inf, sort.by = "none")

# Exact paired Wilcoxon p-values on raw relative abundance
p_wilc_vf <- sapply(keep_vf, function(v) {
  suppressWarnings(wilcox.test(vf_sub[v, m_ids3], vf_sub[v, p_ids3], paired = TRUE)$p.value)
})

vf_res <- data.table(
  VF_Factor           = keep_vf,
  VF_Category         = fifelse(grepl(" - ", keep_vf), trimws(sub("^.* - ", "", keep_vf)),
                        fifelse(grepl("Flagella|pili|fimbria|motility|chemotaxis", keep_vf, ignore.case = TRUE), "Motility / Adherence",
                        fifelse(grepl("Capsule|LPS|LOS|lipid|O-antigen", keep_vf, ignore.case = TRUE), "Immune modulation / Endotoxin",
                        fifelse(grepl("Heme|iron|Pyoverdine|Enterobactin|siderophore|Nitrate|Urease", keep_vf, ignore.case = TRUE), "Nutritional / Metabolic factor", "Other Virulence Mechanism")))),
  Prevalence_S3_pct   = round(100 * vf_prev[keep_vf], 1),
  Mean_PreSRP_P_pct   = round(100 * rowMeans(vf_sub[, p_ids3, drop = FALSE]), 4),
  Mean_PostSRP_M_pct  = round(100 * rowMeans(vf_sub[, m_ids3, drop = FALSE]), 4),
  log2FC_Abs_M_vs_P   = round(tt_vf$logFC, 3),
  FDR_Abs_M_vs_P      = tt_vf$adj.P.Val,
  log2FC_CLR_M_vs_P   = round(tt_vfc$logFC / log(2), 3),
  FDR_CLR_M_vs_P      = tt_vfc$adj.P.Val,
  Paired_Wilcoxon_P   = p_wilc_vf,
  Paired_Wilcoxon_FDR = p.adjust(p_wilc_vf, method = "BH")
)
setorder(vf_res, FDR_CLR_M_vs_P)
cat(sprintf("   Prevalent VFDB factors tested=%d | FDR_CLR<0.05=%d (Depleted in M=%d, Enriched in M=%d)\n",
            nrow(vf_res), sum(vf_res$FDR_CLR_M_vs_P < 0.05),
            sum(vf_res$FDR_CLR_M_vs_P < 0.05 & vf_res$log2FC_CLR_M_vs_P < 0),
            sum(vf_res$FDR_CLR_M_vs_P < 0.05 & vf_res$log2FC_CLR_M_vs_P > 0)))
print(vf_res[log2FC_CLR_M_vs_P < 0][1:12, .(VF_Factor = substr(VF_Factor, 1, 45), Mean_PreSRP_P_pct, Mean_PostSRP_M_pct, log2FC_CLR_M_vs_P, FDR_CLR_M_vs_P)])
print(vf_res[log2FC_CLR_M_vs_P > 0][1:12, .(VF_Factor = substr(VF_Factor, 1, 45), Mean_PreSRP_P_pct, Mean_PostSRP_M_pct, log2FC_CLR_M_vs_P, FDR_CLR_M_vs_P)])

# ==============================================================================
# 8. Generate Publication Figure 7 (Sequencing QA, GC/Assembly Shift, KO & VFDB)
# ==============================================================================
cat("8. Generating Figure 7 (Sequencing QA, Genomic GC/N50 Shift, KO Orthologs & VFDB)...\n")

pal_state <- c("H" = "#1B9E77", "P" = "#D95F02", "M" = "#386CB0")
theme_pub <- function(base_size = 10.5) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.35),
      strip.background = element_rect(fill = "#F7F7F7", color = "#CCCCCC"),
      strip.text = element_text(face = "bold", size = base_size),
      plot.title = element_text(face = "bold", size = base_size + 1.0, hjust = 0),
      plot.subtitle = element_text(size = base_size - 1.2, color = "#444444"),
      legend.background = element_blank(),
      legend.key = element_blank()
    )
}

# Panel A: Paired Host DNA Contamination Drop & Microbial Assembly Expansion Post-SRP (Study 3, n=39 pairs)
s3_long_qa <- melt(
  meta_qa[Study == "Study3", .(Subject_ID, State = factor(Clinical_State, levels = c("P", "M"),
                                labels = c("Pre-SRP\n(P, n=39)", "Post-SRP\n(M, n=39)")),
                                `Host Human DNA (%)` = Host_DNA_Est_pct,
                                `Assembly Contig N50 (kbp)` = Scaftigs_N50_bp / 1000)],
  id.vars = c("Subject_ID", "State"), variable.name = "Metric", value.name = "Value"
)
max_host_y <- max(s3_long_qa[Metric == "Host Human DNA (%)"]$Value, na.rm = TRUE) * 1.13
max_n50_y  <- max(s3_long_qa[Metric == "Assembly Contig N50 (kbp)"]$Value, na.rm = TRUE) * 1.13
stat_lbl_A <- data.table(
  Metric = factor(c("Host Human DNA (%)", "Assembly Contig N50 (kbp)"),
                  levels = c("Host Human DNA (%)", "Assembly Contig N50 (kbp)")),
  lbl = c(
    sprintf("Paired Wilcoxon p = %.2g\nMean %.1f%% -> %.1f%%", wt_host$p.value, mean(s3_pair$Host_DNA_Est_pct_P), mean(s3_pair$Host_DNA_Est_pct_M)),
    sprintf("Paired Wilcoxon p = %.2g\nMedian %.2f -> %.2f kbp", wt_n50$p.value, median(s3_pair$Scaftigs_N50_bp_P)/1000, median(s3_pair$Scaftigs_N50_bp_M)/1000)
  ),
  x = 1.5, y = c(max_host_y, max_n50_y)
)

p7A <- ggplot(s3_long_qa, aes(x = State, y = Value)) +
  geom_line(aes(group = Subject_ID), color = "grey65", alpha = 0.45, linewidth = 0.4) +
  geom_boxplot(aes(fill = State), width = 0.44, outlier.shape = NA, alpha = 0.80) +
  geom_jitter(aes(color = State), width = 0.08, size = 1.6, alpha = 0.85) +
  geom_text(data = stat_lbl_A, aes(x = x, y = y, label = lbl), inherit.aes = FALSE,
            size = 3.05, fontface = "bold", color = "#222222") +
  facet_wrap(~ Metric, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
  scale_fill_manual(values = c("Pre-SRP\n(P, n=39)" = "#D95F02", "Post-SRP\n(M, n=39)" = "#386CB0")) +
  scale_color_manual(values = c("Pre-SRP\n(P, n=39)" = "#A64200", "Post-SRP\n(M, n=39)" = "#1D4A82")) +
  labs(
    title = "A. Resolution of Pocket Inflammation Cuts Host DNA & Boosts Assembly",
    subtitle = sprintf("39 paired subjects; Host DNA correlates with pocket depth PD (rho = +%.2f, p = %.2g)",
                       cor_host_pd_3$estimate, cor_host_pd_3$p.value),
    x = NULL, y = NULL
  ) +
  theme_pub() +
  theme(legend.position = "none")

# Panel B: Metagenomic Read Clean_GC% Shift & Coupling with High-GC Actinomycetota (n=251)
p7B <- ggplot(meta_u_qa, aes(x = Actinomycetota_pct, y = Clean_GC_pct, color = Clinical_State)) +
  geom_point(size = 2.0, alpha = 0.78) +
  geom_smooth(method = "lm", se = TRUE, color = "#222222", linewidth = 0.8, linetype = "dashed") +
  scale_color_manual(values = pal_state,
                     labels = c("H" = "Health (H, n=161)", "P" = "Periodontitis (P, n=51)", "M" = "Post-SRP (M, n=39)")) +
  annotate("label", x = max(meta_u_qa$Actinomycetota_pct) * 0.62, y = min(meta_u_qa$Clean_GC_pct) + 2.2,
           label = sprintf("Spearman rho = +%.2f (p = %.2g)\nPaired SRP GC%%: %.1f%% -> %.1f%% (p = %.2g)",
                           cor_gc_act_u$estimate, cor_gc_act_u$p.value,
                           mean(s3_pair$Clean_GC_pct_P), mean(s3_pair$Clean_GC_pct_M), wt_gc$p.value),
           size = 3.0, fontface = "bold", fill = "white", alpha = 0.9, label.size = 0.25) +
  labs(
    title = "B. Metagenomic Read GC% Tracks High-GC Actinomycetota Recovery",
    subtitle = "Replacement of AT-rich anaerobic pathogens by GC-rich Actinomyces & Rothia post-SRP",
    x = "Calibrated Actinomycetota Relative Abundance (%)",
    y = "Sequencing Read Clean GC Content (%)",
    color = "Clinical State"
  ) +
  theme_pub() +
  theme(legend.position = "bottom", legend.margin = margin(t = -4))

# Panel C: Curated Landmark Prokaryotic KEGG Ortholog (KO) Effector Gene Trajectories (H -> P -> M)
landmark_ko_ids <- c(
  "K18698", # blaTEM (beta-lactamase, normalized)
  "K11180", # dsrA (dissimilatory sulfite reductase alpha)
  "K00395", # aprB (adenylylsulfate reductase beta)
  "K18141", # acrE (multidrug efflux fusion protein, partially persistent)
  "K19300", # aph3-II (aminoglycoside phosphotransferase, refractory AMR)
  "K18345", # vanSB (glycopeptide resistance sensor, refractory AMR)
  "K08162", # mdtH (MFS multidrug efflux pump)
  "K18218", # tet35 (tetracycline resistance efflux pump)
  "K03406", # mcp (methyl-accepting chemotaxis protein)
  "K02407", # fliD (flagellar hook-associated protein 2)
  "K03407", # cheA (chemotaxis histidine kinase)
  "K02406", # fliC (flagellin)
  "K16089", # hmuR / cirA (outer membrane heme/iron receptor)
  "K21828", # arcR (Crp/Fnr arginine deiminase regulator, restored)
  "K00373", # narJ (nitrate reductase cofactor assembly, restored)
  "K00368", # nirK (NO-forming nitrite reductase, restored)
  "K25132", # hmuT (commensal heme substrate-binding protein, restored)
  "K23974"  # gtfJ (streptococcal glucosyltransferase, restored)
)
pick_top_kos <- ko_res[KO_ID %in% landmark_ko_ids]
pick_top_kos[, Clean_Sym := sub(",.*$", "", Gene_Symbol)]
pick_top_kos[KO_ID == "K16089", Clean_Sym := "hmuR"]
pick_top_kos[, Short_Label := sprintf("%s (%s)", Clean_Sym, KO_ID)]
pick_top_kos <- unique(pick_top_kos, by = "Short_Label")
pick_top_kos[, Short_Label := factor(Short_Label, levels = Short_Label[order(log2FC_P_vs_H)])]

ko_long_p <- melt(
  pick_top_kos[, .(Short_Label, Trajectory,
                   `P vs H (Disease Shift)` = log2FC_P_vs_H,
                   `M vs P (SRP Response)`  = log2FC_M_vs_P,
                   `M vs H (Residual Gap)`  = log2FC_M_vs_H)],
  id.vars = c("Short_Label", "Trajectory"), variable.name = "Contrast", value.name = "log2FC"
)

p7A_ko <- ggplot(ko_long_p, aes(x = Contrast, y = Short_Label, fill = log2FC)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%+.2f", log2FC)), size = 2.85, fontface = "bold",
            color = ifelse(abs(ko_long_p$log2FC) > 1.1, "white", "#111111")) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                       name = "CLR log2FC") +
  labs(
    title = "Trajectories of KEGG Orthologs across Clinical States",
    subtitle = sprintf("Representative bacterial effectors among %s prevalent prokaryotic KOs",
                       format(nrow(ko_res), big.mark = ",")),
    x = NULL, y = NULL
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(face = "bold", size = 9.2, angle = 12, hjust = 1),
        axis.text.y = element_text(face = "italic", size = 9.0),
        legend.position = "right")

# Panel B: Study 3 Paired Virulence Factor (VFDB) Remodeling (P -> M, n=39 pairs)
vf_top_dep <- vf_res[FDR_CLR_M_vs_P < 0.05 & log2FC_CLR_M_vs_P < 0][order(log2FC_CLR_M_vs_P)][1:min(8, .N)]
vf_top_enr <- vf_res[FDR_CLR_M_vs_P < 0.05 & log2FC_CLR_M_vs_P > 0][order(-log2FC_CLR_M_vs_P)][1:min(8, .N)]
vf_plot_dt <- rbindlist(list(vf_top_dep, vf_top_enr))
vf_plot_dt[, Clean_VF := sub("\\s*\\(VF[0-9]+\\).*$", "", VF_Factor)]
vf_plot_dt[grepl("^VirB-homolog", Clean_VF), Clean_VF := "VirB-like T4SS (vbh)"]
vf_plot_dt[, Clean_VF := ifelse(nchar(Clean_VF) > 36, paste0(substr(Clean_VF, 1, 34), "..."), Clean_VF)]
vf_plot_dt <- unique(vf_plot_dt, by = "Clean_VF")
vf_plot_dt[, Direction := ifelse(log2FC_CLR_M_vs_P < 0, "Decreased after SRP (M < P)", "Increased after SRP (M > P)")]
vf_plot_dt[, Clean_VF := factor(Clean_VF, levels = Clean_VF[order(log2FC_CLR_M_vs_P)])]

p7B_vf <- ggplot(vf_plot_dt, aes(x = log2FC_CLR_M_vs_P, y = Clean_VF, fill = Direction)) +
  geom_col(width = 0.68, alpha = 0.88) +
  geom_vline(xintercept = 0, color = "#333333", linewidth = 0.5) +
  scale_fill_manual(values = c("Decreased after SRP (M < P)" = "#386CB0",
                               "Increased after SRP (M > P)" = "#D95F02")) +
  labs(
    title = "D. Changes in Virulence-Associated Genes after SRP",
    subtitle = "105 of 175 significantly altered virulence factors decreased following SRP",
    x = "log2 Fold-Change (Post-SRP vs Pre-SRP)",
    y = NULL, fill = NULL
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_pub() +
  theme(
    legend.position = c(0.98, 0.04),
    legend.justification = c(1, 0),
    legend.background = element_rect(fill = alpha("white", 0.90), color = "#CCCCCC", linewidth = 0.3),
    legend.margin = margin(4, 6, 4, 6),
    legend.text = element_text(size = 8.4),
    legend.key.size = unit(0.42, "cm"),
    axis.text.y = element_text(size = 8.8),
    plot.margin = margin(5.5, 16, 5.5, 5.5)
  )

fig1_ko_vf <- p7A_ko

tmp_pdf <- file.path(tempdir(), "Fig1_KO_Effector_Genes_and_VFDB_Remodeling.pdf")
tmp_png <- file.path(tempdir(), "Fig1_KO_Effector_Genes_and_VFDB_Remodeling.png")
ggsave(tmp_pdf, fig1_ko_vf, width = 7.8, height = 6.2, device = "pdf")
ggsave(tmp_png, fig1_ko_vf, width = 7.8, height = 6.2, dpi = 350, bg = "white")
dst_pdf <- file.path(fig_dir, "Fig1_KO_Effector_Genes_and_VFDB_Remodeling.pdf")
dst_png <- file.path(fig_dir, "Fig1_KO_Effector_Genes_and_VFDB_Remodeling.png")
if (file.exists(dst_pdf)) unlink(dst_pdf)
if (file.exists(dst_png)) unlink(dst_png)
file.copy(tmp_pdf, dst_pdf, overwrite = TRUE)
file.copy(tmp_png, dst_png, overwrite = TRUE)
cat("   Saved Fig1_KO_Effector_Genes_and_VFDB_Remodeling.{pdf,png}\n")

# Copy Fig1 PNG to artifact directory for embedding & inspection
art_dir <- "/Users/qwang/.gemini/antigravity/brain/f4a5aa4d-f3c0-4664-93c5-ca96cdaec68b"
if (dir.exists(art_dir)) {
  file.copy(dst_png,
            file.path(art_dir, "Fig1_KO_Effector_Genes_and_VFDB_Remodeling.png"), overwrite = TRUE)
}

# ==============================================================================
# 9. Save ComprehensiveRDS & Master Excel Workbooks (Table S1 Complete + Table S4)
# ==============================================================================
cat("9. Saving RDS results & publication Excel workbooks...\n")

# Cohort-level QA summary table (by Study x Clinical_State + deduplicated 251 unique libraries)
fmt_qa_block <- function(dt_sub, study_lbl, cs_lbl, state_lbl, batch_lbl, bioproj_lbl, show_total = FALSE) {
  raw_str <- sprintf("%.2f +/- %.2f", mean(dt_sub$Raw_Data_Gbp, na.rm = TRUE), sd(dt_sub$Raw_Data_Gbp, na.rm = TRUE))
  cln_str <- sprintf("%.2f +/- %.2f", mean(dt_sub$Clean_Data_Gbp, na.rm = TRUE), sd(dt_sub$Clean_Data_Gbp, na.rm = TRUE))
  if (show_total) {
    raw_str <- sprintf("%s (Total: %.2f Tbp)", raw_str, sum(dt_sub$Raw_Data_Gbp, na.rm = TRUE) / 1000)
    cln_str <- sprintf("%s (Total: %.2f Tbp)", cln_str, sum(dt_sub$Clean_Data_Gbp, na.rm = TRUE) / 1000)
  }
  data.table(
    Study                  = study_lbl,
    Clinical_State         = cs_lbl,
    State_Label            = state_lbl,
    Pipeline_Batch         = batch_lbl,
    BioProject_Accession   = bioproj_lbl,
    N_Pipeline_Profiles    = nrow(dt_sub),
    N_Unique_Libraries     = sum(dt_sub$Primary_Unique_251),
    Raw_Data_Gbp_MeanSD    = raw_str,
    Clean_Data_Gbp_MeanSD  = cln_str,
    Clean_Q20_pct_MeanSD   = sprintf("%.2f +/- %.2f", mean(dt_sub$Clean_Q20_pct, na.rm = TRUE), sd(dt_sub$Clean_Q20_pct, na.rm = TRUE)),
    Clean_Q30_pct_MeanSD   = sprintf("%.2f +/- %.2f", mean(dt_sub$Clean_Q30_pct, na.rm = TRUE), sd(dt_sub$Clean_Q30_pct, na.rm = TRUE)),
    Clean_GC_pct_MeanSD    = sprintf("%.2f +/- %.2f", mean(dt_sub$Clean_GC_pct, na.rm = TRUE), sd(dt_sub$Clean_GC_pct, na.rm = TRUE)),
    Host_DNA_pct_MeanSD    = ifelse(all(is.na(dt_sub$Host_DNA_Est_pct)), "78.44% (Cohort total)",
                                    sprintf("%.1f +/- %.1f", mean(dt_sub$Host_DNA_Est_pct, na.rm = TRUE), sd(dt_sub$Host_DNA_Est_pct, na.rm = TRUE))),
    Scaftigs_Count_MeanSD  = sprintf("%.0f +/- %.0f", mean(dt_sub$Scaftigs_Count, na.rm = TRUE), sd(dt_sub$Scaftigs_Count, na.rm = TRUE)),
    Assembly_Mbp_MeanSD    = sprintf("%.1f +/- %.1f", mean(dt_sub$Assembly_Total_Mbp, na.rm = TRUE), sd(dt_sub$Assembly_Total_Mbp, na.rm = TRUE)),
    Scaftigs_N50_bp_MedIQR = sprintf("%.0f (%.0f-%.0f)", median(dt_sub$Scaftigs_N50_bp, na.rm = TRUE),
                                     quantile(dt_sub$Scaftigs_N50_bp, 0.25, na.rm = TRUE), quantile(dt_sub$Scaftigs_N50_bp, 0.75, na.rm = TRUE)),
    Predicted_ORFs_MeanSD  = sprintf("%.0f +/- %.0f", mean(dt_sub$Raw_Gene_Count, na.rm = TRUE), sd(dt_sub$Raw_Gene_Count, na.rm = TRUE))
  )
}

qa_cohort_summary <- rbindlist(list(
  fmt_qa_block(meta_qa[Study == "Study2" & Clinical_State == "H"], "Study2", "H", "Intact Periodontium (Health/Gingivitis)", "NR2018", "PRJNA1160290"),
  fmt_qa_block(meta_qa[Study == "Study1" & Clinical_State == "P"], "Study1 (All 30 Profiles)", "P", "Periodontitis (12 unique + 18 shared with Study 3)", "NR2018", "PRJNA1010809"),
  fmt_qa_block(meta_qa[Study == "Study1" & Primary_Unique_251 == TRUE], "Study1 (Non-Overlapping Unique)", "P", "Periodontitis (Non-overlapping unique libraries)", "NR2018", "PRJNA1010809"),
  fmt_qa_block(meta_qa[Study == "Study3" & Clinical_State == "P"], "Study3", "P", "Periodontitis (Pre-SRP; includes 18 shared with Study 1)", "MicroNR2024", "PRJNA1482867"),
  fmt_qa_block(meta_qa[Study == "Study3" & Clinical_State == "M"], "Study3", "M", "Post-SRP Maintenance (3-4 mo)", "MicroNR2024", "PRJNA1482867"),
  fmt_qa_block(meta_qa[Primary_Unique_251 == TRUE], "All Unique Libraries (Deduplicated)", "H + P + M", "251 Unique Shotgun Metagenomic Libraries (212 Participants)", "NR2018 + MicroNR2024", "PRJNA1010809 / PRJNA1160290 / PRJNA1482867", show_total = TRUE)
))

print(qa_cohort_summary)

# 18-Bridge Replicate Sequencing & Assembly Comparison (Study 1 vs Study 3 on same 18 samples)
br_qa_comp <- merge(
  meta_qa[Study == "Study1" & Is_Bridge_Sample == TRUE,
          .(Sample_ID, S1_Raw_Gbp = Raw_Data_Gbp, S1_Q30_pct = Clean_Q30_pct, S1_GC_pct = Clean_GC_pct,
            S1_N50_bp = Scaftigs_N50_bp, S1_Asm_Mbp = Assembly_Total_Mbp, S1_ORFs = Raw_Gene_Count)],
  meta_qa[Study == "Study3" & Is_Bridge_Sample == TRUE,
          .(Sample_ID, S3_Raw_Gbp = Raw_Data_Gbp, S3_NonHost_Gbp = NonHost_Data_Gbp, S3_HostDNA_pct = Host_DNA_Est_pct,
            S3_Q30_pct = Clean_Q30_pct, S3_GC_pct = Clean_GC_pct,
            S3_N50_bp = Scaftigs_N50_bp, S3_Asm_Mbp = Assembly_Total_Mbp, S3_ORFs = Raw_Gene_Count)],
  by = "Sample_ID"
)
br_qa_comp <- merge(
  br_qa_comp,
  dat$species$diag$per_bridge,
  by = "Sample_ID",
  all.x = TRUE
)
ko_br_dt <- data.table(
  Sample_ID = bridge_ids,
  KO_BC_Before = round(bc_ko_vec_raw, 4),
  KO_BC_InSample_Cal = round(bc_ko_vec_cal, 4),
  KO_BC_LOOCV_Cal = round(bc_ko_vec_loocv, 4)
)
br_qa_comp <- merge(br_qa_comp, ko_br_dt, by = "Sample_ID", all.x = TRUE)
cat(sprintf("   18-Bridge Clean_GC%% reproducibility across Study1 vs Study3 re-sequencing: r=%.3f, p=%.3g\n",
            cor(br_qa_comp$S1_GC_pct, br_qa_comp$S3_GC_pct),
            cor.test(br_qa_comp$S1_GC_pct, br_qa_comp$S3_GC_pct)$p.value))

gene_qa_obj <- list(
  meta_qa           = meta_qa,
  qa_cohort_summary = qa_cohort_summary,
  br_qa_comp        = br_qa_comp,
  s3_pair           = s3_pair,
  gcat_summary      = gcat_summary,
  phy_res           = phy_res$table,
  gen_res           = gen_res$table,
  ko_res            = ko_res,
  ko_bridge_bc      = c(raw = bc_br_ko_raw, cal = bc_br_ko_cal, loocv = bc_br_ko_loocv,
                        med_raw = median(bc_ko_vec_raw), med_cal = median(bc_ko_vec_cal), med_loocv = median(bc_ko_vec_loocv)),
  vf_res            = vf_res,
  qa_tests          = list(
    wt_host = wt_host, wt_nhgb = wt_nhgb, wt_gc = wt_gc,
    wt_n50 = wt_n50, wt_asm = wt_asm, wt_orf = wt_orf,
    cor_gc_act_u = cor_gc_act_u, cor_gc_dys_u = cor_gc_dys_u,
    cor_gc_host_u = cor_gc_host_u, cor_host_bop_3 = cor_host_bop_3,
    cor_host_pd_3 = cor_host_pd_3, cor_host_n50_u = cor_host_n50_u
  )
)
tmp_gqa <- tempfile(fileext = ".rds")
saveRDS(gene_qa_obj, tmp_gqa)
dst_gqa <- file.path(harm_d, "gene_qa_ko_vfdb_results.rds")
if (file.exists(dst_gqa)) unlink(dst_gqa)
file.copy(tmp_gqa, dst_gqa, overwrite = TRUE)

# Style helper for openxlsx
hdr_style <- createStyle(fontColour = "#FFFFFF", fgFill = "#1F4E78", halign = "center", textDecoration = "Bold")

# Save Complete Master Patient Metadata & Per-Sample Sequencing/Assembly QA Workbook
wb1 <- createWorkbook()
addWorksheet(wb1, "Cohort_Sequencing_QA_Summary")
writeData(wb1, "Cohort_Sequencing_QA_Summary", qa_cohort_summary, headerStyle = hdr_style)
addWorksheet(wb1, "Unique_251_Libraries_Meta_QA")
writeData(wb1, "Unique_251_Libraries_Meta_QA", meta_u_qa, headerStyle = hdr_style)
addWorksheet(wb1, "All_269_Pipeline_Profiles_QA")
writeData(wb1, "All_269_Pipeline_Profiles_QA", meta_qa, headerStyle = hdr_style)
addWorksheet(wb1, "Bridge_18_CrossPipeline_QA")
writeData(wb1, "Bridge_18_CrossPipeline_QA", br_qa_comp, headerStyle = hdr_style)
addWorksheet(wb1, "NCBI_Species_Synonyms_17")
writeData(wb1, "NCBI_Species_Synonyms_17", dat$synonyms, headerStyle = hdr_style)

# Complete-case paired clinical changes in Study 3 (M vs P)
s3_clin_p <- meta_u_qa[Study == "Study3" & Clinical_State == "P"][order(Subject_ID)]
s3_clin_m <- meta_u_qa[Study == "Study3" & Clinical_State == "M"][order(Subject_ID)]
paired_clin_s3_tab <- rbindlist(lapply(list(
  c("PD_sampled_mm", "Sampled Pocket Depth (PD, mm)"),
  c("CAL_sampled_mm", "Sampled Attachment Loss (CAL, mm)"),
  c("BOP_pct", "Bleeding on Probing (BOP, %)"),
  c("PI_pct", "Modified O'Leary Plaque Index (PI, %)"),
  c("Tooth_Count", "Remaining Natural Teeth (n)")
), function(v) {
  xp <- s3_clin_p[[v[1]]]; xm <- s3_clin_m[[v[1]]]
  ok <- !is.na(xp) & !is.na(xm)
  d  <- xm[ok] - xp[ok]
  wt_p <- if (all(d == 0)) NA_real_ else suppressWarnings(wilcox.test(xm[ok], xp[ok], paired = TRUE)$p.value)
  tt_p <- if (all(d == 0)) NA_real_ else t.test(xm[ok], xp[ok], paired = TRUE)$p.value
  data.table(
    Clinical_Parameter = v[2],
    Complete_Pairs_N = sum(ok),
    Baseline_P_Mean_SD = sprintf("%.2f ± %.2f", mean(xp[ok]), sd(xp[ok])),
    Post_SRP_M_Mean_SD = sprintf("%.2f ± %.2f", mean(xm[ok]), sd(xm[ok])),
    Paired_Delta_Mean_SD = sprintf("%+.2f ± %.2f", mean(d), sd(d)),
    Baseline_P_Median_IQR = sprintf("%.2f (%.2f–%.2f)", median(xp[ok]), quantile(xp[ok], 0.25), quantile(xp[ok], 0.75)),
    Post_SRP_M_Median_IQR = sprintf("%.2f (%.2f–%.2f)", median(xm[ok]), quantile(xm[ok], 0.25), quantile(xm[ok], 0.75)),
    Paired_Delta_Median_IQR = sprintf("%+.2f (%+.2f to %+.2f)", median(d), quantile(d, 0.25), quantile(d, 0.75)),
    Paired_Wilcoxon_P = signif(wt_p, 4),
    Paired_t_Test_P = signif(tt_p, 4)
  )
}))
addWorksheet(wb1, "Paired_Clinical_Changes_S3")
writeData(wb1, "Paired_Clinical_Changes_S3", paired_clin_s3_tab, headerStyle = hdr_style)
tmp_s1 <- tempfile(fileext = ".xlsx")
saveWorkbook(wb1, tmp_s1, overwrite = TRUE)
dst_s1 <- file.path(tab_dir, "Table_S1_Complete_Patient_Metadata_and_Sequencing_QA.xlsx")
if (file.exists(dst_s1)) unlink(dst_s1)
file.copy(tmp_s1, dst_s1, overwrite = TRUE)

# Save Gene Catalog, Phylum, Genus, Individual KO Orthologs & VFDB Workbook
wb4 <- createWorkbook()
addWorksheet(wb4, "Gene_Catalog_Architecture")
writeData(wb4, "Gene_Catalog_Architecture", gcat_summary, headerStyle = hdr_style)
addWorksheet(wb4, "Phylum_Trajectories")
writeData(wb4, "Phylum_Trajectories", phy_res$table, headerStyle = hdr_style)
addWorksheet(wb4, "Genus_Trajectories_All")
writeData(wb4, "Genus_Trajectories_All", gen_res$table, headerStyle = hdr_style)
addWorksheet(wb4, "KEGG_KO_Effectors_All_5078")
writeData(wb4, "KEGG_KO_Effectors_All_5078", ko_res, headerStyle = hdr_style)
addWorksheet(wb4, "Study3_Paired_VFDB_Remodeling")
writeData(wb4, "Study3_Paired_VFDB_Remodeling", vf_res, headerStyle = hdr_style)
tmp_s4 <- tempfile(fileext = ".xlsx")
saveWorkbook(wb4, tmp_s4, overwrite = TRUE)
dst_s4 <- file.path(tab_dir, "Table_S3_Gene_Catalog_KO_Orthologs_Phylum_Genus_and_VFDB.xlsx")
if (file.exists(dst_s4)) unlink(dst_s4)
file.copy(tmp_s4, dst_s4, overwrite = TRUE)

cat("ALL DONE! 05_gene_qa_ko_vfdb_analysis.R completed successfully.\n")