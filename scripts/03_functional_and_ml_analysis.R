#!/usr/bin/env Rscript
# ==============================================================================
# 03_functional_and_ml_analysis.R
# Functional Remodeling (CAZy, KEGG, eggNOG, Resistome) & ML Dysbiosis Scoring
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(glmnet)
  library(pROC)
  library(openxlsx)
})

ws  <- "/Users/qwang/Library/CloudStorage/OneDrive-MeharryMedicalCollege/Publications/Genomics/Metagenomics4"
dat <- readRDS(file.path(ws, "data_harmonized/harmonized_meta_analysis_data.rds"))
out <- file.path(ws, "data_harmonized")
tab_dir <- file.path(ws, "tables")

meta <- copy(dat$meta)
meta[, Clinical_State := factor(Clinical_State, levels = c("H", "P", "M"))]
meta[, Pipeline_Batch := factor(Pipeline_Batch, levels = c("NR2018", "MicroNR2024"))]
meta[, Race := factor(Race, levels = c("CA", "AA", "HA"))]
meta[, Sex  := factor(Sex, levels = c("Female", "Male"))]
meta_u <- meta[Primary_Unique_251 == TRUE]

# ------------------------------------------------------------------------------
# 1. Generic Mixed-Effects Functional Differential Analysis Helper
# ------------------------------------------------------------------------------
run_func_limma <- function(cal_obj, db_name, min_mean = 0) {
  tss_u <- cal_obj$tss_cal[, meta_u$Profile_ID, drop = FALSE]
  keep  <- rownames(tss_u)[rowMeans(tss_u) >= min_mean]
  clr_m <- cal_obj$clr_unadj[keep, meta$Profile_ID, drop = FALSE]
  
  design <- model.matrix(~ 0 + Clinical_State + Pipeline_Batch, data = meta)
  colnames(design) <- sub("^Clinical_State", "", colnames(design))
  corfit <- duplicateCorrelation(clr_m, design, block = meta$Subject_ID)
  fit <- lmFit(clr_m, design, block = meta$Subject_ID, correlation = corfit$consensus.correlation)
  cm  <- makeContrasts(P_vs_H = P - H, M_vs_P = M - P, M_vs_H = M - H, levels = design)
  fit2 <- eBayes(contrasts.fit(fit, cm), robust = TRUE)
  
  t_PH <- as.data.table(topTable(fit2, coef = "P_vs_H", number = Inf, sort.by = "none"), keep.rownames = "Feature")
  t_MP <- as.data.table(topTable(fit2, coef = "M_vs_P", number = Inf, sort.by = "none"), keep.rownames = "Feature")
  t_MH <- as.data.table(topTable(fit2, coef = "M_vs_H", number = Inf, sort.by = "none"), keep.rownames = "Feature")
  
  # Covariate-adjusted model (Age + Sex + Race + Batch)
  ix_c <- which(!is.na(meta$Age) & !is.na(meta$Sex) & !is.na(meta$Race))
  des_c <- model.matrix(~ 0 + Clinical_State + Pipeline_Batch + Age + Sex + Race, data = meta[ix_c])
  colnames(des_c) <- make.names(sub("^Clinical_State", "", colnames(des_c)))
  cf_c <- duplicateCorrelation(clr_m[, ix_c, drop = FALSE], des_c, block = meta$Subject_ID[ix_c])
  fit_c <- eBayes(contrasts.fit(
    lmFit(clr_m[, ix_c, drop = FALSE], des_c, block = meta$Subject_ID[ix_c], correlation = cf_c$consensus.correlation),
    makeContrasts(P_vs_H = P - H, M_vs_P = M - P, M_vs_H = M - H, levels = des_c)
  ), robust = TRUE)
  c_PH <- as.data.table(topTable(fit_c, coef = "P_vs_H", number = Inf, sort.by = "none"), keep.rownames = "Feature")
  c_MP <- as.data.table(topTable(fit_c, coef = "M_vs_P", number = Inf, sort.by = "none"), keep.rownames = "Feature")
  c_MH <- as.data.table(topTable(fit_c, coef = "M_vs_H", number = Inf, sort.by = "none"), keep.rownames = "Feature")
  
  means_st <- sapply(c("H", "P", "M"), function(st) rowMeans(tss_u[keep, meta_u$Clinical_State == st, drop = FALSE]))
  
  res <- data.table(
    Database = db_name,
    Feature  = keep,
    Mean_H_pct = round(100 * means_st[, "H"], 4),
    Mean_P_pct = round(100 * means_st[, "P"], 4),
    Mean_M_pct = round(100 * means_st[, "M"], 4),
    log2FC_P_vs_H = t_PH$logFC / log(2),
    P_P_vs_H      = t_PH$P.Value,
    FDR_P_vs_H    = t_PH$adj.P.Val,
    log2FC_M_vs_P = t_MP$logFC / log(2),
    P_M_vs_P      = t_MP$P.Value,
    FDR_M_vs_P    = t_MP$adj.P.Val,
    log2FC_M_vs_H = t_MH$logFC / log(2),
    P_M_vs_H      = t_MH$P.Value,
    FDR_M_vs_H    = t_MH$adj.P.Val,
    Adj_FDR_P_vs_H = c_PH$adj.P.Val,
    Adj_FDR_M_vs_P = c_MP$adj.P.Val,
    Adj_FDR_M_vs_H = c_MH$adj.P.Val
  )
  
  res[, Functional_Archetype := fcase(
    FDR_P_vs_H < 0.05 & log2FC_P_vs_H > 0 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P < 0 & FDR_M_vs_H >= 0.05,
      "1a. Disease-Enriched & Fully Normalized by SRP",
    FDR_P_vs_H < 0.05 & log2FC_P_vs_H > 0 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P < 0 & FDR_M_vs_H < 0.05 & log2FC_M_vs_H > 0,
      "1b. Disease-Enriched & Partially Resolved",
    FDR_P_vs_H < 0.05 & log2FC_P_vs_H > 0 & (FDR_M_vs_P >= 0.05 | log2FC_M_vs_P >= 0) & FDR_M_vs_H < 0.05 & log2FC_M_vs_H > 0,
      "2. Persistent Disease Function (Post-SRP Scar)",
    FDR_P_vs_H < 0.05 & log2FC_P_vs_H < 0 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P > 0,
      "3. Recovered Health-Associated Function",
    FDR_P_vs_H < 0.05 & log2FC_P_vs_H < 0 & (FDR_M_vs_P >= 0.05 | log2FC_M_vs_P <= 0) & FDR_M_vs_H < 0.05 & log2FC_M_vs_H < 0,
      "4. Unrecovered Health-Associated Function",
    FDR_P_vs_H >= 0.05 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P > 0,
      "5a. SRP-Induced Remodeling Function",
    FDR_P_vs_H >= 0.05 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P < 0,
      "5b. SRP-Suppressed Function",
    default = "6. Conserved / Stable"
  )]
  res
}

cat("1. Running Mixed-Effects Functional Remodeling Analyses (CAZy, Prokaryotic KEGG, eggNOG)...\n")
# Attach human-readable Description to KEGG Level 3 & CAZy Family first so we can filter out eukaryotic-only KEGG maps
read_desc_map <- function(fp) {
  con <- file(fp, "r"); hdr <- strsplit(readLines(con, n=1), "\t", fixed=TRUE)[[1]]; close(con)
  dt <- fread(fp, sep="\t", header=FALSE, skip=1, quote="")
  if (ncol(dt) == length(hdr)+1) setnames(dt, c(hdr, "Description")) else setnames(dt, hdr)
  unique(dt[, .(Feature = dt[[1]], Description = dt[["Description"]])], by = "Feature")
}
kegg3_desc <- read_desc_map(file.path(ws, "data_raw/study3/kegg_relative_level3.xls"))
cazy2_desc <- read_desc_map(file.path(ws, "data_raw/study3/cazy_relative_level2.xls"))

# Retain strictly prokaryotic metabolic, genetic, environmental, cellular, and antimicrobial-resistance KEGG pathways (exclude Eukaryotic Organismal Systems, Human Disease maps such as Cancer/Addiction/Tuberculosis, and industrial xenobiotic maps)
is_prok_kegg <- function(desc_vec) {
  is_amr <- grepl("^Human Diseases;\\s*Drug resistance: antimicrobial", desc_vec)
  is_euk <- grepl("^(Organismal Systems;|Human Diseases;)", desc_vec)
  is_xen <- grepl("(Atrazine|Chlorocyclohexane|Chloroalkane|Dioxin|Xylene|DDT|Bisphenol|Nitrotoluene|Ethylbenzene|Styrene|Caprolactam|Fluorobenzoate)", desc_vec)
  (is_amr | !is_euk) & !is_xen
}

kegg2_keep_ids <- rownames(dat$kegg_l2$tss_cal)[is_prok_kegg(rownames(dat$kegg_l2$tss_cal))]
kegg3_prok_map <- kegg3_desc[is_prok_kegg(Description)]
kegg3_keep_ids <- intersect(rownames(dat$kegg_l3$tss_cal), kegg3_prok_map$Feature)

subset_cal_obj <- function(cal_obj, keep_rows) {
  list(
    tss_unadj = cal_obj$tss_unadj[keep_rows, , drop = FALSE],
    clr_unadj = cal_obj$clr_unadj[keep_rows, , drop = FALSE],
    tss_cal   = cal_obj$tss_cal[keep_rows, , drop = FALSE],
    clr_cal   = cal_obj$clr_cal[keep_rows, , drop = FALSE]
  )
}
kegg_l2_prok <- subset_cal_obj(dat$kegg_l2, kegg2_keep_ids)
kegg_l3_prok <- subset_cal_obj(dat$kegg_l3, kegg3_keep_ids)
cat(sprintf("   Retained %d prokaryotic KEGG Level-2 categories and %d prokaryotic KEGG Level-3 pathways\n",
            length(kegg2_keep_ids), length(kegg3_keep_ids)))

res_cazy1  <- run_func_limma(dat$cazy_l1, "CAZy_Class", min_mean = 0)
res_cazy2  <- run_func_limma(dat$cazy_l2, "CAZy_Family", min_mean = 5e-5)
res_cazyec <- run_func_limma(dat$cazy_ec, "CAZy_EC", min_mean = 5e-5)
res_kegg2  <- run_func_limma(kegg_l2_prok, "KEGG_Level2", min_mean = 0)
res_kegg3  <- run_func_limma(kegg_l3_prok, "KEGG_Level3", min_mean = 1e-4)
res_eggnog <- run_func_limma(dat$eggnog_l1, "eggNOG_Category", min_mean = 0)

res_kegg3  <- merge(res_kegg3, kegg3_desc, by = "Feature", all.x = TRUE, sort = FALSE)
res_cazy2  <- merge(res_cazy2, cazy2_desc, by = "Feature", all.x = TRUE, sort = FALSE)

cat("\n=== CAZy Level 1 Classes (H -> P -> M) ===\n")
print(res_cazy1[, .(Feature, Mean_H_pct, Mean_P_pct, Mean_M_pct,
                    l2FC_PH = round(log2FC_P_vs_H, 3), FDR_PH = signif(FDR_P_vs_H, 2),
                    l2FC_MP = round(log2FC_M_vs_P, 3), FDR_MP = signif(FDR_M_vs_P, 2),
                    l2FC_MH = round(log2FC_M_vs_H, 3), FDR_MH = signif(FDR_M_vs_H, 2),
                    Functional_Archetype)])

cat("\n=== Top 20 Differentially Remodeled KEGG Level 2 Pathways ===\n")
print(res_kegg2[order(FDR_P_vs_H)][1:20, .(
  Feature, Mean_H_pct, Mean_P_pct, Mean_M_pct,
  l2FC_PH = round(log2FC_P_vs_H, 3), FDR_PH = signif(FDR_P_vs_H, 2),
  l2FC_MP = round(log2FC_M_vs_P, 3), FDR_MP = signif(FDR_M_vs_P, 2),
  l2FC_MH = round(log2FC_M_vs_H, 3), FDR_MH = signif(FDR_M_vs_H, 2),
  Archetype = substr(Functional_Archetype, 1, 35)
)])

cat("\n=== Top 20 Differentially Remodeled KEGG Level 3 Pathways ===\n")
print(res_kegg3[order(FDR_P_vs_H)][1:20, .(
  Feature, Description = substr(Description, 1, 42), Mean_H_pct, Mean_P_pct, Mean_M_pct,
  l2FC_PH = round(log2FC_P_vs_H, 3), FDR_PH = signif(FDR_P_vs_H, 2),
  l2FC_MP = round(log2FC_M_vs_P, 3), FDR_MP = signif(FDR_M_vs_P, 2),
  l2FC_MH = round(log2FC_M_vs_H, 3), FDR_MH = signif(FDR_M_vs_H, 2),
  Archetype = substr(Functional_Archetype, 1, 30)
)])

cat("\n=== CARD Antibiotic Resistance Burden in NR2018 (161 H vs 30 P, & S1 Ratio G1 vs G2) ===\n")
card_m <- dat$card_nr2018
card_rich <- colSums(card_m > 0)
meta_nr18 <- meta[Pipeline_Batch == "NR2018"]
meta_nr18[, CARD_Richness := card_rich[Profile_ID]]
meta_nr18[, CARD_Total_Abund := colSums(card_m)[Profile_ID]]

cat(sprintf("  CARD ARO Richness median: H=%.1f (IQR %.1f-%.1f) vs P=%.1f (IQR %.1f-%.1f), Wilcox p=%.3e\n",
            median(meta_nr18[Clinical_State=="H"]$CARD_Richness),
            quantile(meta_nr18[Clinical_State=="H"]$CARD_Richness, 0.25),
            quantile(meta_nr18[Clinical_State=="H"]$CARD_Richness, 0.75),
            median(meta_nr18[Clinical_State=="P"]$CARD_Richness),
            quantile(meta_nr18[Clinical_State=="P"]$CARD_Richness, 0.25),
            quantile(meta_nr18[Clinical_State=="P"]$CARD_Richness, 0.75),
            wilcox.test(CARD_Richness ~ Clinical_State, data = meta_nr18)$p.value))
cat("  CARD Richness in H by Race (AA/CA/HA):\n")
print(meta_nr18[Clinical_State=="H", .(N=.N, Median_ARGs=median(CARD_Richness), Median_Abund=signif(median(CARD_Total_Abund),4)), by=Race])
cat("  CARD Richness & Abundance in P by Study 1 Ratio Group (G1 <1 vs G2 >100):\n")
print(meta_nr18[Clinical_State=="P", .(N=.N, Median_ARGs=median(CARD_Richness), Median_Abund=signif(median(CARD_Total_Abund),4)), by=S1_Group])

# ------------------------------------------------------------------------------
# 2. Machine Learning Diagnostic Panel & Post-SRP Recovery Probability Scoring
# ------------------------------------------------------------------------------
cat("\n2. Training Bridge-Verified Core Oral Elastic-Net Classifiers (P vs H) & Scoring Post-SRP (M)...\n")
set.seed(202611)

# Helper: Build ubiquitous, bridge-reproducible, location+scale calibrated subcompositional CLR matrix
build_bridge_verified_clr <- function(raw_mat, meta_dt, min_prev_per_study = 0.85,
                                      min_mean_abund = 2e-4, min_bridge_rho = 0.50,
                                      include_regex = NULL, exclude_regex = NULL) {
  s1_ids <- meta_dt[Study == "Study1"]$Profile_ID
  s2_ids <- meta_dt[Study == "Study2"]$Profile_ID
  s3_ids <- meta_dt[Study == "Study3"]$Profile_ID
  u_ids  <- meta_dt[Primary_Unique_251 == TRUE]$Profile_ID

  # TSS normalize within shared matrix
  tss <- sweep(raw_mat, 2, colSums(raw_mat), "/")
  prev1 <- rowMeans(raw_mat[, s1_ids, drop = FALSE] > 0)
  prev2 <- rowMeans(raw_mat[, s2_ids, drop = FALSE] > 0)
  prev3 <- rowMeans(raw_mat[, s3_ids, drop = FALSE] > 0)
  mean_u <- rowMeans(tss[, u_ids, drop = FALSE])

  keep <- names(mean_u)[prev1 >= min_prev_per_study &
                        prev2 >= min_prev_per_study &
                        prev3 >= min_prev_per_study &
                        mean_u >= min_mean_abund]
  if (!is.null(include_regex)) {
    keep <- keep[grepl(include_regex, keep)]
  }
  if (!is.null(exclude_regex)) {
    keep <- keep[!grepl(exclude_regex, keep)]
  }

  # Subcompositional CLR strictly over ubiquitous core features
  sub_tss <- sweep(tss[keep, , drop = FALSE], 2, colSums(tss[keep, , drop = FALSE]), "/")
  pseudo  <- 1e-6
  lmat    <- log(sub_tss + pseudo)
  clr_sub <- sweep(lmat, 2, colMeans(lmat), "-")

  # 18-sample technical bridge location + scale calibration & reproducibility filter
  br_s1 <- meta_dt[Study == "Study1" & Is_Bridge_Sample == TRUE][order(Sample_ID)]$Profile_ID
  br_s3 <- meta_dt[Study == "Study3" & Is_Bridge_Sample == TRUE][order(Sample_ID)]$Profile_ID

  br_rho <- sapply(keep, function(f) {
    suppressWarnings(cor(clr_sub[f, br_s1], clr_sub[f, br_s3], method = "spearman"))
  })
  keep_rep <- keep[!is.na(br_rho) & br_rho >= min_bridge_rho]

  # Recompute subcompositional CLR on reproducible core set & apply location + scale bridge alignment
  sub_tss2 <- sweep(tss[keep_rep, , drop = FALSE], 2, colSums(tss[keep_rep, , drop = FALSE]), "/")
  lmat2    <- log(sub_tss2 + pseudo)
  clr2     <- sweep(lmat2, 2, colMeans(lmat2), "-")

  mu1 <- rowMeans(clr2[, br_s1, drop = FALSE])
  mu3 <- rowMeans(clr2[, br_s3, drop = FALSE])
  sd1 <- apply(clr2[, br_s1, drop = FALSE], 1, sd)
  sd3 <- apply(clr2[, br_s3, drop = FALSE], 1, sd)
  scale_ratio <- ifelse(sd3 > 1e-6 & sd1 > 1e-6, sd1 / sd3, 1.0)
  # Cap extreme scale ratios for stability
  scale_ratio <- pmin(pmax(scale_ratio, 0.5), 2.0)

  clr_ls <- clr2
  m24_cols <- meta_dt[Pipeline_Batch == "MicroNR2024"]$Profile_ID
  for (col_id in m24_cols) {
    clr_ls[, col_id] <- mu1 + (clr2[, col_id] - mu3) * scale_ratio
  }

  list(clr = clr_ls, features = keep_rep, bridge_rho = br_rho[keep_rep])
}

# Canonical Human Oral Microbiome (eHOMD) bacterial genera + named species filter
homd_oral_genera <- paste0("^(", paste(c(
  "Porphyromonas", "Tannerella", "Treponema", "Filifactor", "Desulfobulbus",
  "Prevotella", "Segatella", "Hoylesella", "Alloprevotella", "Fusobacterium",
  "Leptotrichia", "Pseudoleptotrichia", "Streptococcus", "Actinomyces",
  "Schaalia", "Pauljensenia", "Rothia", "Corynebacterium", "Veillonella",
  "Neisseria", "Haemophilus", "Aggregatibacter", "Capnocytophaga", "Campylobacter",
  "Eikenella", "Kingella", "Cardiobacterium", "Selenomonas", "Centipeda",
  "Dialister", "Megasphaera", "Parvimonas", "Peptostreptococcus", "Peptococcus",
  "Mogibacterium", "Slackia", "Eggerthella", "Olsenella", "Atopobium",
  "Lancefieldella", "Solobacterium", "Bulleidia", "Eubacterium",
  "Lachnoanaerobaculum", "Oribacterium", "Stomatobaculum", "Catonella",
  "Johnsonella", "Shuttleworthia", "Gemella", "Granulicatella", "Abiotrophia",
  "Fretibacterium", "Lautropia", "Bergeyella", "Anaeroglobus", "Scardovia",
  "Bifidobacterium", "Pseudopropionibacterium", "Arachnia"
), collapse = "|"), ")\\s+[a-z]+$")

bv_sp <- build_bridge_verified_clr(
  dat$species$tss_unadj, meta,
  min_prev_per_study = 0.85, min_mean_abund = 3e-4, min_bridge_rho = 0.50,
  include_regex = homd_oral_genera, exclude_regex = "\\bsp\\."
)
bv_cazy <- build_bridge_verified_clr(
  dat$cazy_l2$tss_unadj, meta,
  min_prev_per_study = 0.90, min_mean_abund = 3e-4, min_bridge_rho = 0.50
)
bv_kegg <- build_bridge_verified_clr(
  kegg_l3_prok$tss_unadj, meta,
  min_prev_per_study = 0.90, min_mean_abund = 5e-4, min_bridge_rho = 0.50
)

cat(sprintf("  Bridge-verified ubiquitous core features: %d Species (median bridge rho=%.2f), %d CAZy families, %d KEGG L3 pathways\n",
            length(bv_sp$features), median(bv_sp$bridge_rho),
            length(bv_cazy$features), length(bv_kegg$features)))

X_sp_all <- t(bv_sp$clr)
X_fn_all <- cbind(
  {m <- t(bv_cazy$clr); colnames(m) <- paste0("CAZy:", colnames(m)); m},
  {m <- t(bv_kegg$clr); colnames(m) <- paste0("KEGG:", colnames(m)); m}
)
X_cb_all <- cbind(
  {m <- X_sp_all; colnames(m) <- paste0("Sp:", colnames(m)); m},
  X_fn_all
)

X_sp   <- X_sp_all[meta_u$Profile_ID, , drop = FALSE]
X_func <- X_fn_all[meta_u$Profile_ID, , drop = FALSE]
X_comb <- X_cb_all[meta_u$Profile_ID, , drop = FALSE]

hp_idx <- which(meta_u$Clinical_State %in% c("H", "P"))
m_idx  <- which(meta_u$Clinical_State == "M")
y_hp   <- as.integer(meta_u$Clinical_State[hp_idx] == "P") # 1 = Periodontitis, 0 = Health

br_s1_ids <- meta[Study == "Study1" & Is_Bridge_Sample == TRUE][order(Sample_ID)]$Profile_ID
br_s3_ids <- meta[Study == "Study3" & Is_Bridge_Sample == TRUE][order(Sample_ID)]$Profile_ID

pick_sparse_lambda <- function(cv_obj, max_feats = 20) {
  lam_1se <- cv_obj$lambda.1se
  ok <- which(cv_obj$nzero <= max_feats & cv_obj$nzero >= 3)
  if (length(ok) == 0) return(lam_1se)
  max(lam_1se, min(cv_obj$lambda[ok]))
}

eval_enet_cv <- function(X_u, X_full, label, alpha_val = 0.8, max_feats = 20, nfolds = 10, nrep = 5) {
  X_tr <- scale(X_u[hp_idx, ])
  ctr  <- attr(X_tr, "scaled:center")
  scl  <- attr(X_tr, "scaled:scale")
  X_m  <- scale(X_u[m_idx, ], center = ctr, scale = scl)

  # Stratified repeated 10-fold out-of-fold predictions for unbiased AUC on H vs P
  oof_probs <- matrix(NA_real_, nrow = length(y_hp), ncol = nrep)
  idx0 <- which(y_hp == 0); idx1 <- which(y_hp == 1)
  for (r in seq_len(nrep)) {
    set.seed(1000 + r)
    foldid <- integer(length(y_hp))
    foldid[idx0] <- sample(rep(seq_len(nfolds), length.out = length(idx0)))
    foldid[idx1] <- sample(rep(seq_len(nfolds), length.out = length(idx1)))
    for (k in seq_len(nfolds)) {
      tr_k <- which(foldid != k); te_k <- which(foldid == k)
      cv_fit <- cv.glmnet(X_tr[tr_k, ], y_hp[tr_k], family = "binomial", alpha = alpha_val, nfolds = 5)
      s_use  <- pick_sparse_lambda(cv_fit, max_feats = max_feats)
      oof_probs[te_k, r] <- as.numeric(predict(cv_fit, newx = X_tr[te_k, ], s = s_use, type = "response"))
    }
  }
  mean_oof <- rowMeans(oof_probs)
  roc_obj  <- roc(y_hp, mean_oof, quiet = TRUE, direction = "<")
  ci_auc   <- as.numeric(ci.auc(roc_obj))

  # Fit final regularized model on all H+P using sparse lambda to project held-out Post-SRP (M) samples
  set.seed(2026)
  final_cv <- cv.glmnet(X_tr, y_hp, family = "binomial", alpha = alpha_val, nfolds = 10)
  s_fin    <- pick_sparse_lambda(final_cv, max_feats = max_feats)
  prob_M   <- as.numeric(predict(final_cv, newx = X_m, s = s_fin, type = "response"))

  # Verify Bridge Replicate Prediction Concordance (S1 NR2018 vs S3 MicroNR2024 on identical 18 samples)
  X_br1 <- scale(X_full[br_s1_ids, , drop = FALSE], center = ctr, scale = scl)
  X_br3 <- scale(X_full[br_s3_ids, , drop = FALSE], center = ctr, scale = scl)
  p_br1 <- as.numeric(predict(final_cv, newx = X_br1, s = s_fin, type = "response"))
  p_br3 <- as.numeric(predict(final_cv, newx = X_br3, s = s_fin, type = "response"))
  br_cor <- cor(p_br1, p_br3, method = "pearson")
  br_mad <- median(abs(p_br1 - p_br3))

  coefs <- as.matrix(coef(final_cv, s = s_fin))
  nz    <- data.table(Feature = rownames(coefs)[-1], Weight = as.numeric(coefs[-1, 1]))[Weight != 0][order(-abs(Weight))]

  list(
    summary = data.table(
      Model = label,
      N_Selected_Features = nrow(nz),
      OOF_AUC = round(ci_auc[2], 4),
      AUC_95CI_Low  = round(ci_auc[1], 4),
      AUC_95CI_High = round(ci_auc[3], 4),
      Median_Prob_H = round(median(mean_oof[y_hp == 0]), 3),
      Median_Prob_P = round(median(mean_oof[y_hp == 1]), 3),
      Median_Prob_M = round(median(prob_M), 3),
      Pct_M_Classified_Healthy = round(100 * mean(prob_M < 0.5), 1),
      Bridge18_Pearson_r = round(br_cor, 3),
      Bridge18_Median_AbsDiff = round(br_mad, 3)
    ),
    oof_hp = mean_oof,
    prob_M = prob_M,
    features = nz,
    roc = roc_obj,
    bridge_preds = data.table(Sample_ID = sub("^S1_", "", br_s1_ids), Prob_NR2018 = p_br1, Prob_MicroNR2024 = p_br3)
  )
}

ml_sp   <- eval_enet_cv(X_sp,   X_sp_all, "Taxonomic (Core eHOMD Oral Species CLR)")
ml_func <- eval_enet_cv(X_func, X_fn_all, "Functional (Prokaryotic CAZy + KEGG CLR)")
ml_comb <- eval_enet_cv(X_comb, X_cb_all, "Integrated Multi-Modal (Oral Species + Function)")

# Strict Cross-Study & Cross-Pipeline Transfer Validation!
# Train strictly on NR2018 (Study 1 P [n=30] + 50% Study 2 H [n=80])
# Test strictly on independent Study 3 non-bridge P [n=21, MicroNR2024] + held-out 50% Study 2 H [n=81, NR2018]!
set.seed(99)
s2_all_ids   <- meta[Study == "Study2"]$Profile_ID
s2_tr_ids    <- sample(s2_all_ids, 80)
s2_te_ids    <- setdiff(s2_all_ids, s2_tr_ids)
s1_all_ids   <- meta[Study == "Study1"]$Profile_ID # all 30 NR2018 P
s3_onlyP_ids <- meta[Study == "Study3" & Clinical_State == "P" & !Is_Bridge_Sample]$Profile_ID # 21 independent Study 3 P
s3_allM_ids  <- meta[Study == "Study3" & Clinical_State == "M"]$Profile_ID # 39 Study 3 M

tr_cs_ids <- c(s2_tr_ids, s1_all_ids)
te_cs_ids <- c(s2_te_ids, s3_onlyP_ids)
y_tr_cs   <- as.integer(meta[match(tr_cs_ids, Profile_ID)]$Clinical_State == "P")
y_te_cs   <- as.integer(meta[match(te_cs_ids, Profile_ID)]$Clinical_State == "P")

X_cs_tr <- scale(X_cb_all[tr_cs_ids, , drop = FALSE])
X_cs_te <- scale(X_cb_all[te_cs_ids, , drop = FALSE],
                 center = attr(X_cs_tr, "scaled:center"), scale = attr(X_cs_tr, "scaled:scale"))
X_cs_m  <- scale(X_cb_all[s3_allM_ids, , drop = FALSE],
                 center = attr(X_cs_tr, "scaled:center"), scale = attr(X_cs_tr, "scaled:scale"))
set.seed(2026)
cv_cs   <- cv.glmnet(X_cs_tr, y_tr_cs, family = "binomial", alpha = 0.8, nfolds = 10)
s_cs    <- pick_sparse_lambda(cv_cs, max_feats = 20)
p_cs_te <- as.numeric(predict(cv_cs, newx = X_cs_te, s = s_cs, type = "response"))
p_cs_m  <- as.numeric(predict(cv_cs, newx = X_cs_m,  s = s_cs, type = "response"))
roc_cs  <- roc(y_te_cs, p_cs_te, quiet = TRUE, direction = "<")
ci_cs   <- as.numeric(ci.auc(roc_cs))

ml_summary <- rbindlist(list(
  ml_sp$summary,
  ml_func$summary,
  ml_comb$summary,
  data.table(
    Model = "Cross-Study Transfer (Train NR2018 S1+S2 -> Test Independent S3 P + Held-out S2 H)",
    N_Selected_Features = sum(as.numeric(coef(cv_cs, s = s_cs)[-1, 1]) != 0),
    OOF_AUC = round(ci_cs[2], 4),
    AUC_95CI_Low  = round(ci_cs[1], 4),
    AUC_95CI_High = round(ci_cs[3], 4),
    Median_Prob_H = round(median(p_cs_te[y_te_cs == 0]), 3),
    Median_Prob_P = round(median(p_cs_te[y_te_cs == 1]), 3),
    Median_Prob_M = round(median(p_cs_m), 3),
    Pct_M_Classified_Healthy = round(100 * mean(p_cs_m < 0.5), 1),
    Bridge18_Pearson_r = NA_real_,
    Bridge18_Median_AbsDiff = NA_real_
  )
))

cat("\n=== Machine Learning Diagnostic & Post-SRP Recovery Summary ===\n")
print(ml_summary)

cat("\n=== Top Selected Features in Integrated Multi-Modal Classifier ===\n")
# Annotate KEGG features with human-readable descriptions
comb_feats <- copy(ml_comb$features)
comb_feats[, Raw_ID := sub("^(Sp|CAZy|KEGG):", "", Feature)]
comb_feats <- merge(comb_feats, kegg3_desc[, .(Raw_ID = Feature, KEGG_Desc = Description)], by = "Raw_ID", all.x = TRUE, sort = FALSE)
comb_feats <- comb_feats[order(-abs(Weight))]
ml_comb$features <- comb_feats
print(head(comb_feats[, .(Feature, Weight = round(Weight, 4), KEGG_Desc = substr(KEGG_Desc, 1, 45))], 25))

cat("\n=== Paired ML Dysbiosis Score Shift (Pre-SRP P vs Post-SRP M, n=39) ===\n")
# Attach ML dysbiosis score to meta_u
meta_u[hp_idx, ML_Dysbiosis_Prob_Comb := ml_comb$oof_hp]
meta_u[m_idx,  ML_Dysbiosis_Prob_Comb := ml_comb$prob_M]
meta_u[hp_idx, ML_Dysbiosis_Prob_Sp   := ml_sp$oof_hp]
meta_u[m_idx,  ML_Dysbiosis_Prob_Sp   := ml_sp$prob_M]

s3_p_prob <- meta_u[Study == "Study3" & Clinical_State == "P"][order(Subject_ID)]$ML_Dysbiosis_Prob_Comb
s3_m_prob <- meta_u[Study == "Study3" & Clinical_State == "M"][order(Subject_ID)]$ML_Dysbiosis_Prob_Comb
cat(sprintf("  Study 3 Paired P -> M ML Dysbiosis Prob: Median %.3f -> %.3f, Paired Wilcoxon p = %.3e\n",
            median(s3_p_prob), median(s3_m_prob), wilcox.test(s3_m_prob, s3_p_prob, paired = TRUE)$p.value))

card_summary <- rbindlist(list(
  meta_nr18[, .(
    Stratification = "By Clinical State (NR2018)",
    Group = as.character(Clinical_State),
    N_Samples = .N,
    CARD_ARG_Richness_Median_IQR = sprintf("%.0f (%.0f to %.0f)", median(CARD_Richness, na.rm = TRUE), quantile(CARD_Richness, 0.25, na.rm = TRUE), quantile(CARD_Richness, 0.75, na.rm = TRUE)),
    CARD_Total_RelAbund_Median_IQR = sprintf("%.5f (%.5f to %.5f)", median(CARD_Total_Abund, na.rm = TRUE), quantile(CARD_Total_Abund, 0.25, na.rm = TRUE), quantile(CARD_Total_Abund, 0.75, na.rm = TRUE))
  ), by = Clinical_State][, Clinical_State := NULL],
  meta_nr18[Clinical_State == "H", .(
    Stratification = "Intact Periodontium (H) by Race/Ethnicity",
    Group = as.character(Race),
    N_Samples = .N,
    CARD_ARG_Richness_Median_IQR = sprintf("%.0f (%.0f to %.0f)", median(CARD_Richness, na.rm = TRUE), quantile(CARD_Richness, 0.25, na.rm = TRUE), quantile(CARD_Richness, 0.75, na.rm = TRUE)),
    CARD_Total_RelAbund_Median_IQR = sprintf("%.5f (%.5f to %.5f)", median(CARD_Total_Abund, na.rm = TRUE), quantile(CARD_Total_Abund, 0.25, na.rm = TRUE), quantile(CARD_Total_Abund, 0.75, na.rm = TRUE))
  ), by = Race][, Race := NULL]
))

tmp_rds <- tempfile(fileext = ".rds")
saveRDS(list(
  cazy_l1  = res_cazy1,
  cazy_l2  = res_cazy2,
  cazy_ec  = res_cazyec,
  kegg_l2  = res_kegg2,
  kegg_l3  = res_kegg3,
  eggnog_l1 = res_eggnog,
  meta_nr18_card = meta_nr18,
  card_summary = card_summary,
  ml_summary = ml_summary,
  ml_sp   = ml_sp,
  ml_func = ml_func,
  ml_comb = ml_comb,
  roc_cs  = roc_cs,
  meta_u_ml = meta_u
), tmp_rds)
dst_rds <- file.path(out, "functional_and_ml_results.rds")
if (file.exists(dst_rds)) unlink(dst_rds)
file.copy(tmp_rds, dst_rds, overwrite = TRUE)

tmp_s3 <- tempfile(fileext = ".xlsx")
write.xlsx(list(
  CAZy_Class_Trajectory = res_cazy1,
  CAZy_Family_Trajectory = res_cazy2[order(FDR_P_vs_H)],
  CAZy_EC_Trajectory = res_cazyec[order(FDR_P_vs_H)],
  KEGG_Level2_Trajectory = res_kegg2[order(FDR_P_vs_H)],
  KEGG_Level3_Trajectory = res_kegg3[order(FDR_P_vs_H)],
  eggNOG_Level1_Trajectory = res_eggnog[order(FDR_P_vs_H)],
  CARD_Resistome_Summary = card_summary
), tmp_s3, overwrite = TRUE)
dst_s3 <- file.path(tab_dir, "Table_S4_Functional_and_Resistome_MetaAnalysis.xlsx")
if (file.exists(dst_s3)) unlink(dst_s3)
file.copy(tmp_s3, dst_s3, overwrite = TRUE)

cat("\nSaved functional_and_ml_results.rds and Table_S4_Functional_and_Resistome_MetaAnalysis.xlsx!\n")
