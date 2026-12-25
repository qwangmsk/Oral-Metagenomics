#!/usr/bin/env Rscript
# ==============================================================================
# 02_ecological_and_differential_analysis.R
# Community Ecology (Alpha/Beta/PERMANOVA/Recovery) & Mixed-Effects Taxa Models
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(nlme)
  library(emmeans)
  library(limma)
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

# ------------------------------------------------------------------------------
# 1. Exact Distance, PERMANOVA, and ANOSIM Functions
# ------------------------------------------------------------------------------
bray_curtis_dist <- function(mat_cols_samples) {
  # mat_cols_samples: features x samples (non-negative, columns sum to 1)
  n <- ncol(mat_cols_samples)
  dmat <- matrix(0, n, n, dimnames = list(colnames(mat_cols_samples), colnames(mat_cols_samples)))
  for (j in seq_len(n - 1)) {
    diffs <- abs(mat_cols_samples[, (j + 1):n, drop = FALSE] - mat_cols_samples[, j])
    dmat[(j + 1):n, j] <- 0.5 * colSums(diffs)
    dmat[j, (j + 1):n] <- dmat[(j + 1):n, j]
  }
  as.dist(dmat)
}

permanova_oneway <- function(dist_obj, grp, nperm = 4999, strata = NULL, seed = 42) {
  set.seed(seed)
  D2 <- as.matrix(dist_obj)^2
  n  <- nrow(D2)
  grp <- factor(grp)
  H_cent <- -0.5 * D2
  rm <- rowMeans(H_cent); gm <- mean(H_cent)
  G <- sweep(H_cent, 1, rm, "-")
  G <- sweep(G, 2, rm, "-") + gm
  SS_tot <- sum(diag(G))
  
  calc_ss_among <- function(g) {
    lvls <- levels(g)
    sum(sapply(lvls, function(lv) {
      idx <- which(g == lv)
      if (length(idx) == 0) return(0)
      sum(G[idx, idx]) / length(idx)
    }))
  }
  
  SS_a <- calc_ss_among(grp)
  df_a <- nlevels(grp) - 1
  df_w <- n - nlevels(grp)
  F_obs <- (SS_a / df_a) / ((SS_tot - SS_a) / df_w)
  R2    <- SS_a / SS_tot
  
  F_perm <- numeric(nperm)
  for (b in seq_len(nperm)) {
    if (is.null(strata)) {
      g_p <- grp[sample.int(n)]
    } else {
      # Permute within strata (for paired P vs M!)
      perm_idx <- seq_len(n)
      for (st in unique(strata)) {
        ix <- which(strata == st)
        if (length(ix) > 1) perm_idx[ix] <- ix[sample.int(length(ix))]
      }
      g_p <- grp[perm_idx]
    }
    ss_p <- calc_ss_among(g_p)
    F_perm[b] <- (ss_p / df_a) / ((SS_tot - ss_p) / df_w)
  }
  pval <- (sum(F_perm >= F_obs) + 1) / (nperm + 1)
  data.table(Df = df_a, F_stat = F_obs, R2 = R2, P_value = pval)
}

anosim_test <- function(dist_obj, grp, nperm = 4999, seed = 42) {
  set.seed(seed)
  grp <- factor(grp)
  n <- length(grp)
  r_vec <- rank(as.numeric(dist_obj))
  # Build index pairs matching as.numeric(dist)
  ij <- combn(n, 2)
  same <- grp[ij[1, ]] == grp[ij[2, ]]
  M_pairs <- ncol(ij)
  R_obs <- (mean(r_vec[!same]) - mean(r_vec[same])) / (M_pairs / 2)
  R_perm <- replicate(nperm, {
    gp <- grp[sample.int(n)]
    sm <- gp[ij[1, ]] == gp[ij[2, ]]
    (mean(r_vec[!sm]) - mean(r_vec[sm])) / (M_pairs / 2)
  })
  pval <- (sum(R_perm >= R_obs) + 1) / (nperm + 1)
  data.table(ANOSIM_R = R_obs, P_value = pval)
}

permdisp_test <- function(dist_obj, grp, nperm = 4999, strata = NULL, seed = 42) {
  set.seed(seed)
  grp <- factor(grp)
  n   <- length(grp)
  D2  <- as.matrix(dist_obj)^2
  H_c <- -0.5 * D2
  rm  <- rowMeans(H_c); gm <- mean(H_c)
  G   <- sweep(sweep(H_c, 1, rm, "-"), 2, rm, "-") + gm
  ee  <- eigen(G, symmetric = TRUE)
  pos <- ee$values > 1e-8
  neg <- ee$values < -1e-8
  U_pos <- if (any(pos)) sweep(ee$vectors[, pos, drop = FALSE], 2, sqrt(ee$values[pos]), "*") else matrix(0, n, 0)
  U_neg <- if (any(neg)) sweep(ee$vectors[, neg, drop = FALSE], 2, sqrt(-ee$values[neg]), "*") else matrix(0, n, 0)
  calc_z <- function(g) {
    z <- numeric(n)
    for (lv in levels(g)) {
      ix <- which(g == lv)
      ni <- length(ix)
      if (ni <= 1) { z[ix] <- 0; next }
      d2_pos <- if (ncol(U_pos) > 0) rowSums(sweep(U_pos[ix, , drop = FALSE], 2, colMeans(U_pos[ix, , drop = FALSE]), "-")^2) else 0
      d2_neg <- if (ncol(U_neg) > 0) rowSums(sweep(U_neg[ix, , drop = FALSE], 2, colMeans(U_neg[ix, , drop = FALSE]), "-")^2) else 0
      z[ix] <- sqrt(pmax(0, d2_pos - d2_neg)) * sqrt(ni / (ni - 1))
    }
    z
  }
  f_from_z <- function(z, g) {
    gm_z <- mean(z)
    ss_a <- sum(sapply(levels(g), function(lv) { ix <- which(g == lv); length(ix) * (mean(z[ix]) - gm_z)^2 }))
    ss_w <- sum(sapply(levels(g), function(lv) { ix <- which(g == lv); sum((z[ix] - mean(z[ix]))^2) }))
    (ss_a / (nlevels(g) - 1)) / (ss_w / (n - nlevels(g)))
  }
  z_obs <- calc_z(grp)
  F_obs <- f_from_z(z_obs, grp)
  F_perm <- numeric(nperm)
  for (b in seq_len(nperm)) {
    if (is.null(strata)) {
      gp <- grp[sample.int(n)]
    } else {
      perm_idx <- seq_len(n)
      for (st in unique(strata)) {
        ix <- which(strata == st)
        if (length(ix) > 1) perm_idx[ix] <- ix[sample.int(length(ix))]
      }
      gp <- grp[perm_idx]
    }
    F_perm[b] <- f_from_z(z_obs, gp)
  }
  pval <- (sum(F_perm >= F_obs) + 1) / (nperm + 1)
  grp_means <- paste(sapply(levels(grp), function(lv) sprintf("%s=%.3f", lv, mean(z_obs[grp == lv]))), collapse = ", ")
  data.table(PERMDISP_F = F_obs, PERMDISP_P = pval, Mean_Dist_To_Centroid = grp_means)
}

# ------------------------------------------------------------------------------
# 2. Compute Ordinations (PCoA Bray-Curtis & PCA Aitchison) + Recovery Distance
# ------------------------------------------------------------------------------
cat("1. Computing Beta-Diversity Ordinations, PERMANOVA, and Microbiome Recovery Indices...\n")

# A) All 269 profiles BEFORE vs AFTER bridge calibration (for Figure 1 bridge QC!)
dist_bc_all_raw <- bray_curtis_dist(dat$species$tss_unadj)
dist_bc_all_cal <- bray_curtis_dist(dat$species$tss_cal)

pcoa_all_raw <- cmdscale(dist_bc_all_raw, k = 3, eig = TRUE)
pcoa_all_cal <- cmdscale(dist_bc_all_cal, k = 3, eig = TRUE)

# B) Primary 251 Unique Biological Samples (161 H + 51 unique P + 39 M)
u_idx  <- which(meta$Primary_Unique_251)
meta_u <- meta[u_idx]
sp_u_cal <- dat$species$tss_cal[, meta_u$Profile_ID]
clr_u_cal <- dat$species$clr_cal[, meta_u$Profile_ID]

dist_bc_u <- bray_curtis_dist(sp_u_cal)
pcoa_u    <- cmdscale(dist_bc_u, k = 4, eig = TRUE)
eig_pos   <- pmax(pcoa_u$eig, 0)
var_exp_u <- eig_pos[1:4] / sum(eig_pos)

meta_u[, `:=`(
  PCoA1 = pcoa_u$points[, 1],
  PCoA2 = pcoa_u$points[, 2],
  PCoA3 = pcoa_u$points[, 3]
)]

# Compute Bray-Curtis distance of every sample to the Healthy (H) centroid & Periodontitis (P) centroid!
bc_mat_u <- as.matrix(dist_bc_u)
h_cols   <- which(meta_u$Clinical_State == "H")
p_cols   <- which(meta_u$Clinical_State == "P")

# Mean Bray-Curtis dissimilarity to Healthy reference cohort (D_to_H) and to Untreated Periodontitis (D_to_P)
h_centroid_abund <- rowMeans(sp_u_cal[, h_cols])
p_centroid_abund <- rowMeans(sp_u_cal[, p_cols])

meta_u[, BC_Dist_to_H_Centroid := apply(sp_u_cal, 2, function(x) 0.5 * sum(abs(x - h_centroid_abund)))]
meta_u[, BC_Dist_to_P_Centroid := apply(sp_u_cal, 2, function(x) 0.5 * sum(abs(x - p_centroid_abund)))]
# Microbiome Health-Dysbiosis Axis Score: >0 dysbiotic (closer to P), <0 healthy (closer to H)
meta_u[, Dysbiosis_Axis_BC := BC_Dist_to_H_Centroid - BC_Dist_to_P_Centroid]

# Run PERMANOVA & ANOSIM across contrasts on Unique 251 samples
perm_list <- list()
run_pair_perm <- function(label, sub_cond, use_strata = FALSE) {
  ix <- which(sub_cond)
  sub_d <- as.dist(bc_mat_u[ix, ix])
  st_vec <- if (use_strata) meta_u$Subject_ID[ix] else NULL
  pm <- permanova_oneway(sub_d, droplevels(meta_u$Clinical_State[ix]), nperm = 4999, strata = st_vec)
  an <- anosim_test(sub_d, droplevels(meta_u$Clinical_State[ix]), nperm = 4999)
  pd <- permdisp_test(sub_d, droplevels(meta_u$Clinical_State[ix]), nperm = 4999, strata = st_vec)
  cbind(Contrast = label, N_Samples = length(ix), pm, an[, .(ANOSIM_R, ANOSIM_P = P_value)], pd)
}

perm_list[[1]] <- run_pair_perm("Overall (H vs P vs M)", rep(TRUE, nrow(meta_u)))
perm_list[[2]] <- run_pair_perm("P vs H (All Unique)", meta_u$Clinical_State %in% c("H", "P"))
# Pure same-database NR2018 P vs H check (zero batch difference!)
ix_nr <- which(meta$Pipeline_Batch == "NR2018")
d_nr  <- as.dist(as.matrix(dist_bc_all_raw)[ix_nr, ix_nr])
pm_nr <- permanova_oneway(d_nr, droplevels(meta$Clinical_State[ix_nr]), nperm = 4999)
an_nr <- anosim_test(d_nr, droplevels(meta$Clinical_State[ix_nr]), nperm = 4999)
pd_nr <- permdisp_test(d_nr, droplevels(meta$Clinical_State[ix_nr]), nperm = 4999)
perm_list[[3]] <- cbind(Contrast = "P vs H (Within-NR2018 Exact Sensitivity)", N_Samples = length(ix_nr),
                        pm_nr, an_nr[, .(ANOSIM_R, ANOSIM_P = P_value)], pd_nr)

# Paired M vs P in Study 3 (39 pairs = 78 samples, stratified by Subject_ID!)
perm_list[[4]] <- run_pair_perm("M vs P (Paired Study 3, Stratified)",
                                meta_u$Study == "Study3" & meta_u$Clinical_State %in% c("P", "M"),
                                use_strata = TRUE)
# M vs H (Residual Dysbiosis after SRP!)
perm_list[[5]] <- run_pair_perm("M vs H (Post-SRP vs Intact Periodontium)",
                                meta_u$Clinical_State %in% c("H", "M"))

# Race effect within H and within P/M
ix_h_race <- which(meta_u$Clinical_State == "H" & !is.na(meta_u$Race))
pm_hr <- permanova_oneway(as.dist(bc_mat_u[ix_h_race, ix_h_race]), droplevels(meta_u$Race[ix_h_race]), nperm = 4999)
an_hr <- anosim_test(as.dist(bc_mat_u[ix_h_race, ix_h_race]), droplevels(meta_u$Race[ix_h_race]), nperm = 4999)
pd_hr <- permdisp_test(as.dist(bc_mat_u[ix_h_race, ix_h_race]), droplevels(meta_u$Race[ix_h_race]), nperm = 4999)
perm_list[[6]] <- cbind(Contrast = "Ancestry/Race (AA vs CA vs HA) within H", N_Samples = length(ix_h_race),
                        pm_hr, an_hr[, .(ANOSIM_R, ANOSIM_P = P_value)], pd_hr)

ix_p_race <- which(meta_u$Clinical_State == "P" & !is.na(meta_u$Race))
pm_pr <- permanova_oneway(as.dist(bc_mat_u[ix_p_race, ix_p_race]), droplevels(meta_u$Race[ix_p_race]), nperm = 4999)
an_pr <- anosim_test(as.dist(bc_mat_u[ix_p_race, ix_p_race]), droplevels(meta_u$Race[ix_p_race]), nperm = 4999)
pd_pr <- permdisp_test(as.dist(bc_mat_u[ix_p_race, ix_p_race]), droplevels(meta_u$Race[ix_p_race]), nperm = 4999)
perm_list[[7]] <- cbind(Contrast = "Ancestry/Race (AA vs CA vs HA) within P", N_Samples = length(ix_p_race),
                        pm_pr, an_pr[, .(ANOSIM_R, ANOSIM_P = P_value)], pd_pr)

ix_m_race <- which(meta_u$Clinical_State == "M" & !is.na(meta_u$Race))
pm_mr <- permanova_oneway(as.dist(bc_mat_u[ix_m_race, ix_m_race]), droplevels(meta_u$Race[ix_m_race]), nperm = 4999)
an_mr <- anosim_test(as.dist(bc_mat_u[ix_m_race, ix_m_race]), droplevels(meta_u$Race[ix_m_race]), nperm = 4999)
pd_mr <- permdisp_test(as.dist(bc_mat_u[ix_m_race, ix_m_race]), droplevels(meta_u$Race[ix_m_race]), nperm = 4999)
perm_list[[8]] <- cbind(Contrast = "Ancestry/Race (AA vs CA vs HA) within M", N_Samples = length(ix_m_race),
                        pm_mr, an_mr[, .(ANOSIM_R, ANOSIM_P = P_value)], pd_mr)

# One-specimen-per-participant global 3-state PERMANOVA sensitivity checks (n = 212 independent subjects)
ix_212_m <- which(meta_u$Study != "Study3" | meta_u$Clinical_State == "M")
pm_212_m <- permanova_oneway(as.dist(bc_mat_u[ix_212_m, ix_212_m]), droplevels(meta_u$Clinical_State[ix_212_m]), nperm = 4999)
an_212_m <- anosim_test(as.dist(bc_mat_u[ix_212_m, ix_212_m]), droplevels(meta_u$Clinical_State[ix_212_m]), nperm = 4999)
pd_212_m <- permdisp_test(as.dist(bc_mat_u[ix_212_m, ix_212_m]), droplevels(meta_u$Clinical_State[ix_212_m]), nperm = 4999)
perm_list[[9]] <- cbind(Contrast = "Overall (1 Specimen/Participant: 161 H, 12 S1-P, 39 S3-M)", N_Samples = length(ix_212_m),
                        pm_212_m, an_212_m[, .(ANOSIM_R, ANOSIM_P = P_value)], pd_212_m)

perm_summary <- rbindlist(perm_list)
cat("\n=== Beta-Diversity PERMANOVA & ANOSIM Summary ===\n")
print(perm_summary)

# ------------------------------------------------------------------------------
# 3. Alpha-Diversity, Dysbiosis Index & S. cristatus / P. gingivalis Trajectory
# ------------------------------------------------------------------------------
cat("\n2. Evaluating Alpha Diversity, Dysbiosis Distance, and Sc/Pg Ratio Trajectory...\n")

# Attach Dysbiosis_Axis_BC & BC_Dist_to_H_Centroid for all 269 profiles too
meta[, BC_Dist_to_H_Centroid := apply(dat$species$tss_cal, 2, function(x) 0.5 * sum(abs(x - h_centroid_abund)))]
meta[, BC_Dist_to_P_Centroid := apply(dat$species$tss_cal, 2, function(x) 0.5 * sum(abs(x - p_centroid_abund)))]
meta[, Dysbiosis_Axis_BC := BC_Dist_to_H_Centroid - BC_Dist_to_P_Centroid]

# Leave-One-Participant-Out (LOPO) reference-centroid sensitivity dysbiosis score
sum_H_u <- rowSums(sp_u_cal[, h_cols, drop = FALSE]); n_H_u <- length(h_cols)
sum_P_u <- rowSums(sp_u_cal[, p_cols, drop = FALSE]); n_P_u <- length(p_cols)
calc_lopo_vec <- function(sids, mat_cal) {
  vapply(seq_along(sids), function(i) {
    sid <- sids[i]
    hx <- which(meta_u$Clinical_State == "H" & meta_u$Subject_ID == sid)
    cH <- if (length(hx) > 0) (sum_H_u - rowSums(sp_u_cal[, hx, drop = FALSE])) / (n_H_u - length(hx)) else sum_H_u / n_H_u
    px <- which(meta_u$Clinical_State == "P" & meta_u$Subject_ID == sid)
    cP <- if (length(px) > 0) (sum_P_u - rowSums(sp_u_cal[, px, drop = FALSE])) / (n_P_u - length(px)) else sum_P_u / n_P_u
    xi <- mat_cal[, i]
    0.5 * sum(abs(xi - cH)) - 0.5 * sum(abs(xi - cP))
  }, numeric(1))
}
meta_u[, Dysbiosis_Axis_BC_LOPO := calc_lopo_vec(meta_u$Subject_ID, sp_u_cal)]
meta[,   Dysbiosis_Axis_BC_LOPO := calc_lopo_vec(meta$Subject_ID, dat$species$tss_cal)]

eco_metrics <- c("Species_Richness_Cal", "Shannon_Species_Cal", "Simpson_Species_Cal",
                 "Gene_Count_Cal", "BC_Dist_to_H_Centroid", "Dysbiosis_Axis_BC",
                 "Dysbiosis_Axis_BC_LOPO", "Log2_Sc_Pg_Ratio_Cal")

eco_rows <- list()
for (met in eco_metrics) {
  vals_H <- meta_u[Clinical_State == "H"][[met]]
  vals_P <- meta_u[Clinical_State == "P"][[met]]
  vals_M <- meta_u[Clinical_State == "M"][[met]]
  
  # Paired Study 3 P vs M
  s3_p_sub <- meta_u[Study == "Study3" & Clinical_State == "P"][order(Subject_ID)]
  s3_m_sub <- meta_u[Study == "Study3" & Clinical_State == "M"][order(Subject_ID)]
  stopifnot(all(s3_p_sub$Subject_ID == s3_m_sub$Subject_ID))
  
  w_PH <- suppressWarnings(wilcox.test(vals_P, vals_H))$p.value
  w_MP <- suppressWarnings(wilcox.test(s3_m_sub[[met]], s3_p_sub[[met]], paired = TRUE))$p.value
  w_MH <- suppressWarnings(wilcox.test(vals_M, vals_H))$p.value
  
  # Linear mixed model across all 269 profiles adjusting for Pipeline_Batch + (1|Subject_ID)
  df_tmp <- data.frame(
    y = meta[[met]],
    Clinical_State = meta$Clinical_State,
    Clinical_State_refP = relevel(meta$Clinical_State, ref = "P"),
    Pipeline_Batch = meta$Pipeline_Batch,
    Age = meta$Age,
    Sex = meta$Sex,
    Race = meta$Race,
    Subject_ID = factor(meta$Subject_ID)
  )
  fit_H <- lme(y ~ Clinical_State + Pipeline_Batch, random = ~ 1 | Subject_ID, data = df_tmp, method = "REML", na.action = na.omit)
  fit_P <- lme(y ~ Clinical_State_refP + Pipeline_Batch, random = ~ 1 | Subject_ID, data = df_tmp, method = "REML", na.action = na.omit)
  tt_H  <- summary(fit_H)$tTable
  tt_P  <- summary(fit_P)$tTable
  
  # Also covariate-adjusted LMM (Age + Sex + Race + Pipeline_Batch + (1|Subject_ID))
  df_cov <- df_tmp[complete.cases(df_tmp[, c("y", "Age", "Sex", "Race")]), ]
  fit_adj_H <- lme(y ~ Clinical_State + Pipeline_Batch + Age + Sex + Race, random = ~ 1 | Subject_ID, data = df_cov, method = "REML")
  fit_adj_P <- lme(y ~ Clinical_State_refP + Pipeline_Batch + Age + Sex + Race, random = ~ 1 | Subject_ID, data = df_cov, method = "REML")
  tta_H <- summary(fit_adj_H)$tTable
  tta_P <- summary(fit_adj_P)$tTable
  
  eco_rows[[met]] <- data.table(
    Metric = met,
    H_Median_IQR = sprintf("%.3f (%.3f to %.3f)", median(vals_H), quantile(vals_H, 0.25), quantile(vals_H, 0.75)),
    P_Median_IQR = sprintf("%.3f (%.3f to %.3f)", median(vals_P), quantile(vals_P, 0.25), quantile(vals_P, 0.75)),
    M_Median_IQR = sprintf("%.3f (%.3f to %.3f)", median(vals_M), quantile(vals_M, 0.25), quantile(vals_M, 0.75)),
    Wilcox_P_vs_H = w_PH,
    Wilcox_Paired_M_vs_P = w_MP,
    Wilcox_M_vs_H = w_MH,
    LMM_P_vs_H_p  = tt_H["Clinical_StateP", "p-value"],
    LMM_M_vs_P_p  = tt_P["Clinical_State_refPM", "p-value"],
    LMM_M_vs_H_p  = tt_H["Clinical_StateM", "p-value"],
    AdjLMM_P_vs_H_p = tta_H["Clinical_StateP", "p-value"],
    AdjLMM_M_vs_P_p = tta_P["Clinical_State_refPM", "p-value"],
    AdjLMM_M_vs_H_p = tta_H["Clinical_StateM", "p-value"]
  )
}
eco_summary <- rbindlist(eco_rows)
cat("\n=== Ecological & Diversity Trajectory Summary ===\n")
print(eco_summary[, .(Metric, H_Median_IQR, P_Median_IQR, M_Median_IQR,
                      Wilcox_P_vs_H = signif(Wilcox_P_vs_H, 3),
                      Wilcox_Paired_M_vs_P = signif(Wilcox_Paired_M_vs_P, 3),
                      Wilcox_M_vs_H = signif(Wilcox_M_vs_H, 3),
                      AdjLMM_M_vs_H_p = signif(AdjLMM_M_vs_H_p, 3))])

# ------------------------------------------------------------------------------
# 4. Differential Species Mixed-Effects Modeling & Ecological Archetype Discovery
# ------------------------------------------------------------------------------
cat("\n3. Fitting Mixed-Effects Differential Abundance Models Across Prevalent Oral Species...\n")

# Filter to prevalent species: mean calibrated abundance >= 5e-5 (0.005%) OR >= 1e-4 in any clinical state
sp_cal_u <- dat$species$tss_cal[, meta_u$Profile_ID]
mean_by_state <- sapply(c("H", "P", "M"), function(st) rowMeans(sp_cal_u[, meta_u$Clinical_State == st, drop = FALSE]))
keep_sp <- rownames(sp_cal_u)[rowMeans(sp_cal_u) >= 5e-5 | apply(mean_by_state, 1, max) >= 1.5e-4]
cat(sprintf("   Testing %d prevalent oral microbial species via limma + duplicateCorrelation(Subject_ID)...\n", length(keep_sp)))

# Notice: Using unadjusted CLR + explicit Pipeline_Batch fixed effect + Subject_ID random block in limma
# across ALL 269 profiles (212 unique subjects)!
# Why unadjusted CLR + Pipeline_Batch in design? Because the linear model estimates the exact batch effect
# AND propagates its estimation uncertainty into standard errors & degrees of freedom!
clr_sub <- dat$species$clr_unadj[keep_sp, meta$Profile_ID]

design_unadj <- model.matrix(~ 0 + Clinical_State + Pipeline_Batch, data = meta)
colnames(design_unadj) <- sub("^Clinical_State", "", colnames(design_unadj))

corfit_unadj <- duplicateCorrelation(clr_sub, design_unadj, block = meta$Subject_ID)
cat(sprintf("   Within-subject CLR correlation (consensus rho) = %.3f\n", corfit_unadj$consensus.correlation))

fit_sp <- lmFit(clr_sub, design_unadj, block = meta$Subject_ID, correlation = corfit_unadj$consensus.correlation)
cm_sp  <- makeContrasts(
  P_vs_H = P - H,
  M_vs_P = M - P,
  M_vs_H = M - H,
  levels = design_unadj
)
fit_sp2 <- eBayes(contrasts.fit(fit_sp, cm_sp), robust = TRUE)

tt_PH <- as.data.table(topTable(fit_sp2, coef = "P_vs_H", number = Inf, sort.by = "none"), keep.rownames = "Species")
tt_MP <- as.data.table(topTable(fit_sp2, coef = "M_vs_P", number = Inf, sort.by = "none"), keep.rownames = "Species")
tt_MH <- as.data.table(topTable(fit_sp2, coef = "M_vs_H", number = Inf, sort.by = "none"), keep.rownames = "Species")

# Also fit Covariate-Adjusted Model (Age + Sex + Race + Pipeline_Batch + Subject_ID block) across all 269 complete profiles!
idx_cov <- which(!is.na(meta$Age) & !is.na(meta$Sex) & !is.na(meta$Race))
meta_cov <- meta[idx_cov]
clr_cov  <- dat$species$clr_unadj[keep_sp, meta_cov$Profile_ID]
design_cov <- model.matrix(~ 0 + Clinical_State + Pipeline_Batch + Age + Sex + Race, data = meta_cov)
colnames(design_cov) <- make.names(sub("^Clinical_State", "", colnames(design_cov)))
corfit_cov <- duplicateCorrelation(clr_cov, design_cov, block = meta_cov$Subject_ID)
fit_cov <- eBayes(contrasts.fit(
  lmFit(clr_cov, design_cov, block = meta_cov$Subject_ID, correlation = corfit_cov$consensus.correlation),
  makeContrasts(P_vs_H = P - H, M_vs_P = M - P, M_vs_H = M - H, levels = design_cov)
), robust = TRUE)

cov_PH <- as.data.table(topTable(fit_cov, coef = "P_vs_H", number = Inf, sort.by = "none"), keep.rownames = "Species")
cov_MP <- as.data.table(topTable(fit_cov, coef = "M_vs_P", number = Inf, sort.by = "none"), keep.rownames = "Species")
cov_MH <- as.data.table(topTable(fit_cov, coef = "M_vs_H", number = Inf, sort.by = "none"), keep.rownames = "Species")

# Sensitivity check 1: Exact within-NR2018 P vs H (161 H vs 30 P, zero batch difference!)
idx_nr18 <- which(meta$Pipeline_Batch == "NR2018")
clr_nr18 <- dat$species$clr_unadj[keep_sp, meta$Profile_ID[idx_nr18]]
des_nr18 <- model.matrix(~ 0 + droplevels(Clinical_State), data = meta[idx_nr18])
colnames(des_nr18) <- c("H", "P")
fit_nr18 <- eBayes(contrasts.fit(lmFit(clr_nr18, des_nr18), makeContrasts(P - H, levels = des_nr18)), robust = TRUE)
sens_PH  <- as.data.table(topTable(fit_nr18, number = Inf, sort.by = "none"), keep.rownames = "Species")

# Sensitivity check 2: Exact paired within-Study3 M vs P (39 pairs, Wilcoxon signed-rank + paired limma)
s3_p_ids <- meta_u[Study == "Study3" & Clinical_State == "P"][order(Subject_ID)]$Profile_ID
s3_m_ids <- meta_u[Study == "Study3" & Clinical_State == "M"][order(Subject_ID)]$Profile_ID
paired_wilcox_p <- sapply(keep_sp, function(sp) {
  suppressWarnings(wilcox.test(dat$species$tss_unadj[sp, s3_m_ids],
                               dat$species$tss_unadj[sp, s3_p_ids], paired = TRUE)$p.value)
})
paired_wilcox_fdr <- p.adjust(paired_wilcox_p, method = "BH")

# Assemble comprehensive Species Differential Trajectory Table
sp_diff <- data.table(
  Species = keep_sp,
  Mean_TSS_H_pct = round(100 * mean_by_state[keep_sp, "H"], 4),
  Mean_TSS_P_pct = round(100 * mean_by_state[keep_sp, "P"], 4),
  Mean_TSS_M_pct = round(100 * mean_by_state[keep_sp, "M"], 4),
  Median_TSS_H_pct = round(100 * apply(sp_cal_u[keep_sp, meta_u$Clinical_State == "H"], 1, median), 4),
  Median_TSS_P_pct = round(100 * apply(sp_cal_u[keep_sp, meta_u$Clinical_State == "P"], 1, median), 4),
  Median_TSS_M_pct = round(100 * apply(sp_cal_u[keep_sp, meta_u$Clinical_State == "M"], 1, median), 4),
  # Primary LMM/limma CLR effects (natural log units; divide by log(2) for log2FC!)
  log2FC_P_vs_H = tt_PH$logFC / log(2),
  P_P_vs_H      = tt_PH$P.Value,
  FDR_P_vs_H    = tt_PH$adj.P.Val,
  log2FC_M_vs_P = tt_MP$logFC / log(2),
  P_M_vs_P      = tt_MP$P.Value,
  FDR_M_vs_P    = tt_MP$adj.P.Val,
  log2FC_M_vs_H = tt_MH$logFC / log(2),
  P_M_vs_H      = tt_MH$P.Value,
  FDR_M_vs_H    = tt_MH$adj.P.Val,
  # Covariate-adjusted (Age + Sex + Race + Batch)
  Adj_log2FC_P_vs_H = cov_PH$logFC / log(2),
  Adj_FDR_P_vs_H    = cov_PH$adj.P.Val,
  Adj_log2FC_M_vs_P = cov_MP$logFC / log(2),
  Adj_FDR_M_vs_P    = cov_MP$adj.P.Val,
  Adj_log2FC_M_vs_H = cov_MH$logFC / log(2),
  Adj_FDR_M_vs_H    = cov_MH$adj.P.Val,
  # Sensitivity exact within-DB checks
  Sens_NR2018_log2FC_P_vs_H = sens_PH$logFC / log(2),
  Sens_NR2018_FDR_P_vs_H    = sens_PH$adj.P.Val,
  Sens_Paired_Wilcox_FDR_M_vs_P = paired_wilcox_fdr[keep_sp]
)

sp_diff <- merge(sp_diff, dat$lineage, by = "Species", all.x = TRUE, sort = FALSE)
sp_diff[, Phylum := sub("^.*;p__([^;]+);.*$", "\\1", Lineage)]
sp_diff[, Genus  := sub("^.*;g__([^;]+);.*$", "\\1", Lineage)]

# Classify into Ecological Trajectory Archetypes!
sp_diff[, Trajectory_Archetype := fcase(
  FDR_P_vs_H < 0.05 & log2FC_P_vs_H > 0 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P < 0 & FDR_M_vs_H >= 0.05,
    "1a. Pathogen - Fully Normalized by SRP",
  FDR_P_vs_H < 0.05 & log2FC_P_vs_H > 0 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P < 0 & FDR_M_vs_H < 0.05 & log2FC_M_vs_H > 0,
    "1b. Pathogen - Reduced by SRP but Residual Elevation vs Health",
  FDR_P_vs_H < 0.05 & log2FC_P_vs_H > 0 & (FDR_M_vs_P >= 0.05 | log2FC_M_vs_P >= 0) & FDR_M_vs_H < 0.05 & log2FC_M_vs_H > 0,
    "2. Refractory Dysbiotic Taxon - Persistent Post-SRP",
  FDR_P_vs_H < 0.05 & log2FC_P_vs_H < 0 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P > 0,
    "3. Recovered Health-Associated Species",
  FDR_P_vs_H < 0.05 & log2FC_P_vs_H < 0 & (FDR_M_vs_P >= 0.05 | log2FC_M_vs_P <= 0) & FDR_M_vs_H < 0.05 & log2FC_M_vs_H < 0,
    "4. Unrecovered Health-Associated Species",
  FDR_P_vs_H >= 0.05 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P > 0 & FDR_M_vs_H < 0.05 & log2FC_M_vs_H > 0,
    "5a. Therapy-Enriched Remodeling Taxon",
  FDR_P_vs_H >= 0.05 & FDR_M_vs_P < 0.05 & log2FC_M_vs_P < 0,
    "5b. Therapy-Suppressed Opportunist",
  default = "6. Stable / Other"
)]

cat("\n=== Ecological Trajectory Archetype Counts (among", nrow(sp_diff), "prevalent species) ===\n")
print(sp_diff[, .N, by = Trajectory_Archetype][order(Trajectory_Archetype)])

cat("\n=== Landmark Oral Species Trajectories ===\n")
landmarks <- c("Porphyromonas gingivalis", "Tannerella forsythia", "Treponema denticola",
               "Filifactor alocis", "Desulfobulbus oralis", "Prevotella intermedia",
               "Prevotella nigrescens", "Prevotella denticola", "Hoylesella pleuritidis",
               "Fusobacterium nucleatum", "Parvimonas micra", "Alloprevotella tannerae",
               "Fretibacterium fastidiosum", "Treponema socranskii", "Treponema lecithinolyticum",
               "Porphyromonas endodontalis", "Streptococcus cristatus", "Streptococcus gordonii",
               "Streptococcus sanguinis", "Streptococcus oralis", "Actinomyces oris",
               "Actinomyces naeslundii", "Actinomyces johnsonii", "Actinomyces dentalis",
               "Actinomyces israelii", "Actinomyces gerencseriae", "Corynebacterium matruchotii",
               "Rothia dentocariosa", "Rothia aeria", "Escherichia coli", "Burkholderia multivorans")
lm_sub <- sp_diff[Species %in% landmarks][match(landmarks, Species, nomatch = 0)]
print(lm_sub[, .(Species, Mean_H = Mean_TSS_H_pct, Mean_P = Mean_TSS_P_pct, Mean_M = Mean_TSS_M_pct,
                 l2FC_PH = round(log2FC_P_vs_H, 2), FDR_PH = signif(FDR_P_vs_H, 2),
                 l2FC_MP = round(log2FC_M_vs_P, 2), FDR_MP = signif(FDR_M_vs_P, 2),
                 l2FC_MH = round(log2FC_M_vs_H, 2), FDR_MH = signif(FDR_M_vs_H, 2),
                 Archetype = substr(Trajectory_Archetype, 1, 32))], nrows = 40)

# ------------------------------------------------------------------------------
# 5. Clinical-Microbiome Correlations & Ancestry/Ethnicity Disparities
# ------------------------------------------------------------------------------
cat("\n4. Analyzing Clinical Correlations (PD, CAL, BOP, PI) & Ancestry/Ethnicity Disparities...\n")

# Paired Study 3 changes (Delta = M - P)
s3_p <- meta_u[Study == "Study3" & Clinical_State == "P"][order(Subject_ID)]
s3_m <- meta_u[Study == "Study3" & Clinical_State == "M"][order(Subject_ID)]

paired_clin_dt <- data.table(
  Subject_ID = s3_p$Subject_ID,
  Race = s3_p$Race,
  Age  = s3_p$Age,
  Sex  = s3_p$Sex,
  Base_Log2_Sc_Pg = s3_p$Log2_Sc_Pg_Ratio_Cal,
  Post_Log2_Sc_Pg = s3_m$Log2_Sc_Pg_Ratio_Cal,
  Delta_Log2_Sc_Pg = s3_m$Log2_Sc_Pg_Ratio_Cal - s3_p$Log2_Sc_Pg_Ratio_Cal,
  Base_Dysbiosis_BC = s3_p$Dysbiosis_Axis_BC,
  Post_Dysbiosis_BC = s3_m$Dysbiosis_Axis_BC,
  Delta_Dysbiosis_BC = s3_m$Dysbiosis_Axis_BC - s3_p$Dysbiosis_Axis_BC,
  Base_Dist_H = s3_p$BC_Dist_to_H_Centroid,
  Post_Dist_H = s3_m$BC_Dist_to_H_Centroid,
  Delta_Dist_H = s3_m$BC_Dist_to_H_Centroid - s3_p$BC_Dist_to_H_Centroid,
  Delta_PD  = s3_m$PD_sampled_mm - s3_p$PD_sampled_mm,
  Delta_CAL = s3_m$CAL_sampled_mm - s3_p$CAL_sampled_mm,
  Delta_BOP = s3_m$BOP_pct - s3_p$BOP_pct,
  Delta_PI  = s3_m$PI_pct - s3_p$PI_pct,
  Post_PD   = s3_m$PD_sampled_mm,
  Post_BOP  = s3_m$BOP_pct
)

cat("\n=== Clinical-Microbiome Correlations Across All Unique Samples with BOP/PI ===\n")
for (v in c("BOP_pct", "PI_pct")) {
  ix <- which(!is.na(meta_u[[v]]))
  ct1 <- cor.test(meta_u$Dysbiosis_Axis_BC[ix], meta_u[[v]][ix], method = "spearman")
  ct2 <- cor.test(meta_u$Log2_Sc_Pg_Ratio_Cal[ix], meta_u[[v]][ix], method = "spearman")
  cat(sprintf("  %s (n=%d): vs Dysbiosis_Axis rho=%.3f (p=%.2e) | vs Log2(Sc/Pg) rho=%.3f (p=%.2e)\n",
              v, length(ix), ct1$estimate, ct1$p.value, ct2$estimate, ct2$p.value))
}

cat("\n=== Paired SRP Recovery Correlations (Study 3, n=39 pairs) ===\n")
for (pair_v in list(
  c("Delta_Dysbiosis_BC", "Delta_PD"),
  c("Delta_Dysbiosis_BC", "Delta_CAL"),
  c("Delta_Dysbiosis_BC", "Delta_BOP"),
  c("Delta_Log2_Sc_Pg", "Delta_PD"),
  c("Delta_Log2_Sc_Pg", "Delta_CAL"),
  c("Base_Log2_Sc_Pg", "Delta_PD"),
  c("Base_Log2_Sc_Pg", "Post_PD"),
  c("Post_Dysbiosis_BC", "Post_PD")
)) {
  x <- paired_clin_dt[[pair_v[1]]]; y <- paired_clin_dt[[pair_v[2]]]
  ok <- complete.cases(x, y)
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  cat(sprintf("  %-20s vs %-12s (n=%d): rho=%+.3f, p=%.4f\n", pair_v[1], pair_v[2], sum(ok), ct$estimate, ct$p.value))
}

# Ancestry/Race summary across H, P, M
race_summary <- meta_u[!is.na(Race), .(
  N = .N,
  Age_Mean = round(mean(Age, na.rm=TRUE), 1),
  BOP_Median = round(median(BOP_pct, na.rm=TRUE), 1),
  Richness_Median = round(median(Species_Richness_Cal), 0),
  Shannon_Median  = round(median(Shannon_Species_Cal), 2),
  Dist_to_H_Median = round(median(BC_Dist_to_H_Centroid), 3),
  Log2_Sc_Pg_Median = round(median(Log2_Sc_Pg_Ratio_Cal), 2),
  Pg_Mean_pct = round(100 * mean(Pg_RelAbund_Cal), 3),
  Sc_Mean_pct = round(100 * mean(Sc_RelAbund_Cal), 3)
), by = .(Clinical_State, Race)][order(Clinical_State, Race)]

cat("\n=== Ancestry/Ethnicity Stratification Across H, P, and M ===\n")
print(race_summary)

# Sequencing-depth-adjusted sensitivity models in paired Study 3 (n = 39 pairs / 78 specimens)
cl3_s2 <- fread(file.path(ws, "data_raw/qa_stats/study3/clean_statistic.xls"), colClasses = "character")
setnames(cl3_s2, 1, "Sample_ID")
qa3_depth <- cl3_s2[, .(
  Profile_ID = paste0("S3_", Sample_ID),
  NonHost_Data_Gbp = as.numeric(gsub(",", "", trimws(`NonHost_Base(G)`)))
)]
s3_depth_dt <- merge(copy(meta_u[Study == "Study3"]), qa3_depth, by = "Profile_ID", all.x = TRUE, sort = FALSE)
s3_depth_dt <- s3_depth_dt[!is.na(NonHost_Data_Gbp)]
s3_depth_dt[, Clinical_State := factor(as.character(Clinical_State), levels = c("P", "M"))]
s3_depth_dt[, Log2_NonHost_Gbp := log2(NonHost_Data_Gbp)]

fit_rich_unadj <- lme(Species_Richness_Cal ~ Clinical_State, random = ~ 1 | Subject_ID, data = s3_depth_dt)
fit_rich_lin   <- lme(Species_Richness_Cal ~ Clinical_State + NonHost_Data_Gbp, random = ~ 1 | Subject_ID, data = s3_depth_dt)
fit_rich_log2  <- lme(Species_Richness_Cal ~ Clinical_State + Log2_NonHost_Gbp, random = ~ 1 | Subject_ID, data = s3_depth_dt)
fit_dys_log2   <- lme(Dysbiosis_Axis_BC ~ Clinical_State + Log2_NonHost_Gbp, random = ~ 1 | Subject_ID, data = s3_depth_dt)
fit_scpg_log2  <- lme(Log2_Sc_Pg_Ratio_Cal ~ Clinical_State + Log2_NonHost_Gbp, random = ~ 1 | Subject_ID, data = s3_depth_dt)
fit_int_log2   <- lme(Species_Richness_Cal ~ Clinical_State * Race + Log2_NonHost_Gbp, random = ~ 1 | Subject_ID, data = s3_depth_dt)

extract_lme_row <- function(fit, outcome_lbl, model_lbl, term_name, term_lbl) {
  tt <- summary(fit)$tTable
  data.table(
    Outcome = outcome_lbl,
    Model = model_lbl,
    Term = term_lbl,
    Beta = round(tt[term_name, "Value"], 4),
    SE = round(tt[term_name, "Std.Error"], 4),
    DF = tt[term_name, "DF"],
    t_or_F_stat = round(tt[term_name, "t-value"], 3),
    P_Value = signif(tt[term_name, "p-value"], 4)
  )
}
a_int <- anova(fit_int_log2)
seqdepth_sens <- rbindlist(list(
  extract_lme_row(fit_rich_unadj, "Pipeline_Adjusted_Species_Richness", "Unadjusted paired LMM", "Clinical_StateM", "Post-SRP (M vs. P)"),
  extract_lme_row(fit_rich_lin,   "Pipeline_Adjusted_Species_Richness", "Linear microbial depth adjusted LMM", "Clinical_StateM", "Post-SRP (M vs. P)"),
  extract_lme_row(fit_rich_lin,   "Pipeline_Adjusted_Species_Richness", "Linear microbial depth adjusted LMM", "NonHost_Data_Gbp", "Microbial sequencing depth (Gbp)"),
  extract_lme_row(fit_rich_log2,  "Pipeline_Adjusted_Species_Richness", "Log2 microbial depth adjusted LMM", "Clinical_StateM", "Post-SRP (M vs. P)"),
  extract_lme_row(fit_rich_log2,  "Pipeline_Adjusted_Species_Richness", "Log2 microbial depth adjusted LMM", "Log2_NonHost_Gbp", "Log2 microbial sequencing depth (Gbp)"),
  extract_lme_row(fit_dys_log2,   "Microbiome_Dysbiosis_Score",         "Log2 microbial depth adjusted LMM", "Clinical_StateM", "Post-SRP (M vs. P)"),
  extract_lme_row(fit_dys_log2,   "Microbiome_Dysbiosis_Score",         "Log2 microbial depth adjusted LMM", "Log2_NonHost_Gbp", "Log2 microbial sequencing depth (Gbp)"),
  extract_lme_row(fit_scpg_log2,  "Log2_Sc_Pg_Ratio",                   "Log2 microbial depth adjusted LMM", "Clinical_StateM", "Post-SRP (M vs. P)"),
  extract_lme_row(fit_scpg_log2,  "Log2_Sc_Pg_Ratio",                   "Log2 microbial depth adjusted LMM", "Log2_NonHost_Gbp", "Log2 microbial sequencing depth (Gbp)"),
  data.table(
    Outcome = "Pipeline_Adjusted_Species_Richness",
    Model = "Treatment x Race/Ethnicity + Log2 microbial depth LMM",
    Term = "Treatment x Race/Ethnicity interaction",
    Beta = NA_real_, SE = NA_real_,
    DF = a_int["Clinical_State:Race", "denDF"],
    t_or_F_stat = round(a_int["Clinical_State:Race", "F-value"], 3),
    P_Value = signif(a_int["Clinical_State:Race", "p-value"], 4)
  )
))
cat("\n=== Sequencing-Depth Sensitivity Models (Study 3, n=39 pairs) ===\n")
print(seqdepth_sens)

# Save all ecological & differential results
saveRDS(list(
  meta_all = meta,
  meta_u   = meta_u,
  pcoa_all_raw = pcoa_all_raw,
  pcoa_all_cal = pcoa_all_cal,
  pcoa_u       = pcoa_u,
  var_exp_u    = var_exp_u,
  perm_summary = perm_summary,
  eco_summary  = eco_summary,
  sp_diff      = sp_diff,
  paired_clin  = paired_clin_dt,
  race_summary = race_summary,
  seqdepth_sens = seqdepth_sens
), file.path(out, "ecological_and_species_results.rds"))

tmp_s2 <- tempfile(fileext = ".xlsx")
write.xlsx(list(
  PERMANOVA_ANOSIM_PERMDISP = perm_summary,
  Alpha_Dysbiosis_Trajectory = eco_summary,
  Species_Differential_All_636 = sp_diff[order(FDR_P_vs_H)],
  Ancestry_Stratification = race_summary,
  SeqDepth_Sensitivity_S3 = seqdepth_sens
), tmp_s2, overwrite = TRUE)
dst_s2 <- file.path(tab_dir, "Table_S2_Ecological_and_Species_MetaAnalysis.xlsx")
if (file.exists(dst_s2)) unlink(dst_s2)
file.copy(tmp_s2, dst_s2, overwrite = TRUE)

cat("\nSaved ecological_and_species_results.rds and Table_S2_Ecological_and_Species_MetaAnalysis.xlsx!\n")
