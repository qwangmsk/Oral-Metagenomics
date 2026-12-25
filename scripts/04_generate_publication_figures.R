#!/usr/bin/env Rscript
# ==============================================================================
# 04_generate_publication_figures.R
# Generate Publication-Grade Figures (Fig 1 - Fig 6) & Manuscript Summary Tables
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(pROC)
  library(RColorBrewer)
  library(viridis)
})

ws      <- "/Users/qwang/Library/CloudStorage/OneDrive-MeharryMedicalCollege/Publications/Genomics/Metagenomics4"
harm_d  <- file.path(ws, "data_harmonized")
fig_dir <- file.path(ws, "figures")
tab_dir <- file.path(ws, "tables")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

dat  <- readRDS(file.path(harm_d, "harmonized_meta_analysis_data.rds"))
eco  <- readRDS(file.path(harm_d, "ecological_and_species_results.rds"))
func <- readRDS(file.path(harm_d, "functional_and_ml_results.rds"))
gqa  <- readRDS(file.path(harm_d, "gene_qa_ko_vfdb_results.rds"))

meta_all <- eco$meta_all
meta_u   <- func$meta_u_ml
# Merge PCoA & BC_Dist columns from eco$meta_u into meta_u
pcoa_cols <- eco$meta_u[, .(Profile_ID, PCoA1, PCoA2, PCoA3, BC_Dist_to_H_Centroid, BC_Dist_to_P_Centroid, Dysbiosis_Axis_BC)]
meta_u <- merge(meta_u, pcoa_cols, by = "Profile_ID", sort = FALSE)
meta_u[, Clinical_State := factor(Clinical_State, levels = c("H", "P", "M"))]

pal_state <- c("H" = "#1B9E77", "P" = "#D95F02", "M" = "#386CB0")
lbl_state <- c("H" = "Intact Periodontium (H, n=161)",
               "P" = "Untreated Periodontitis (P, n=51)",
               "M" = "Post-SRP Maintenance (M, n=39)")
pal_race  <- c("AA" = "#E41A1C", "CA" = "#377EB8", "HA" = "#984EA3")

theme_pub <- function(base_size = 10.5) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.35),
      strip.background = element_rect(fill = "#F7F7F7", color = "#CCCCCC"),
      strip.text = element_text(face = "bold", size = base_size),
      plot.title = element_text(face = "bold", size = base_size + 1.2, hjust = 0),
      plot.subtitle = element_text(size = base_size - 1, color = "#444444"),
      legend.background = element_blank(),
      legend.key = element_blank()
    )
}

save_fig <- function(p, name, w = 13, h = 9.5) {
  tmp_pdf <- file.path(tempdir(), paste0(name, ".pdf"))
  tmp_png <- file.path(tempdir(), paste0(name, ".png"))
  ggsave(tmp_pdf, p, width = w, height = h, device = "pdf")
  ggsave(tmp_png, p, width = w, height = h, dpi = 350, bg = "white")
  dst_pdf <- file.path(fig_dir, paste0(name, ".pdf"))
  dst_png <- file.path(fig_dir, paste0(name, ".png"))
  if (file.exists(dst_pdf)) unlink(dst_pdf)
  if (file.exists(dst_png)) unlink(dst_png)
  file.copy(tmp_pdf, dst_pdf, overwrite = TRUE)
  file.copy(tmp_png, dst_png, overwrite = TRUE)
  cat(sprintf("Saved %s (.pdf & .png)\n", name))
}

# ==============================================================================
# FIGURE 1: Individual KEGG Ortholog Gene Trajectories across Clinical States
# ==============================================================================
cat("Generating Figure 1 (Individual KEGG Ortholog Gene Trajectories)...\n")

landmark_ko_ids <- c(
  "K18698", "K11180", "K00395", "K18141", "K19300", "K18345",
  "K08162", "K18218", "K03406", "K02407", "K03407", "K02406",
  "K16089", "K21828", "K00373", "K00368", "K25132", "K23974"
)
pick_top_kos <- copy(gqa$ko_res[KO_ID %in% landmark_ko_ids])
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

p0_ko <- ggplot(ko_long_p, aes(x = Contrast, y = Short_Label, fill = log2FC)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%+.2f", log2FC)), size = 3.0, fontface = "bold",
            color = ifelse(abs(ko_long_p$log2FC) > 1.1, "white", "#111111")) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                       name = "CLR log2FC") +
  labs(
    title = "Trajectories of KEGG Orthologs across Clinical States",
    subtitle = sprintf("Representative bacterial effectors among %s prevalent prokaryotic KOs",
                       format(nrow(gqa$ko_res), big.mark = ",")),
    x = NULL, y = NULL
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(face = "bold", size = 9.2, angle = 12, hjust = 1),
        axis.text.y = element_text(face = "italic", size = 9.0),
        legend.position = "right")

save_fig(p0_ko, "Fig5_KEGG_Ortholog_Gene_Recovery", w = 7.8, h = 6.2)

# ==============================================================================
# FIGURE 2: Ecological Continuum Across Health, Periodontitis & Post-SRP (H -> P -> M)
# ==============================================================================
cat("Generating Figure 2 (Continuum Ordination & Diversity)...\n")

# Panel 1A: Unified 251 Unique Metagenomes PCoA with Centroids
cent_u <- meta_u[, .(PCoA1 = mean(PCoA1), PCoA2 = mean(PCoA2)), by = Clinical_State]
ve_u   <- round(100 * eco$var_exp_u[1:2], 1)
pm_ph <- eco$perm_summary[Contrast == "P vs H (All Unique)"]
pm_mp <- eco$perm_summary[Contrast == "M vs P (Paired Study 3, Stratified)"]
pm_mh <- eco$perm_summary[Contrast == "M vs H (Post-SRP vs Intact Periodontium)"]

p1A <- ggplot(meta_u, aes(x = PCoA1, y = PCoA2, color = Clinical_State)) +
  stat_ellipse(aes(fill = Clinical_State), geom = "polygon", level = 0.68, alpha = 0.12, linewidth = 0.6, show.legend = FALSE) +
  geom_point(size = 2.2, alpha = 0.78) +
  geom_point(data = cent_u, size = 5, shape = 21, fill = pal_state[as.character(cent_u$Clinical_State)], color = "black", stroke = 1.1) +
  scale_color_manual(values = pal_state, labels = lbl_state, name = "Cohort State") +
  scale_fill_manual(values = pal_state) +
  labs(
    title = "A. Microbial Community Composition",
    subtitle = sprintf("Pairwise PERMANOVA: P vs H R2 = %.1f%% | Paired M vs P R2 = %.1f%% | M vs H R2 = %.1f%% (all p = 0.0002)",
                       100 * pm_ph$R2, 100 * pm_mp$R2, 100 * pm_mh$R2),
    x = sprintf("PCoA 1 (%.1f%% variance)", ve_u[1]),
    y = sprintf("PCoA 2 (%.1f%% variance)", ve_u[2])
  ) +
  theme_pub() +
  theme(
    legend.position = c(0.985, 0.985),
    legend.justification = c(1, 1),
    legend.direction = "vertical",
    legend.background = element_rect(fill = alpha("white", 0.88), color = "#CCCCCC", linewidth = 0.3),
    legend.margin = margin(4, 6, 4, 6),
    legend.title = element_text(face = "bold", size = 8.8),
    legend.text = element_text(size = 8.2),
    legend.key.height = unit(0.42, "cm")
  )

# Bridge-calibrated detected species richness (>0 across 7,795 harmonized cross-cohort species)
sh_gt0_all <- colSums(dat$species$tss_unadj > 0)
delta_sp_br <- mean(log10(sh_gt0_all[paste0("S3_", dat$bridge_ids)]) - log10(sh_gt0_all[paste0("S1_", dat$bridge_ids)]))
meta_u[, Sp_Detected_Cal := ifelse(Pipeline_Batch == "MicroNR2024",
                                   10^(log10(sh_gt0_all[Profile_ID]) - delta_sp_br),
                                   sh_gt0_all[Profile_ID])]

# Panel 1B: Distance to Healthy Centroid (H -> P -> M with paired P-M lines)
s3_pm <- meta_u[Study == "Study3"]
p1B <- ggplot(meta_u, aes(x = Clinical_State, y = BC_Dist_to_H_Centroid, fill = Clinical_State)) +
  geom_violin(alpha = 0.28, color = NA, trim = FALSE) +
  geom_line(data = s3_pm, aes(group = Subject_ID), color = "grey55", alpha = 0.35, linewidth = 0.35) +
  geom_boxplot(width = 0.26, outlier.shape = NA, alpha = 0.85, color = "grey20") +
  geom_jitter(width = 0.08, size = 1.2, alpha = 0.45, aes(color = Clinical_State), show.legend = FALSE) +
  scale_fill_manual(values = pal_state, guide = "none") +
  scale_color_manual(values = pal_state, guide = "none") +
  scale_x_discrete(labels = c("H" = "Intact periodontium\n(H, n=161)", "P" = "Periodontitis\n(P, n=51)", "M" = "Post-SRP\n(M, n=39)")) +
  labs(
    title = "B. Bray-Curtis Dissimilarity to Intact-Periodontium Reference Centroid",
    subtitle = "SRP moves dysbiotic communities toward H, with partial residual divergence",
    x = NULL, y = "Bray-Curtis Distance to H Centroid"
  ) +
  theme_pub() +
  theme(plot.title = element_text(face = "bold", size = 10.2, hjust = 0))

# Panel 1C: Detected Species Richness Trajectory (Number of Species)
p1C <- ggplot(meta_u, aes(x = Clinical_State, y = Sp_Detected_Cal, fill = Clinical_State)) +
  geom_violin(alpha = 0.28, color = NA, trim = FALSE) +
  geom_line(data = s3_pm, aes(group = Subject_ID), color = "grey55", alpha = 0.35, linewidth = 0.35) +
  geom_boxplot(width = 0.26, outlier.shape = NA, alpha = 0.85, color = "grey20") +
  geom_jitter(width = 0.08, size = 1.2, alpha = 0.45, aes(color = Clinical_State), show.legend = FALSE) +
  scale_fill_manual(values = pal_state, guide = "none") +
  scale_color_manual(values = pal_state, guide = "none") +
  scale_x_discrete(labels = c("H" = "Intact periodontium\n(H, n=161)", "P" = "Periodontitis\n(P, n=51)", "M" = "Post-SRP\n(M, n=39)")) +
  labs(
    title = "C. Pipeline-Adjusted Species Richness",
    subtitle = "Pipeline-adjusted species richness across 7,795 harmonized cross-cohort species",
    x = NULL, y = "Adjusted Species Richness"
  ) +
  theme_pub()

fig1 <- (p1A | (p1B / p1C)) + plot_layout(widths = c(1.22, 1))
save_fig(fig1, "Fig1_Microbial_Community_Recovery", w = 13.5, h = 6.8)

# ==============================================================================
# FIGURE 2: Species Trajectory Archetypes & Landmark Taxa (H -> P -> M)
# ==============================================================================
cat("Generating Figure 2...\n")
sp_diff <- copy(eco$sp_diff)

sp_diff[, Short_Arch := fcase(
  grepl("^1a", Trajectory_Archetype), "1a. Disease-Associated, Recovered",
  grepl("^1b", Trajectory_Archetype), "1b. Partially Reduced Pathogen",
  grepl("^2",  Trajectory_Archetype), "2. Persistent Disease-Associated Species",
  grepl("^3",  Trajectory_Archetype), "3. Recovered Health-Associated Species",
  grepl("^4",  Trajectory_Archetype), "4. Unrecovered Health-Associated Species",
  grepl("^5a", Trajectory_Archetype), "5a. Therapy-Enriched Species",
  grepl("^5b", Trajectory_Archetype), "5b. Therapy-Depleted Species",
  default = "6. Stable / Other"
)]

pal_arch <- c(
  "1a. Disease-Associated, Recovered"        = "#E66101",
  "1b. Partially Reduced Pathogen"           = "#D95F02",
  "2. Persistent Disease-Associated Species" = "#B2182B",
  "3. Recovered Health-Associated Species"   = "#1B9E77",
  "4. Unrecovered Health-Associated Species" = "#66A61E",
  "5a. Therapy-Enriched Species"             = "#386CB0",
  "5b. Therapy-Depleted Species"             = "#984EA3",
  "6. Stable / Other"                        = "#CCCCCC"
)

label_sps <- c("Porphyromonas gingivalis", "Tannerella forsythia", "Treponema denticola",
               "Filifactor alocis", "Desulfobulbus oralis", "Prevotella intermedia",
               "Prevotella nigrescens", "Hoylesella pleuritidis", "Fusobacterium nucleatum",
               "Parvimonas micra", "Fretibacterium fastidiosum", "Treponema socranskii",
               "Porphyromonas endodontalis", "Streptococcus cristatus", "Streptococcus sanguinis",
               "Actinomyces oris", "Actinomyces naeslundii", "Actinomyces johnsonii",
               "Actinomyces dentalis", "Actinomyces israelii", "Corynebacterium matruchotii",
               "Rothia dentocariosa")
sp_diff[, Label_Plot := ifelse(Species %in% label_sps, Species, NA_character_)]

p2A <- ggplot(sp_diff, aes(x = log2FC_P_vs_H, y = log2FC_M_vs_P, color = Short_Arch)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey45") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey45") +
  geom_abline(slope = -1, intercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.5) +
  geom_point(aes(size = log10(Mean_TSS_P_pct + Mean_TSS_H_pct + 0.001)), alpha = 0.8) +
  geom_text_repel(aes(label = Label_Plot), size = 2.75, fontface = "italic", color = "grey10",
                  max.overlaps = 30, box.padding = 0.35, segment.color = "grey50", show.legend = FALSE) +
  scale_color_manual(values = pal_arch, name = "Recovery Pattern") +
  guides(color = guide_legend(override.aes = list(size = 2.8, alpha = 1))) +
  scale_size_continuous(range = c(1.2, 4.2), guide = "none") +
  annotate("text", x = -4.3, y = 3.2, label = "Diagonal y = -x:\nComplete Reversal", size = 3, color = "grey25", fontface = "italic") +
  labs(
    title = "A. Recovery Patterns of Oral Microbial Species",
    subtitle = "Disease shift (P vs H) vs. SRP treatment shift (M vs P) in CLR log2 fold-change units",
    x = "Disease Shift: log2FC (Periodontitis P vs. Intact Periodontium H)",
    y = "Treatment Shift: log2FC (Post-SRP M vs. Pre-SRP P)"
  ) +
  theme_pub() +
  theme(legend.position = "right")

# Panel 2B: Landmark Species Trajectory Bar/Dot Heatmap (log2FC vs Health H in P and M!)
lm_plot_sps <- sp_diff[Species %in% label_sps]
lm_long <- melt(
  lm_plot_sps[, .(Species, Short_Arch, `Untreated Periodontitis (P vs H)` = log2FC_P_vs_H, `Post-SRP Maintenance (M vs H)` = log2FC_M_vs_H,
                  FDR_PH = FDR_P_vs_H, FDR_MH = FDR_M_vs_H)],
  id.vars = c("Species", "Short_Arch", "FDR_PH", "FDR_MH"),
  variable.name = "Contrast", value.name = "log2FC_vs_H"
)
lm_long[, Sig := ifelse(Contrast == "Untreated Periodontitis (P vs H)",
                        fcase(FDR_PH < 0.001, "***", FDR_PH < 0.01, "**", FDR_PH < 0.05, "*", default = ""),
                        fcase(FDR_MH < 0.001, "***", FDR_MH < 0.01, "**", FDR_MH < 0.05, "*", default = ""))]
sp_ord <- lm_plot_sps[order(log2FC_P_vs_H)]$Species
lm_long[, Species := factor(Species, levels = sp_ord)]

p2B <- ggplot(lm_long, aes(x = Contrast, y = Species, fill = log2FC_vs_H)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%+.2f%s", log2FC_vs_H, Sig)), size = 2.8,
            color = ifelse(abs(lm_long$log2FC_vs_H) > 1.3, "white", "black")) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                       name = "CLR log2FC\nvs. H") +
  scale_x_discrete(labels = c("Untreated Periodontitis\n(P vs. H)", "Post-SRP Maintenance\n(M vs. H)")) +
  labs(
    title = "B. Residual Dysbiosis and Recovery Relative to H",
    subtitle = "CLR log2FC vs. H (* FDR < 0.05, ** < 0.01, *** < 0.001)",
    x = NULL, y = NULL
  ) +
  theme_pub() +
  theme(axis.text.y = element_text(face = "italic", size = 9),
        plot.title = element_text(face = "bold", size = 10.2, hjust = 0))

# Panel 2C: Six Key Species Distributions across H, P, M (log2 scale matching Panels A & B)
six_sps <- c("Porphyromonas gingivalis", "Treponema denticola", "Filifactor alocis",
             "Streptococcus cristatus", "Actinomyces oris", "Actinomyces naeslundii")
six_mat <- log2(100 * dat$species$tss_cal[six_sps, meta_u$Profile_ID] + 1e-3)
six_dt  <- as.data.table(t(six_mat), keep.rownames = "Profile_ID")
six_dt  <- merge(six_dt, meta_u[, .(Profile_ID, Subject_ID, Study, Clinical_State)], by = "Profile_ID")
six_m   <- melt(six_dt, id.vars = c("Profile_ID", "Subject_ID", "Study", "Clinical_State"),
                variable.name = "Species", value.name = "log2_pct")
six_m[, Species := factor(Species, levels = six_sps)]

p2C <- ggplot(six_m, aes(x = Clinical_State, y = log2_pct, fill = Clinical_State)) +
  geom_boxplot(width = 0.45, outlier.size = 0.7, alpha = 0.85) +
  facet_wrap(~ Species, nrow = 1) +
  scale_fill_manual(values = pal_state, guide = "none") +
  labs(
    title = "C. Abundance Trajectories of Disease-Associated, Persistent, and Health-Associated Species Across Clinical States (H, P, and M)",
    x = "Clinical State", y = "log2(% Relative Abundance + 0.001)"
  ) +
  theme_pub() +
  theme(strip.text = element_text(face = "bold.italic", size = 8.8))

fig2 <- ((p2A | p2B) + plot_layout(widths = c(1.35, 1))) / p2C + plot_layout(heights = c(1.55, 0.85))
save_fig(fig2, "Fig2_Species_Recovery_Patterns", w = 14.5, h = 11.5)

# ==============================================================================
# FIGURE 3: S. cristatus / P. gingivalis Antagonistic Switch & Clinical Coupling
# ==============================================================================
cat("Generating Figure 3...\n")

p3A <- ggplot(meta_u, aes(x = Clinical_State, y = Log2_Sc_Pg_Ratio_Cal, fill = Clinical_State)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_violin(alpha = 0.25, color = NA, trim = FALSE) +
  geom_line(data = s3_pm, aes(group = Subject_ID), color = "grey55", alpha = 0.35, linewidth = 0.35) +
  geom_boxplot(width = 0.26, outlier.shape = NA, alpha = 0.85) +
  geom_jitter(width = 0.08, size = 1.3, alpha = 0.5, aes(color = Clinical_State), show.legend = FALSE) +
  scale_fill_manual(values = pal_state, guide = "none") +
  scale_color_manual(values = pal_state, guide = "none") +
  scale_x_discrete(labels = c("H" = "Intact periodontium\n(H, n=161)", "P" = "Periodontitis\n(P, n=51)", "M" = "Post-SRP\n(M, n=39)")) +
  labs(
    title = "A. S. cristatus / P. gingivalis (Sc/Pg) Ratio Across Clinical States",
    subtitle = NULL,
    x = NULL, y = "log2(Sc/Pg)"
  ) +
  theme_pub()

# Panel 3B: Correlation of Oral Species with Log2(Sc/Pg) across all 251 Unique Metagenomes (excluding S. cristatus & P. gingivalis themselves)
cand_net <- setdiff(label_sps, c("Streptococcus cristatus", "Porphyromonas gingivalis"))
net_cors <- rbindlist(lapply(cand_net, function(sp) {
  v <- dat$species$clr_cal[sp, meta_u$Profile_ID]
  ct <- suppressWarnings(cor.test(v, meta_u$Log2_Sc_Pg_Ratio_Cal, method = "spearman"))
  data.table(Species = sp, Spearman_rho = as.numeric(ct$estimate), P_val = ct$p.value)
}))
net_cors[, FDR := p.adjust(P_val, "BH")]
net_cors[, Sig := fcase(FDR < 0.001, "***", FDR < 0.01, "**", FDR < 0.05, "*", default = "")]
net_cors[, Direction := factor(ifelse(Spearman_rho >= 0, "Positive correlation", "Negative correlation"),
                               levels = c("Negative correlation", "Positive correlation"))]
net_cors <- net_cors[order(Spearman_rho)]
net_cors[, Species := factor(Species, levels = Species)]

p3B <- ggplot(net_cors, aes(x = Spearman_rho, y = Species, fill = Direction)) +
  geom_col(width = 0.72, alpha = 0.9) +
  geom_vline(xintercept = 0, color = "grey20", linewidth = 0.5) +
  geom_text(aes(label = Sig, hjust = ifelse(Spearman_rho >= 0, -0.15, 1.15)),
            size = 3.1, vjust = 0.72, color = "grey15", fontface = "bold") +
  scale_x_continuous(limits = c(-0.75, 0.72), breaks = c(-0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6)) +
  scale_fill_manual(values = c("Negative correlation" = "#D95F02",
                               "Positive correlation" = "#1B9E77"),
                    name = NULL) +
  labs(
    title = "B. Associations Between the Sc/Pg Ratio and Oral Bacterial Species",
    subtitle = "Spearman rho across n = 251 unique metagenomes (* FDR < 0.05, ** < 0.01, *** < 0.001)",
    x = "Spearman Correlation (rho) with log2(Sc/Pg)", y = NULL
  ) +
  theme_pub() +
  theme(axis.text.y = element_text(face = "italic", size = 9), legend.position = "bottom", legend.direction = "horizontal")

# Panel 3C: Inverse Association Between log2(Sc/Pg) Ratio & Microbiome Dysbiosis Score
ct_sc_dys <- suppressWarnings(cor.test(meta_u$Log2_Sc_Pg_Ratio_Cal, meta_u$Dysbiosis_Axis_BC,
                                       method = "spearman", exact = FALSE))
p3C <- ggplot(meta_u, aes(x = Log2_Sc_Pg_Ratio_Cal, y = Dysbiosis_Axis_BC, color = Clinical_State)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey50") +
  geom_point(size = 2.0, alpha = 0.75) +
  geom_smooth(aes(group = 1), method = "lm", color = "grey20", fill = "grey75", linewidth = 0.8) +
  scale_color_manual(values = pal_state, name = "State") +
  labs(
    title = "C. Sc/Pg Ratio and Microbial Dysbiosis",
    subtitle = sprintf("Pan-cohort Spearman rho = %+.3f, p = %.2e (n = %d)",
                       ct_sc_dys$estimate, ct_sc_dys$p.value, nrow(meta_u)),
    x = "log2(Sc/Pg)",
    y = "Microbiome Dysbiosis Score\n(BC Dist to H minus BC Dist to P)"
  ) +
  theme_pub()

# Panel 3D: Inverse Association Between log2(Sc/Pg) Ratio & Gingival Bleeding (BOP %)
bop_sub <- meta_u[!is.na(BOP_pct)]
ct_sc_bop <- suppressWarnings(cor.test(bop_sub$Log2_Sc_Pg_Ratio_Cal, bop_sub$BOP_pct,
                                       method = "spearman", exact = FALSE))
p3D <- ggplot(bop_sub, aes(x = Log2_Sc_Pg_Ratio_Cal, y = BOP_pct, color = Clinical_State)) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey50") +
  geom_point(size = 2.0, alpha = 0.75) +
  geom_smooth(aes(group = 1), method = "lm", color = "grey20", fill = "grey75", linewidth = 0.8) +
  scale_color_manual(values = pal_state, name = "State") +
  labs(
    title = "D. Sc/Pg Ratio and Bleeding on Probing",
    subtitle = sprintf("Pan-cohort Spearman rho = %+.3f, p = %.4f (n = %d)",
                       ct_sc_bop$estimate, ct_sc_bop$p.value, nrow(bop_sub)),
    x = "log2(Sc/Pg)",
    y = "Bleeding on Probing (BOP %)"
  ) +
  theme_pub()

# Panel 3E: Association Between Host DNA Content & Periodontal Pocket Depth (Study 3)
s3_qa_pd <- copy(gqa$meta_qa[Study == "Study3" & !is.na(Host_DNA_Est_pct) & !is.na(PD_sampled_mm)])
s3_qa_pd[, Clinical_State := factor(as.character(Clinical_State), levels = c("P", "M"))]
ct_host_pd <- suppressWarnings(cor.test(s3_qa_pd$Host_DNA_Est_pct, s3_qa_pd$PD_sampled_mm,
                                        method = "spearman", exact = FALSE))
set.seed(42)
p3E <- ggplot(s3_qa_pd, aes(x = PD_sampled_mm, y = Host_DNA_Est_pct, color = Clinical_State)) +
  geom_jitter(width = 0.06, height = 0, size = 2.1, alpha = 0.8) +
  geom_smooth(aes(group = 1), method = "lm", color = "grey20", fill = "grey75", linewidth = 0.8) +
  scale_color_manual(values = pal_state[c("P", "M")], name = "State",
                     labels = c("P" = "Pre-SRP (P)", "M" = "Post-SRP (M)")) +
  scale_x_continuous(breaks = seq(3, 7, by = 0.5)) +
  labs(
    title = "E. Host DNA Content and Probing Pocket Depth",
    subtitle = sprintf("Study 3 Spearman rho = %+.3f, p = %.4f (n = %d)",
                       ct_host_pd$estimate, ct_host_pd$p.value, nrow(s3_qa_pd)),
    x = "Sampled Pocket Depth (PD, mm)",
    y = "Host DNA Content (%)"
  ) +
  theme_pub()

# Panel 3F: Paired Changes in Host DNA Content Following SRP (Study 3, n = 39 pairs)
s3_qa_pm <- copy(gqa$meta_qa[Study == "Study3" & !is.na(Host_DNA_Est_pct)])
s3_qa_pm[, Clinical_State := factor(as.character(Clinical_State), levels = c("P", "M"))]
wt_host_pm <- wilcox.test(gqa$s3_pair$Host_DNA_Est_pct_M, gqa$s3_pair$Host_DNA_Est_pct_P, paired = TRUE)
mean_host_p <- mean(gqa$s3_pair$Host_DNA_Est_pct_P)
mean_host_m <- mean(gqa$s3_pair$Host_DNA_Est_pct_M)

p3F <- ggplot(s3_qa_pm, aes(x = Clinical_State, y = Host_DNA_Est_pct, fill = Clinical_State)) +
  geom_violin(alpha = 0.25, color = NA, trim = TRUE) +
  geom_line(aes(group = Subject_ID), color = "grey55", alpha = 0.45, linewidth = 0.4) +
  geom_boxplot(width = 0.26, outlier.shape = NA, alpha = 0.85) +
  geom_point(size = 1.6, alpha = 0.65, aes(color = Clinical_State), show.legend = FALSE) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2.8, fill = "white", color = "grey15", stroke = 0.7) +
  scale_fill_manual(values = pal_state[c("P", "M")], guide = "none") +
  scale_color_manual(values = pal_state[c("P", "M")], guide = "none") +
  scale_x_discrete(labels = c("P" = "Pre-SRP\n(P, n=39)", "M" = "Post-SRP\n(M, n=39)")) +
  scale_y_continuous(limits = c(0, 80), breaks = seq(0, 80, by = 20)) +
  labs(
    title = "F. Changes in Host DNA Content Following SRP",
    subtitle = sprintf("Mean %.1f%% to %.1f%% across n = 39 pairs (paired p = %.2e)",
                       mean_host_p, mean_host_m, wt_host_pm$p.value),
    x = NULL,
    y = "Host DNA Content (%)"
  ) +
  theme_pub()

fig3 <- (p3A | p3B) / (p3C | p3D) / (p3E | p3F) + plot_layout(heights = c(1.08, 1, 1))
save_fig(fig3, "Fig3_Sc_Pg_Ratio_and_Clinical_Associations", w = 13.5, h = 15.2)

# ==============================================================================
# FIGURE 4: Racial and Ethnic Differences (AA, CA, HA) & Post-SRP Response
# ==============================================================================
cat("Generating Figure 4...\n")

race_perm_df <- eco$perm_summary[grepl("^Ancestry/Race", Contrast)]
race_perm_df[, State_Grp := factor(c(sprintf("Intact periodontium\n(H, n=%d)", N_Samples[1]),
                                     sprintf("Periodontitis\n(P, n=%d)", N_Samples[2]),
                                     sprintf("Post-SRP\n(M, n=%d)", N_Samples[3])),
                                   levels = c(sprintf("Intact periodontium\n(H, n=%d)", N_Samples[1]),
                                              sprintf("Periodontitis\n(P, n=%d)", N_Samples[2]),
                                              sprintf("Post-SRP\n(M, n=%d)", N_Samples[3])))]
race_perm_df[, Sig_Lbl := sprintf("R2 = %.1f%%\np = %.4f", 100 * R2, P_value)]

p4A <- ggplot(race_perm_df, aes(x = State_Grp, y = 100 * R2, fill = State_Grp)) +
  geom_col(width = 0.52, alpha = 0.88, color = "grey20") +
  geom_text(aes(label = Sig_Lbl), vjust = -0.25, size = 3.05, fontface = "bold") +
  scale_fill_manual(values = c("#1B9E77", "#D95F02", "#386CB0"), guide = "none") +
  ylim(0, max(100 * race_perm_df$R2) * 1.34) +
  labs(
    title = "A. Racial and Ethnic Differences in Composition",
    subtitle = "Community composition across clinical states",
    x = NULL, y = "Community Variation Explained by Race/Ethnicity (%)"
  ) +
  theme_pub() +
  theme(plot.subtitle = element_text(size = 9.0, color = "#444444"))

# True >0 detected species richness (pipeline-adjusted across 7,795 shared species)
sh_gt0 <- colSums(dat$species$tss_unadj > 0)
br1 <- paste0("S1_", dat$bridge_ids)
br3 <- paste0("S3_", dat$bridge_ids)
delta_sp_sh <- mean(log10(sh_gt0[br3]) - log10(sh_gt0[br1]))

meta_ur <- copy(meta_u[!is.na(Race)])
meta_ur[, Race_Ord := factor(as.character(Race), levels = c("AA", "CA", "HA"))]
meta_ur[, Sp_Detected_Cal := ifelse(Pipeline_Batch == "MicroNR2024",
                                    10^(log10(sh_gt0[Profile_ID]) - delta_sp_sh),
                                    sh_gt0[Profile_ID])]

# Paired Study 3 within-patient longitudinal changes (Delta = Post-SRP M minus Pre-SRP P, n = 39 pairs)
s3_p_dt <- meta_ur[Study == "Study3" & Clinical_State == "P"][order(Subject_ID)]
s3_m_dt <- meta_ur[Study == "Study3" & Clinical_State == "M"][order(Subject_ID)]
stopifnot(all(s3_p_dt$Subject_ID == s3_m_dt$Subject_ID))

pair_s3 <- data.table(
  Subject_ID  = s3_p_dt$Subject_ID,
  Race_Ord    = s3_p_dt$Race_Ord,
  Delta_Dys   = s3_m_dt$Dysbiosis_Axis_BC - s3_p_dt$Dysbiosis_Axis_BC,
  Delta_Sp    = s3_m_dt$Sp_Detected_Cal - s3_p_dt$Sp_Detected_Cal,
  Dys_P       = s3_p_dt$Dysbiosis_Axis_BC,
  Dys_M       = s3_m_dt$Dysbiosis_Axis_BC,
  Sp_P        = s3_p_dt$Sp_Detected_Cal,
  Sp_M        = s3_m_dt$Sp_Detected_Cal
)
pair_s3[, Race_Lbl := factor(fcase(
  Race_Ord == "AA", "AA\n(n=14 pairs)",
  Race_Ord == "CA", "CA\n(n=12 pairs)",
  Race_Ord == "HA", "HA\n(n=13 pairs)"
), levels = c("AA\n(n=14 pairs)", "CA\n(n=12 pairs)", "HA\n(n=13 pairs)"))]

# Interaction & KW p-values for Panel B (Delta Microbiome Dysbiosis Score)
int_dys_p <- summary(aov(Delta_Dys ~ Race_Ord, data = pair_s3))[[1]][["Pr(>F)"]][1]
kw_dys_p  <- kruskal.test(Delta_Dys ~ Race_Ord, data = pair_s3)$p.value
dys_grp_stat <- pair_s3[, .(
  med_d = median(Delta_Dys),
  wp    = wilcox.test(Dys_M, Dys_P, paired = TRUE)$p.value
), by = .(Race_Ord, Race_Lbl)]
dys_grp_stat[, lbl := sprintf("Med %+.3f\n(paired p = %.3f)", med_d, wp)]
dys_grp_stat[, y_pos := max(pair_s3$Delta_Dys) + 0.055]

p4B <- ggplot(pair_s3, aes(x = Race_Lbl, y = Delta_Dys, fill = Race_Ord)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.55) +
  geom_boxplot(width = 0.46, outlier.shape = NA, alpha = 0.82, color = "grey20") +
  geom_jitter(width = 0.10, size = 2.1, alpha = 0.80, shape = 21, color = "grey15", stroke = 0.4) +
  geom_text(data = dys_grp_stat, aes(x = Race_Lbl, y = y_pos, label = lbl),
            inherit.aes = FALSE, size = 2.85, fontface = "bold", color = "#222222") +
  scale_fill_manual(values = pal_race, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.16))) +
  labs(
    title = "B. Changes in Microbial Dysbiosis after SRP",
    subtitle = sprintf("Treatment \u00d7 race/ethnicity interaction p = %.2f | Kruskal-Wallis p = %.2f",
                       int_dys_p, kw_dys_p),
    x = NULL, y = "Change in Dysbiosis Score (M - P)"
  ) +
  theme_pub() +
  theme(plot.subtitle = element_text(size = 9.0, color = "#444444"))

# Interaction & KW p-values for Panel C (Delta Adjusted Species Richness)
int_sp_p <- summary(aov(Delta_Sp ~ Race_Ord, data = pair_s3))[[1]][["Pr(>F)"]][1]
kw_sp_p  <- kruskal.test(Delta_Sp ~ Race_Ord, data = pair_s3)$p.value
sp_grp_stat <- pair_s3[, .(
  med_d = median(Delta_Sp),
  wp    = wilcox.test(Sp_M, Sp_P, paired = TRUE)$p.value
), by = .(Race_Ord, Race_Lbl)]
sp_grp_stat[, lbl := sprintf("Med %+.0f\n(paired p = %.3f)", med_d, wp)]
sp_grp_stat[, y_pos := max(pair_s3$Delta_Sp) + 260]

p4C <- ggplot(pair_s3, aes(x = Race_Lbl, y = Delta_Sp, fill = Race_Ord)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.55) +
  geom_boxplot(width = 0.46, outlier.shape = NA, alpha = 0.82, color = "grey20") +
  geom_jitter(width = 0.10, size = 2.1, alpha = 0.80, shape = 21, color = "grey15", stroke = 0.4) +
  geom_text(data = sp_grp_stat, aes(x = Race_Lbl, y = y_pos, label = lbl),
            inherit.aes = FALSE, size = 2.85, fontface = ifelse(sp_grp_stat$wp < 0.05, "bold", "plain"), color = "#222222") +
  scale_fill_manual(values = pal_race, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.16))) +
  labs(
    title = "C. Changes in Adjusted Species Richness after SRP",
    subtitle = sprintf("Treatment \u00d7 race/ethnicity interaction p = %.2f | Kruskal-Wallis p = %.2f",
                       int_sp_p, kw_sp_p),
    x = NULL, y = "Change in Adjusted Species Richness (M - P)"
  ) +
  theme_pub() +
  theme(plot.subtitle = element_text(size = 9.0, color = "#444444"))

fig4 <- (p4A | p4B | p4C) + plot_layout(widths = c(1, 1, 1))
save_fig(fig4, "Fig4_Race_Ethnicity_and_SRP_Response", w = 14.5, h = 5.2)

# ==============================================================================
# FIGURE 5: Coordinated Functional Remodeling (CAZy & Newly Integrated KEGG)
# ==============================================================================
cat("Generating Figure 5...\n")

# Panel 5A: CAZy Level 1 Classes
cazy1_long <- melt(
  func$cazy_l1[, .(Feature = sub(":", ":\n", Feature),
                   `Untreated Periodontitis (P vs H)` = log2FC_P_vs_H,
                   `SRP Shift (M vs P)` = log2FC_M_vs_P,
                   `Post-SRP Residual (M vs H)` = log2FC_M_vs_H,
                   FDR_PH = FDR_P_vs_H, FDR_MP = FDR_M_vs_P, FDR_MH = FDR_M_vs_H)],
  id.vars = c("Feature", "FDR_PH", "FDR_MP", "FDR_MH"),
  variable.name = "Contrast", value.name = "log2FC"
)
cazy1_long[, Sig := fcase(
  Contrast == "Untreated Periodontitis (P vs H)" & FDR_PH < 0.001, "***",
  Contrast == "Untreated Periodontitis (P vs H)" & FDR_PH < 0.01, "**",
  Contrast == "Untreated Periodontitis (P vs H)" & FDR_PH < 0.05, "*",
  Contrast == "SRP Shift (M vs P)" & FDR_MP < 0.001, "***",
  Contrast == "SRP Shift (M vs P)" & FDR_MP < 0.01, "**",
  Contrast == "SRP Shift (M vs P)" & FDR_MP < 0.05, "*",
  Contrast == "Post-SRP Residual (M vs H)" & FDR_MH < 0.001, "***",
  Contrast == "Post-SRP Residual (M vs H)" & FDR_MH < 0.01, "**",
  Contrast == "Post-SRP Residual (M vs H)" & FDR_MH < 0.05, "*",
  default = ""
)]

p5A <- ggplot(cazy1_long, aes(x = Contrast, y = Feature, fill = log2FC)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%+.2f%s", log2FC, Sig)), size = 3.2, fontface = "bold",
            color = ifelse(abs(cazy1_long$log2FC) > 0.45, "white", "black")) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, name = "CLR\nlog2FC") +
  scale_x_discrete(labels = c("P vs. H", "M vs. P", "M vs. H")) +
  labs(
    title = "A. Changes in CAZy Classes",
    subtitle = "CBMs, GHs, and CEs increase; GTs decrease",
    x = NULL, y = NULL
  ) +
  theme_pub()

# Panel 5B: Key Biologically Relevant KEGG Level 2 Pathways (H -> P -> M)
k2_keep <- c(
  "Human Diseases; Drug resistance: antimicrobial",
  "Cellular Processes; Cell motility",
  "Environmental Information Processing; Signal transduction",
  "Environmental Information Processing; Membrane transport",
  "Metabolism; Carbohydrate metabolism",
  "Metabolism; Amino acid metabolism",
  "Metabolism; Metabolism of other amino acids",
  "Metabolism; Lipid metabolism",
  "Metabolism; Energy metabolism",
  "Metabolism; Glycan biosynthesis and metabolism",
  "Metabolism; Nucleotide metabolism",
  "Metabolism; Metabolism of cofactors and vitamins",
  "Genetic Information Processing; Translation",
  "Genetic Information Processing; Replication and repair"
)
k2_sub <- func$kegg_l2[Feature %in% k2_keep]
k2_sub[, Short_Name := sub("^[^;]+;\\s*", "", Feature)]
k2_sub <- k2_sub[order(log2FC_P_vs_H)]
k2_sub[, Short_Name := factor(Short_Name, levels = Short_Name)]

k2_long <- melt(
  k2_sub[, .(Short_Name, `P vs H` = log2FC_P_vs_H, `M vs P` = log2FC_M_vs_P, `M vs H` = log2FC_M_vs_H,
             FDR_PH = FDR_P_vs_H, FDR_MP = FDR_M_vs_P, FDR_MH = FDR_M_vs_H)],
  id.vars = c("Short_Name", "FDR_PH", "FDR_MP", "FDR_MH"),
  variable.name = "Contrast", value.name = "log2FC"
)
k2_long[, Sig := fcase(
  Contrast == "P vs H" & FDR_PH < 0.001, "***", Contrast == "P vs H" & FDR_PH < 0.01, "**", Contrast == "P vs H" & FDR_PH < 0.05, "*",
  Contrast == "M vs P" & FDR_MP < 0.001, "***", Contrast == "M vs P" & FDR_MP < 0.01, "**", Contrast == "M vs P" & FDR_MP < 0.05, "*",
  Contrast == "M vs H" & FDR_MH < 0.001, "***", Contrast == "M vs H" & FDR_MH < 0.01, "**", Contrast == "M vs H" & FDR_MH < 0.05, "*",
  default = ""
)]

p5B <- ggplot(k2_long, aes(x = Contrast, y = Short_Name, fill = log2FC)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%+.2f%s", log2FC, Sig)), size = 2.9,
            color = ifelse(abs(k2_long$log2FC) > 0.65, "white", "black")) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, name = "CLR\nlog2FC") +
  labs(
    title = "B. Changes in KEGG Level-2 Pathways",
    subtitle = "Motility genes decline; AMR pathways persist",
    x = NULL, y = NULL
  ) +
  theme_pub()

# Panel 5C: KEGG Level 3 2D Scatter (P vs H vs M vs P)
k3_dt <- copy(func$kegg_l3)
k3_dt[, Short_K3 := fcase(
  Feature == "ko02060", "Phosphotransferase\nsystem (PTS)",
  Feature == "ko00571", "Lipoarabinomannan\nbiosynthesis",
  Feature == "ko00920", "Sulfur metabolism",
  Feature == "ko00220", "Arginine biosynthesis",
  Feature == "ko00910", "Nitrogen metabolism",
  Feature == "ko01501", "beta-Lactam resistance",
  Feature == "ko02040", "Flagellar assembly",
  Feature == "ko02030", "Bacterial chemotaxis",
  default = ""
)]

k3_dt[, Functional_Archetype := fcase(
  grepl("^1a", Functional_Archetype), "1a. Disease-Associated, Recovered",
  grepl("^2",  Functional_Archetype), "2. Persistent Disease-Associated Function",
  grepl("^3",  Functional_Archetype), "3. Recovered Health-Associated Function",
  grepl("^4",  Functional_Archetype), "4. Unrecovered Health-Associated Function",
  grepl("^5a", Functional_Archetype), "5a. Therapy-Enriched Function",
  grepl("^5b", Functional_Archetype), "5b. Therapy-Depleted Function",
  default = "6. Stable / Other"
)]

k3_dt[, Nudge_X := fcase(
  Feature == "ko02060", -1.42,
  Feature == "ko00571", -0.95,
  Feature == "ko00920", -1.20,
  Feature == "ko00220", -1.25,
  Feature == "ko00910", -1.20,
  Feature == "ko01501",  0.65,
  Feature == "ko02040",  0.75,
  Feature == "ko02030",  0.65,
  default = 0
)]
k3_dt[, Nudge_Y := fcase(
  Feature == "ko02060",  0.22,
  Feature == "ko00571", -0.06,
  Feature == "ko00920", -0.20,
  Feature == "ko00220", -0.38,
  Feature == "ko00910", -0.54,
  Feature == "ko01501",  0.04,
  Feature == "ko02040",  0.10,
  Feature == "ko02030", -0.15,
  default = 0
)]

p5C <- ggplot(k3_dt, aes(x = log2FC_P_vs_H, y = log2FC_M_vs_P, color = Functional_Archetype)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey50") +
  geom_abline(slope = -1, intercept = 0, linetype = "dashed", color = "grey35") +
  geom_point(size = 2.15, alpha = 0.84) +
  geom_text_repel(
    aes(label = Short_K3),
    size = 3.45, lineheight = 0.88, fontface = "plain", color = "grey10",
    nudge_x = k3_dt$Nudge_X, nudge_y = k3_dt$Nudge_Y,
    box.padding = 0.45, point.padding = 0.30,
    force = 3.0, force_pull = 0.35,
    min.segment.length = 0, max.overlaps = Inf, seed = 42,
    xlim = c(-3.02, 2.58), ylim = c(-0.92, 1.84),
    segment.color = "grey40", segment.size = 0.40,
    show.legend = FALSE
  ) +
  scale_color_brewer(palette = "Dark2", name = "Recovery Pattern") +
  guides(color = guide_legend(override.aes = list(size = 2.9, alpha = 1))) +
  labs(
    title = "C. Recovery Patterns of KEGG Level-3 Pathways",
    subtitle = NULL,
    x = expression("Disease-associated change (P vs. H, CLR " * log[2] * "FC)"),
    y = expression("Treatment-associated change (M vs. P, CLR " * log[2] * "FC)")
  ) +
  scale_x_continuous(limits = c(-3.08, 2.65), breaks = c(-3, -2, -1, 0, 1, 2), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(limits = c(-1.00, 1.92), breaks = c(-1, 0, 1), expand = expansion(mult = c(0.02, 0.02))) +
  theme_pub() +
  theme(
    legend.position = c(0.988, 0.985),
    legend.justification = c(1, 1),
    legend.direction = "vertical",
    legend.background = element_rect(fill = alpha("white", 0.94), color = "#CCCCCC", linewidth = 0.3),
    legend.margin = margin(4, 6, 4, 6),
    legend.title = element_text(face = "bold", size = 9.4),
    legend.text = element_text(size = 8.6),
    legend.key.height = unit(0.41, "cm"),
    legend.key.width = unit(0.42, "cm"),
    plot.margin = margin(5.5, 3, 5.5, 5.5)
  )

# Panel 5D: Study 3 Paired Virulence Factor (VFDB) Remodeling (P -> M, n=39 pairs)
vf_res_dt  <- copy(gqa$vf_res)
vf_top_dep <- vf_res_dt[FDR_CLR_M_vs_P < 0.05 & log2FC_CLR_M_vs_P < 0][order(log2FC_CLR_M_vs_P)][1:min(8, .N)]
vf_top_enr <- vf_res_dt[FDR_CLR_M_vs_P < 0.05 & log2FC_CLR_M_vs_P > 0][order(-log2FC_CLR_M_vs_P)][1:min(8, .N)]
vf_plot_dt <- rbindlist(list(vf_top_dep, vf_top_enr))
vf_plot_dt[, Clean_VF := sub("\\s*\\(VF[0-9]+\\).*$", "", VF_Factor)]
vf_plot_dt[grepl("^VirB-homolog", Clean_VF), Clean_VF := "VirB-like T4SS (vbh)"]
vf_plot_dt[, Clean_VF := ifelse(nchar(Clean_VF) > 36, paste0(substr(Clean_VF, 1, 34), "..."), Clean_VF)]
vf_plot_dt <- unique(vf_plot_dt, by = "Clean_VF")
vf_plot_dt[, Direction := ifelse(log2FC_CLR_M_vs_P < 0, "Decreased after SRP (M < P)", "Increased after SRP (M > P)")]
vf_plot_dt[, Clean_VF := factor(Clean_VF, levels = Clean_VF[order(log2FC_CLR_M_vs_P)])]

p5D <- ggplot(vf_plot_dt, aes(x = log2FC_CLR_M_vs_P, y = Clean_VF, fill = Direction)) +
  geom_col(width = 0.68, alpha = 0.88) +
  geom_vline(xintercept = 0, color = "#333333", linewidth = 0.5) +
  scale_fill_manual(values = c("Decreased after SRP (M < P)" = "#386CB0",
                               "Increased after SRP (M > P)" = "#D95F02")) +
  labs(
    title = "D. Changes in Virulence-Associated Features Following SRP",
    subtitle = "105 of 175 significantly altered virulence factors decreased following SRP",
    x = expression("CLR " * log[2] * "FC (M vs. P)"),
    y = NULL, fill = NULL
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_pub() +
  theme(
    plot.subtitle = element_text(size = 8.9, color = "#444444"),
    legend.position = c(0.98, 0.04),
    legend.justification = c(1, 0),
    legend.background = element_rect(fill = alpha("white", 0.92), color = "#CCCCCC", linewidth = 0.3),
    legend.margin = margin(3, 5, 3, 5),
    legend.text = element_text(size = 7.8),
    legend.key.size = unit(0.38, "cm"),
    axis.text.y = element_text(size = 8.6)
  )

p5C_aligned <- free(free(p5C, type = "label", side = "l"), type = "panel", side = "r")
fig5_pw <- p5A + p5B + p5C_aligned + p5D +
  plot_layout(ncol = 2, widths = c(1.06, 1.0), heights = c(1.04, 1.08))

# Extend Panel C rightward into the unused left margin of Row 2 Column 2 so Panel C
# retains its original width while Panel A and overall figure width are narrower
fig5 <- patchwork::patchworkGrob(fig5_pw)
col_ax2 <- fig5$layout$l[fig5$layout$name == "axis-l-2"]
col_yl2 <- col_ax2 - 1L
shift_mm <- grid::unit(7.0, "mm")
fig5$widths[col_yl2] <- shift_mm
fig5$widths[col_ax2] <- fig5$widths[col_ax2] - shift_mm
fig5$layout[fig5$layout$name == "axis-l-2", "l"] <- col_yl2
fig5$layout[grepl("^free_", fig5$layout$name), "r"] <- col_yl2

save_fig(fig5, "Fig6_Functional_CAZy_KEGG_and_VFDB_Remodeling", w = 14.45, h = 10.8)

# ==============================================================================
# Build Publication Table 1 (Harmonized Cohort Clinical Summary)
# ==============================================================================
cat("Generating Manuscript Table 1...\n")
fmt_msd <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("N/A")
  sprintf("%.1f +/- %.1f (n=%d)", mean(x), sd(x), length(x))
}
fmt_med <- function(x, digits = 2) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("N/A")
  fmt <- paste0("%.", digits, "f (%.", digits, "f-%.", digits, "f)")
  sprintf(fmt, median(x), quantile(x, 0.25), quantile(x, 0.75))
}

mH <- meta_u[Clinical_State == "H"]
mP <- meta_u[Clinical_State == "P"]
mM <- meta_u[Clinical_State == "M"]

tab1 <- data.table(
  Variable = c(
    "Unique Biological Plaque Metagenomes (n)",
    "Source Publications",
    "Age, years (Mean +/- SD)",
    "Sex: Male / Female (n)",
    "Ancestry/Ethnicity: AA / CA / HA (n)",
    "Bleeding on Probing, BOP % (Mean +/- SD)",
    "Modified O'Leary Plaque Index, PI % (Mean +/- SD)",
    "Remaining Teeth Count (Mean +/- SD)",
    "Sampled Pocket Depth, PD mm (Mean +/- SD)",
    "Sampled Clinical Attachment Level, CAL mm (Mean +/- SD)"
  ),
  `Intact Periodontium (H)` = c(
    as.character(nrow(mH)),
    "Study 2 (IJMS 2024)",
    fmt_msd(mH$Age),
    sprintf("%d / %d", sum(mH$Sex == "Male", na.rm=TRUE), sum(mH$Sex == "Female", na.rm=TRUE)),
    sprintf("%d / %d / %d", sum(mH$Race == "AA", na.rm=TRUE), sum(mH$Race == "CA", na.rm=TRUE), sum(mH$Race == "HA", na.rm=TRUE)),
    fmt_msd(mH$BOP_pct),
    fmt_msd(mH$PI_pct),
    fmt_msd(mH$Tooth_Count),
    "<= 3.0 mm (Intact criteria)",
    "0.0 mm (No attachment loss)"
  ),
  `Untreated Periodontitis (P)` = c(
    sprintf("%d (12 Study1-only + 39 Study3)", nrow(mP)),
    "Study 1 (Spectrum 2024) + Study 3 (IJMS 2026)",
    fmt_msd(mP$Age),
    sprintf("%d / %d", sum(mP$Sex == "Male", na.rm=TRUE), sum(mP$Sex == "Female", na.rm=TRUE)),
    sprintf("%d / %d / %d", sum(mP$Race == "AA", na.rm=TRUE), sum(mP$Race == "CA", na.rm=TRUE), sum(mP$Race == "HA", na.rm=TRUE)),
    fmt_msd(mP$BOP_pct),
    fmt_msd(mP$PI_pct),
    fmt_msd(mP$Tooth_Count),
    fmt_msd(mP$PD_sampled_mm),
    fmt_msd(mP$CAL_sampled_mm)
  ),
  `Post-SRP Maintenance (M)` = c(
    sprintf("%d (Paired 3-4 mo post-SRP)", nrow(mM)),
    "Study 3 (IJMS 2026)",
    fmt_msd(mM$Age),
    sprintf("%d / %d", sum(mM$Sex == "Male", na.rm=TRUE), sum(mM$Sex == "Female", na.rm=TRUE)),
    sprintf("%d / %d / %d", sum(mM$Race == "AA", na.rm=TRUE), sum(mM$Race == "CA", na.rm=TRUE), sum(mM$Race == "HA", na.rm=TRUE)),
    fmt_msd(mM$BOP_pct),
    fmt_msd(mM$PI_pct),
    fmt_msd(mM$Tooth_Count),
    fmt_msd(mM$PD_sampled_mm),
    fmt_msd(mM$CAL_sampled_mm)
  )
)

if (requireNamespace("openxlsx", quietly = TRUE)) {
  tmp_xlsx <- file.path(tempdir(), "Table_1_Harmonized_MetaAnalysis_Cohort.xlsx")
  dst_xlsx <- file.path(tab_dir, "Table_1_Harmonized_MetaAnalysis_Cohort.xlsx")
  openxlsx::write.xlsx(tab1, tmp_xlsx, overwrite = TRUE)
  if (file.exists(dst_xlsx)) unlink(dst_xlsx)
  file.copy(tmp_xlsx, dst_xlsx, overwrite = TRUE)
}
tmp_tsv <- file.path(tempdir(), "Table_1_Harmonized_MetaAnalysis_Cohort.tsv")
dst_tsv <- file.path(tab_dir, "Table_1_Harmonized_MetaAnalysis_Cohort.tsv")
fwrite(tab1, tmp_tsv, sep = "\t")
if (file.exists(dst_tsv)) unlink(dst_tsv)
file.copy(tmp_tsv, dst_tsv, overwrite = TRUE)
cat("All 6 publication figures and Table 1 generated successfully!\n")
