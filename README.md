# Dental Plaque Microbiome Recovery after Periodontal Therapy: an Integrated Shotgun Metagenomic Analysis

This repository contains the bioinformatic harmonization, statistical analysis, and figure-generation code accompanying an integrated shotgun metagenomic analysis.

<!-- > **Incomplete recovery of the dental plaque microbiome following scaling and root planing: an integrated shotgun metagenomic analysis**  
> Qingguo Wang, Lincoln Liburd, Bing-Yan Wang, Siddharth Pratap, and Hua Xie -->

---
## Code for Previous Publication (Microbiology Spectrum, 2024)

The original analysis code accompanying our previously published study,
[Oral microbiome associated with differential ratios of Porphyromonas gingivalis and Streptococcus cristatus](https://doi.org/10.1128/spectrum.03482-23)
(Wang et al., *Microbiology Spectrum*, 2024, 12:e03482-23), has been relocated to the
[Microbiol Spectr](./Microbiol%20Spectr) subdirectory.
Readers interested in reproducing the analyses reported in that publication
should refer to this subdirectory rather than the current integrated
analysis pipeline.

## Project Overview

This study integrates individual participant-level shotgun metagenomic data from three clinical cohorts comprising **251 unique dental plaque specimens (shotgun metagenomic libraries) from 212 participants** across three periodontal clinical states:

| Clinical State | Label | Unique Specimens ($n$) | Source Study | NCBI BioProject |
| :--- | :---: | :---: | :--- | :--- |
| **Intact periodontium** (health/gingivitis) | **H** | 161 | Study 2 | [`PRJNA1160290`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1160290) |
| **Untreated periodontitis** (stage II/III) | **P** | 51 *(12 unique to Study 1 + 39 baseline Study 3)* | Study 1 + Study 3 | [`PRJNA1010809`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1010809) / [`PRJNA1482867`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1482867) |
| **Post-SRP maintenance** (3–4 months post-SRP) | **M** | 39 *(paired with baseline Study 3)* | Study 3 | [`PRJNA1482867`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1482867) |

Eighteen baseline periodontitis specimens shared between Studies 1 and 3 were sequenced once and analyzed independently across two bioinformatic pipelines (`MicroNR 2018` vs. `MicroNR 2024.03`), providing a technical bridge for centered log-ratio (CLR) cross-cohort calibration.

### Key Analytical Components
- **Cross-cohort harmonization & validation:** Nomenclature reconciliation (17 NCBI species synonyms), CLR-space bridge calibration across 18 overlapping specimens, and leave-one-out cross-validation (LOOCV).
- **Unified pan-cohort microbial gene catalog:** 4,758,003 non-redundant ORFs (2,171,873 complete; 2.37 Gbp) annotated against eggNOG, KEGG, CAZy, VFDB, and CARD.
- **Community ecology & clinical associations:** Bray–Curtis PCoA, PERMANOVA/PERMDISP, pipeline-adjusted species richness, microbiome dysbiosis score (with leave-one-participant-out sensitivity analysis), *Streptococcus cristatus*/*Porphyromonas gingivalis* (*Sc/Pg*) ratio, and host DNA dynamics.
- **Taxonomic & functional recovery trajectories:** Participant-blocked `limma` CLR linear models classifying 636 prevalent species, 5,078 prokaryotic KEGG Orthologs (KOs), 164 KEGG level-3 pathways, CAZy families/classes, eggNOG categories, and 548 Study 3 VFDB virulence features into mutually exclusive recovery patterns (Categories 1a–6).
- **Race/ethnicity stratification:** Cross-sectional and longitudinal treatment-by-race/ethnicity analyses across African American (AA), Caucasian American (CA), and Hispanic American (HA) participants.

---

## Repository Structure

```text
.
├── scripts/
│   ├── 00_stage_qa_and_ko_desc.py                  # Stage raw sequencing/assembly QA stats and KO descriptions
│   ├── 01_harmonize_data.R                         # IPD harmonization, synonym mapping, and 18-bridge CLR calibration
│   ├── 02_ecological_and_differential_analysis.R   # Alpha/beta diversity, PERMANOVA, dysbiosis score, and species models
│   ├── 03_functional_and_ml_analysis.R             # CAZy, KEGG, eggNOG, CARD resistome, and dysbiosis modeling
│   ├── 04_generate_publication_figures.R           # Generate publication figures (Figures 1–6) and summary tables
│   ├── 05_gene_qa_ko_vfdb_analysis.R               # Sequencing/assembly QA, gene catalog, KO & VFDB models, Tables S1 & S3
│   ├── 06_build_manuscript_docx.py                 # Optional script to assemble a formatted manuscript draft (.docx)
│   └── manuscript_docx_engine.py                   # Pure-stdlib OpenXML (.docx) helper module for script 06
├── data_raw/                                       # Input cohort matrices, metadata, and QA tables (not tracked if large)
├── data_harmonized/                                # Harmonized RDS objects and intermediate analytical outputs
├── tables/                                         # Main Table 1 and Supplementary Tables S1–S4 (.xlsx / .tsv)
└── figures/                                        # Generated publication figures
```

---

## Software Requirements

### R (`v4.3.3` or later)
Install required CRAN and Bioconductor packages:

```r
install.packages(c(
  "data.table", "readxl", "openxlsx", "nlme", "emmeans",
  "glmnet", "pROC", "ggplot2", "patchwork", "ggrepel",
  "RColorBrewer", "viridis"
))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("limma")
```

### Python (`v3.10` or later)
Uses Python standard library only (`os`, `shutil`, `zipfile`, `xml.etree.ElementTree`) for `00_stage_qa_and_ko_desc.py`, `06_build_manuscript_docx.py`, and `manuscript_docx_engine.py`.

---

## Usage

### 1. Configure Working Directory
Before running the pipeline, update the `ws` (workspace) path variable at the top of each script in `scripts/` to point to your local clone of this repository.

### 2. Run the Analysis Pipeline in Order

```bash
# (Optional) Stage raw sequencing/assembly QA tables from cohort output directories
python3 scripts/00_stage_qa_and_ko_desc.py

# Step 1: Harmonize cohort metadata, taxonomic/functional matrices, and perform 18-bridge CLR calibration
Rscript scripts/01_harmonize_data.R

# Step 2: Community ecology (PCoA, PERMANOVA/PERMDISP, dysbiosis score, Sc/Pg, race/ethnicity) & species limma models
Rscript scripts/02_ecological_and_differential_analysis.R

# Step 3: Functional remodeling (CAZy, KEGG L2/L3, eggNOG, CARD resistome)
Rscript scripts/03_functional_and_ml_analysis.R

# Step 4: Generate publication figures (Figures 1–6) and Table 1
Rscript scripts/04_generate_publication_figures.R

# Step 5: Sequencing/assembly QA, host-DNA dynamics, gene catalog, phylum/genus/KO/VFDB models, and Tables S1 & S3
Rscript scripts/05_gene_qa_ko_vfdb_analysis.R
```

### Outputs
- **Harmonized datasets:** Saved to `data_harmonized/` (including `harmonized_meta_analysis_data.rds`).
- **Tables:** Main and supplementary Excel workbooks (`Table_1`, `Table_S1`–`Table_S4`) saved to `tables/`.
- **Figures:** High-resolution publication figures saved to `figures/`.

---

## Data Availability

Raw shotgun metagenomic sequencing reads for all three cohorts are publicly available in the NCBI Sequence Read Archive (SRA):
- **Study 1 (Untreated Periodontitis):** [`PRJNA1010809`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1010809)
- **Study 2 (Intact Periodontium):** [`PRJNA1160290`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1160290) (`SAMN43928044`–`SAMN43928204`)
- **Study 3 (Paired Pre- and Post-SRP):** [`PRJNA1482867`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1482867)

Harmonized participant metadata, BioSample accessions, and complete statistical results are provided in the manuscript's Supplementary Tables (`tables/Table_S1`–`Table_S4`).

---

## License & Citation

If you use this code or harmonized dataset in your research, please cite the accompanying manuscript and the original cohort studies. The information about our manuscript will be posted here as soon as it is accepted for publication. For questions, contact Qingguo Wang (`qiwang@mmc.edu`).
