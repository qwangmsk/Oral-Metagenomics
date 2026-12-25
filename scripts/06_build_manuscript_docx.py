#!/usr/bin/env python3
"""
06_build_manuscript_docx.py
Builds the complete, publication-ready manuscript (.docx) integrating gene-level, species/genus/phylum-level,
functional/virulome/resistome-level, and ancestry convergence results across all 3 cohorts.
"""
import os
import sys

WS = "/Users/qwang/Library/CloudStorage/OneDrive-MeharryMedicalCollege/Publications/Genomics/Metagenomics4"
sys.path.insert(0, os.path.join(WS, "scripts"))
from manuscript_docx_engine import ManuscriptDocument

FIG_DIR = os.path.join(WS, "figures")
OUT_DOCX = os.path.join(WS, "MetaAnalysis_Manuscript_Draft.docx")


def build_manuscript():
    doc = ManuscriptDocument()

    # ==========================================================================
    # MANUSCRIPT FRONT MATTER
    # ==========================================================================
    doc.add_paragraph(
        "*Article*",
        align="left",
        space_before=0,
        space_after=60,
        font_size_pt=10.5,
        color="1F4E78",
    )
    doc.add_paragraph(
        "Ecological Recovery, Refractory Pathobiont and Resistome Scars, and Post-Therapy Convergence of Ancestral Disparities in the Human Dental Plaque Metagenome: An Individual Participant Data Meta-Analysis",
        align="left",
        space_before=0,
        space_after=140,
        line_spacing=300,
        font_size_pt=16.5,
        bold=True,
        color="0F243E",
    )
    doc.add_paragraph(
        "**Qi Wang ^1,†^, Bing-Yan Wang ^2,†^ and Co-Authors ^1,2,*^** *[Author order and affiliations formatted for co-author review]*",
        align="left",
        space_before=0,
        space_after=90,
        font_size_pt=10.5,
    )
    doc.add_paragraph(
        "^1^ Department of Biomedical Data Science, School of Applied Computational Sciences / School of Medicine, Meharry Medical College, Nashville, TN 37208, USA\n"
        "^2^ Department of Periodontics and Dental Hygiene, School of Dentistry, The University of Texas Health Science Center at Houston, Houston, TX 77054, USA\n"
        "^*^ Correspondence: [corresponding.author@uth.tmc.edu / qwang@mmc.edu]\n"
        "^†^ These authors contributed equally to this work.",
        align="left",
        space_before=0,
        space_after=150,
        line_spacing=245,
        font_size_pt=9.0,
        color="333333",
        bottom_rule=True,
    )

    # Unstructured Single-Paragraph Abstract (~245 words)
    doc.add_paragraph(
        "**Abstract:** Non-surgical periodontal therapy via scaling and root planing (SRP) reduces probing pocket depth and gingival bleeding, yet whether subgingival plaque ecosystems fully return to a periodontally intact state—and whether baseline racial/ethnic microbiome disparities persist after standardized treatment—remains unresolved. Here, we performed an individual participant data (IPD) shotgun metagenomic meta-analysis integrating three complementary dental plaque cohorts (**269** NovaSeq PE150 profiles; **251** unique biological metagenomes across **212** participants: **161** intact periodontium [H], **51** untreated Stage II/III periodontitis [P], and **39** paired 3–4-month post-SRP maintenance [M] profiles; cumulative catalog **7,494,783** non-redundant open reading frames [3.97 Gbp]). Eighteen identical baseline P metagenomes profiled across both *MicroNR* (NCBI NR microbial subset) *2018-01-02* and *2024.03* releases enabled unsupervised centered log-ratio (CLR) bridge calibration, reducing technical Bray–Curtis divergence 7-fold (**0.816** to **0.117**). SRP restored the antagonistic log~2~(*Streptococcus cristatus* / *Porphyromonas gingivalis*) switch (**+0.59** in H, **−2.81** in P, **+0.28** in M; M vs. H *p* = 0.89), commensal *Actinomyces*/*Streptococcus*/*Rothia* guilds, carbohydrate-binding modules (CBM), arginine biosynthesis (`ko00220`), and nitrate reduction (`ko00910`), while suppressing flagellar motility (*fliC*/*cheA*/*mcp*), sulfate reduction (*dsrA*/*aprB*), and *VFDB* proteolytic/invasive factors (*Msp*, *BspA*, *HmuR*, *Hgp*). However, post-SRP plaque remained distinct from health (*R*^2^ = 3.98%, *p* = 0.0002), harboring **68** refractory dysbiotic species—led by *Filifactor alocis*, *Porphyromonas endodontalis*, *Prevotella intermedia*, and *Fusobacterium nucleatum*—and a persistent antimicrobial resistance scar (*aph3-II*, *vanSB*, *acrE*; KEGG AMR M vs. H FDR = 4.0 × 10^−5^). Crucially, microbiome divergence across African American, Caucasian American, and Hispanic American adults was significant in H (*p* = 0.0006) and untreated P (*R*^2^ = 8.95%, *p* = 0.0124) but vanished post-SRP (*p* = 0.654), demonstrating that standardized non-surgical therapy equalizes ancestry-associated dysbiosis while leaving a refractory pathobiont and resistome signature relevant to long-term maintenance.",
        align="both",
        space_before=80,
        space_after=100,
        line_spacing=258,
        font_size_pt=9.5,
    )

    doc.add_paragraph(
        "**Keywords:** oral metagenome; periodontitis; scaling and root planing; individual participant data meta-analysis; *Porphyromonas gingivalis*; *Streptococcus cristatus*; *Filifactor alocis*; health disparities; virulence factors; antimicrobial resistome",
        align="both",
        space_before=0,
        space_after=180,
        line_spacing=245,
        font_size_pt=9.5,
        bottom_rule=True,
    )

    # ==========================================================================
    # 1. INTRODUCTION
    # ==========================================================================
    doc.add_heading("1. Introduction", level=1)

    doc.add_body(
        "Periodontitis is a chronic, biofilm-initiated immunoinflammatory disease that progressively destroys the tooth-supporting periodontal ligament and alveolar bone, affecting nearly half of adults aged 30 years or older in the United States and representing a major global cause of tooth loss and systemic inflammatory burden [1–3]. Contemporary polymicrobial synergy and dysbiosis (PSD) models posit that periodontal tissue breakdown is not driven by a single exogenous infection, but rather by an ecological transition from a symbiotic, predominantly Gram-positive saccharolytic and alkali-generating supragingival/subgingival community toward a proteolytic, inflammophilic, obligately anaerobic consortium [4,5]. Within this dysbiotic niche, low-abundance keystone pathogens such as *Porphyromonas gingivalis* subvert host complement-Toll-like receptor crosstalk and remodel nutrient availability through gingipain proteolysis and heme acquisition, enabling the outgrowth of accessory pathobionts (*Tannerella forsythia*, *Treponema denticola*, *Filifactor alocis*, *Desulfobulbus oralis*, *Fretibacterium fastidiosum*, and *Prevotella intermedia*) that thrive on gingival crevicular fluid (GCF) exudate and tissue degradation products [5–8].",
        indent=False,
    )
    doc.add_body(
        "Counterbalancing this pathogenic cascade, indigenous oral commensals actively enforce colonization resistance and biochemical homeostasis. Most notably, *Streptococcus cristatus* expresses surface arginine deiminase (ArcA), which represses *fimA* fimbrial expression and gingipain virulence in *P. gingivalis*, attenuating alveolar bone loss in experimental models [9–11]. Beyond direct interspecies signaling, early plaque colonizers within *Actinomyces*, mitis-group *Streptococcus*, *Rothia*, and *Corynebacterium* buffer plaque pH via arginine catabolism and ureolysis, adhere to salivary pellicle mucins through carbohydrate-binding modules (CBMs), and reduce dietary/salivary nitrate (NO~3~^−^) to nitrite (NO~2~^−^) and nitric oxide (NO), coupling oral mucosal vascular homeostasis to antimicrobial defense [12–15]. In our recent shotgun metagenomic investigation of untreated Stage II/III periodontitis (Study 1), stratifying dental plaque by extreme *S. cristatus* to *P. gingivalis* (*Sc*/*Pg*) ratios (<1 vs. >100) revealed distinct community-wide taxonomic, carbohydrate-active enzyme (CAZy), and antibiotic resistance gene (ARG) architectures even prior to clinical intervention [16].",
    )
    doc.add_body(
        "At the population level, severe periodontitis disproportionately burdens racial and ethnic minority populations, with epidemiologic surveys consistently documenting substantially higher disease prevalence and clinical attachment loss among African American (AA) and Hispanic American (HA) adults compared with Caucasian American (CA) adults [2,17,18]. Using deep shotgun metagenomics across 161 periodontally intact adults (Study 2), we recently demonstrated that self-reported AA, CA, and HA groups already harbor distinct oral microbial diversity, species co-occurrence networks, and resistome profiles prior to clinical attachment loss [19]. Concurrently, in a longitudinal cohort of 39 Stage II/III periodontitis patients followed before and 3–4 months after non-surgical scaling and root planing (SRP) (Study 3), mechanical therapy significantly reduced probing depths and bleeding on probing while shifting subgingival plaque composition and CAZy glycobiology [20].",
    )
    doc.add_body(
        "Despite these advances, evaluating each study in isolation left four fundamental biological and translational questions unanswered. First, because Study 1 examined only untreated periodontitis, Study 2 examined only intact periodontium without diseased controls, and Study 3 lacked a periodontally healthy reference cohort, none of the individual studies could resolve the complete **Intact Periodontium (H) → Untreated Periodontitis (P) → Post-SRP Maintenance (M)** ecological arc—specifically whether post-SRP plaque genuinely returns to a healthy metagenomic state or arrests in an intermediate, pathobiont-harboring equilibrium prone to clinical recurrence [21,22]. Second, whether baseline ancestral/ethnic microbiome disparities across AA, CA, and HA individuals persist as refractory biological differences after standardized periodontal therapy or converge toward a shared post-treatment ecosystem has never been tested using shotgun metagenomics. Third, integrating 7.49 million non-redundant open reading frames (ORFs), individual KEGG Ortholog (KO) effector genes, *VFDB* virulence factors, and *CARD*/*KEGG* antimicrobial resistance pathways across cohorts provides an unprecedented opportunity to resolve gene-level effector and resistome mechanisms underlying clinical periodontal recovery. Fourth, cross-cohort shotgun synthesis must confront bioinformatic batch distortion caused by rapid expansion and contamination of public protein reference databases between 2018 and 2024 [23,24].",
    )
    doc.add_body(
        "Here, we overcome these barriers by conducting a unified individual participant data (IPD) shotgun metagenomic meta-analysis across all **269** sequenced dental plaque profiles (**251** unique biological metagenomes from **212** subjects) collected under a single institutional protocol and sequenced on the Illumina NovaSeq 6000 platform [16,19,20]. Crucially, we leverage **18 identical baseline periodontitis plaque samples** profiled across both *MicroNR* database releases (microbial subsets extracted from NCBI NR: *v2018-01-02* vs. *v2024.03*) as an exact, unsupervised mathematical calibration bridge. Using this harmonized multi-cohort resource, we comprehensively map non-redundant gene-catalog and individual KO effector remodeling, phylum/genus/species trajectory archetypes, post-SRP restoration of the *S. cristatus*/*P. gingivalis* switch, post-therapy convergence of ancestral microbiome disparities, and functional metabolic, virulome, and resistome remodeling.",
    )

    # ==========================================================================
    # 2. RESULTS
    # ==========================================================================
    doc.add_heading("2. Results", level=1)

    # --- 2.1 ---
    doc.add_heading(
        "2.1. Harmonized IPD Cohort, Patient Clinical Characteristics, Gene Catalog Overview, and 18-Sample Technical Bridge Calibration",
        level=2,
    )
    doc.add_body(
        "Cross-study sample auditing and electronic health record (EHR) linkage across Study 1 (*Microbiol. Spectr.* 2024; `PRJNA1010809`, *n* = 30 untreated P profiles) [16], Study 2 (*Int. J. Mol. Sci.* 2024; `PRJNA1160290`, `SAMN43928044`–`SAMN43928204`, *n* = 161 intact-periodontium H profiles) [19], and Study 3 (*Int. J. Mol. Sci.* 2026; `PRJNA1482867`, *n* = 78 longitudinal paired P and M profiles from 39 patients) [20] yielded **269** shotgun metagenomic profiles (**Table 1**; complete per-sample patient metadata and SRA accessions in **Supplementary Table S1**). Identifier cross-matching established that **18** baseline periodontitis plaque samples (`P70`, `P107`, `P151`, `P160`, `P168`, `P171`, `P197`, `P200`, `P213`, `P217`, `P222`, `P228`, `P236`, `P239`, `P240`, `P241`, `P244`, and `P248`) were independently processed in both Study 1 (*DIAMOND* v0.9.9.110 against *MicroNR* [NCBI NR microbial subset, v2018-01-02]) and Study 3 (*DIAMOND* v2.1.6 against *MicroNR* v2024.03), whereas 12 Study 1 baseline P samples (`P99`–`P234`) were unique to Study 1. Retaining one calibrated profile per biological specimen yielded **251 unique dental plaque metagenomes across 212 distinct participants**: **161** intact periodontium (H: probing depth PD ≤ 3.0 mm, clinical attachment loss CAL = 0 mm, no radiographic bone loss; mean age 44.2 ± 14.0 years; 44 AA, 42 CA, 75 HA), **51** untreated Stage II/III periodontitis (P: 12 unique Study 1 + 39 Study 3 baseline; mean sampled PD 5.7 ± 0.6 mm, CAL 4.4 ± 1.3 mm, full-mouth bleeding on probing BOP 42.4 ± 26.4%, modified O'Leary plaque index PI 65.6 ± 26.9%), and **39** paired post-SRP maintenance specimens collected 3–4 months after full-mouth non-surgical therapy (M: sampled PD reduced to 4.4 ± 0.7 mm [*p* < 0.0001], CAL improved to 3.7 ± 1.2 mm, BOP reduced to 29.2 ± 24.0%, PI reduced to 47.3 ± 26.9%).",
        indent=False,
    )

    doc.add_table(
        "**Table 1.** Harmonized demographic and clinical periodontal characteristics across the 251 unique biological dental plaque metagenomes (212 participants).",
        headers=[
            "Demographic / Clinical Variable",
            "Intact Periodontium (H)",
            "Untreated Periodontitis (P)",
            "Post-SRP Maintenance (M)",
        ],
        rows=[
            ["Unique Biological Metagenomes (*n*)", "161", "51 (12 Study 1 + 39 Study 3)", "39 (Paired 3–4 mo post-SRP)"],
            ["Source Cohorts (NCBI BioProject)", "Study 2 (`PRJNA1160290`)", "Study 1 (`PRJNA1010809`) + Study 3", "Study 3 (`PRJNA1482867`)"],
            ["Age, years (Mean ± SD)", "44.2 ± 14.0 (*n* = 161)", "56.4 ± 13.2 (EHR *n* = 39)", "56.4 ± 13.2 (*n* = 39)"],
            ["Sex: Male / Female (*n*)", "53 / 108", "21 / 18 (EHR *n* = 39)", "21 / 18"],
            ["Ancestry/Ethnicity: AA / CA / HA (*n*)", "44 / 42 / 75", "14 / 12 / 13 (EHR *n* = 39)", "14 / 12 / 13"],
            ["Remaining Natural Teeth (Mean ± SD)", "26.9 ± 2.3 (*n* = 161)", "25.3 ± 3.4 (*n* = 29)", "25.3 ± 3.4 (*n* = 29)"],
            ["Bleeding on Probing, BOP % (Mean ± SD)", "26.0 ± 23.4 (*n* = 161)", "42.4 ± 26.4 (*n* = 36)", "29.2 ± 24.0 (*n* = 27)"],
            ["Modified O'Leary Plaque Index, PI %", "49.6 ± 27.1 (*n* = 146)", "65.6 ± 26.9 (*n* = 24)", "47.3 ± 26.9 (*n* = 22)"],
            ["Sampled Pocket Depth, PD mm (Mean ± SD)", "≤ 3.0 mm (Intact criteria)", "5.7 ± 0.6 (*n* = 39)", "4.4 ± 0.7 (*n* = 38)"],
            ["Sampled Attachment Loss, CAL mm", "0.0 mm (No bone/CAL loss)", "4.4 ± 1.3 (*n* = 39)", "3.7 ± 1.2 (*n* = 38)"],
        ],
        col_widths_pct=[36, 21, 22, 21],
        footnote="Abbreviations: AA, African American; BOP, bleeding on probing; CA, Caucasian American; CAL, clinical attachment level; EHR, electronic health record; HA, Hispanic American; PD, probing pocket depth; PI, plaque index; SD, standard deviation; SRP, scaling and root planing. Eighteen overlapping baseline P profiles (`P70`–`P248`) sequenced in both Study 1 and Study 3 served as the cross-pipeline technical calibration bridge prior to deduplication.",
    )

    doc.add_body(
        "Evaluating sequencing and *de novo* assembly QA across all **269** NovaSeq 6000 PE150 libraries confirmed uniformly high base-call accuracy across cohorts (**Table 2**; per-sample metrics in **Supplementary Table S1**): raw sequencing depth averaged 6.39 ± 0.29 Gbp/sample in Study 2 H (clean Q30 = 91.26 ± 1.22%), 6.20 ± 0.64 Gbp in Study 1 P (Q30 = 92.38 ± 1.44%), 7.96 ± 1.82 Gbp in Study 3 pre-SRP P (Q30 = 92.34 ± 0.80%), and 9.15 ± 1.24 Gbp in Study 3 post-SRP M (Q30 = 92.78 ± 0.50%), representing ~1.92 Tbp of total shotgun sequence. Across the 18 bridge samples re-sequenced between Study 1 and Study 3, clean read GC percentage exhibited near-perfect technical reproducibility (Pearson *r* = 0.973, *p* = 1.46 × 10^−11^), confirming biological specimen identity.",
    )

    doc.add_table(
        "**Table 2.** Predicted open reading frames (ORFs), *MetaGeneMark*/*CD-HIT* non-redundant gene catalog architecture, and functional unigene annotations across cohorts.",
        headers=[
            "Gene Catalog / Annotation Metric",
            "Study 1: Untreated P (2024a)",
            "Study 2: Intact H (2024b)",
            "Study 3: Pre-SRP P (2026)",
            "Study 3: Post-SRP M (2026)",
        ],
        rows=[
            ["Sample-Level Predicted ORFs (Mean ± SD)", "268,277 ± 112,044", "295,849 ± 203,825", "768,192 ± 290,397", "887,863 ± 175,698"],
            ["Study Non-Redundant Gene Catalog ORFs", "1,142,384", "2,221,643", "4,130,756 (Paired P+M)", "Cumulative: **7,494,783**"],
            ["Complete ORFs with Start+Stop Codons", "434,286 (38.02%)", "952,998 (42.90%)", "1,962,775 (47.52%)", "Cumulative: **3,350,059 (44.7%)**"],
            ["Gene Catalog Total Length / Mean ORF / GC%", "678.5 Mbp / 594 bp / 48.74%", "1,366.6 Mbp / 615 bp / 49.36%", "1,921.4 Mbp / 465 bp / 47.24%", "**3,966.6 Mbp / 529 bp / 48.23%**"],
            ["Annotated Unigenes: *eggNOG* / *KEGG* / *CAZy*", "1.05M / 374k / 62.2k", "2.07M / 662k / 113.3k", "2.71M / 708k / 124.6k", "**5.83M / 1.74M / 300.2k**"],
        ],
        col_widths_pct=[32, 17, 17, 17, 17],
        footnote="Abbreviations: CAZy, Carbohydrate-Active Enzymes; eggNOG, Evolutionary Genealogy of Genes: Non-supervised Orthologous Groups; KEGG, Kyoto Encyclopedia of Genes and Genomes; ORF, open reading frame; SD, standard deviation; SRP, scaling and root planing.",
    )

    doc.add_body(
        "Despite identical wet-lab extraction protocols and near-identical read GC% across the 18 technical bridge samples, uncalibrated taxonomic matrices exhibited profound artificial batch separation between *MicroNR 2018* (Studies 1–2) and *MicroNR 2024.03* (Study 3), with a median paired Bray–Curtis dissimilarity of **0.816** (Aitchison distance **108.05**) on identical DNA extracts. Forensic inspection identified two distinct sources of database drift: (i) **17** post-2021 NCBI prokaryotic genus reclassifications (e.g., *Prevotella oris*, *P. buccae*, *P. salivae*, and *P. baroniae* transferred to *Segatella*; *P. pleuritidis* to *Hoylesella*; *Eubacterium timidum* and *E. minutum* to *Mogibacterium*; *Propionibacterium acidifaciens* to *Cutibacterium*; **Supplementary Table S1**), and (ii) human/kit-contaminated bacterial draft assemblies deposited into GenBank between 2019 and 2024 that inflated *Escherichia coli* (0.18% to 4.34%), *Staphylococcus aureus* (0.04% to 1.66%), *Lactobacillus crispatus* (0.01% to 1.67%), and *Burkholderia multivorans* (0.04% to 1.45%) in *MicroNR 2024.03*, creating a ~3.5-fold compositional dilution of native oral taxa [23,24]. Merging NCBI taxonomic synonyms across **7,795** shared species and applying unsupervised feature-wise CLR bridge calibration—estimated strictly from the 18 paired technical replicates without clinical outcome labels—collapsed paired Bray–Curtis dissimilarity on identical samples **7-fold from 0.816 to 0.117** (Aitchison **108.05 to 59.95**) and reduced 18-bridge dissimilarity across **5,654** shared prokaryotic KEGG Orthologs from **0.083 to 0.055** (**Figure 1A**).",
    )

    doc.add_figure(
        os.path.join(FIG_DIR, "Fig1_Continuum_Ordination_and_Diversity.png"),
        "**Figure 1.** Ecological continuum of the human dental plaque metagenome across Intact Periodontium (H), Untreated Periodontitis (P), and Post-SRP Maintenance (M). **(A)** Calibrated Bray–Curtis principal coordinates analysis (PCoA) across all 251 deduplicated biological metagenomes (161 H, 51 P, 39 M; global PERMANOVA *F* = 11.81, *R*^2^ = 8.70%, *p* = 0.0002), demonstrating significant community shift from H to P and partial trajectory reversal in M toward H (*R*^2^ = 3.98%, *p* = 0.0002 for M vs. H). **(B)** Bray–Curtis dissimilarity to the healthy plaque centroid across clinical states (with grey lines connecting the 39 paired Study 3 patients from Pre-SRP P to Post-SRP M). **(C)** Species-level alpha-diversity (Shannon index *H'*) across the 7,795 harmonized cross-cohort species.",
    )

    # --- 2.2 ---
    doc.add_heading(
        "2.2. Gene-Level Architecture: 7.49-Million ORF Pan-Catalog and Individual KEGG Ortholog (KO) Effector Gene Trajectories",
        level=2,
    )
    doc.add_body(
        "Across the three *de novo* assemblies, *MetaGeneMark* prediction and *CD-HIT* clustering (95% nucleotide identity, 90% coverage) generated **1,142,384** non-redundant ORFs (678.52 Mbp; 38.02% complete start+stop codons; mean length 593.95 bp; GC = 48.74%) in Study 1, **2,221,643** ORFs (1,366.61 Mbp; 42.90% complete; mean 615.13 bp; GC = 49.36%) in Study 2, and **4,130,756** ORFs (1,921.42 Mbp; 47.52% complete; mean 465.15 bp; GC = 47.24%) in Study 3—constituting a cumulative pan-cohort resource of **7,494,783** non-redundant ORFs spanning **3,966.55 Mbp (3.97 Gbp)**, with **3,350,059 (44.7%)** full-length genes, **5,826,572** *eggNOG*-annotated unigenes, **1,743,578** *KEGG*-mapped unigenes, and **300,215** *CAZy*-annotated unigenes (**Table 2**; **Supplementary Table S4**).",
        indent=False,
    )
    doc.add_body(
        "To achieve gene-level functional resolution across all 269 profiles, we harmonized individual KEGG Ortholog (`KO`) gene matrices (`8,093` KOs in Study 1, `8,586` in Study 2, `10,843` in Study 3; `7,792` shared KOs) and removed mammalian/eukaryotic homology artifacts, retaining **5,654** shared prokaryotic KOs (**5,078** prevalent in ≥10% of unique metagenomes; full statistics in **Supplementary Table S4**). Subject-blocked mixed-effects `limma` modeling (consensus within-subject correlation *rho* = 0.283) classified prokaryotic effector genes into **623** fully normalized disease genes (Archetype `1a`), **36** partially reduced disease genes (`1b`), **173** refractory dysbiotic/AMR genes (`2`), **586** restored commensal genes (`3`), **316** unrecovered commensal genes (`4`), and **446** therapy-enriched genes (`5a`) (**Table 3**, **Figure 2A**). Specifically, untreated periodontitis exhibited coordinated surges—followed by robust post-SRP suppression—in bacterial chemotaxis and flagellar structural genes (*mcp* `K03406`, M vs. P log~2~FC = −2.45, FDR = 7.7 × 10^−9^; *cheA* `K03407`, log~2~FC = −1.89, FDR = 2.0 × 10^−7^; *fliC* flagellin `K02406`, log~2~FC = −1.74, FDR = 2.2 × 10^−6^; *fliD* `K02407`, log~2~FC = −2.05, FDR = 6.0 × 10^−6^), TonB-dependent outer-membrane heme/iron acquisition (*hmuR*/*cirA* `K16089`, log~2~FC = −1.53, FDR = 1.2 × 10^−8^; *exbB* `K03561`, FDR = 2.5 × 10^−6^), and dissimilatory sulfate-to-H~2~S reduction (*dsrA* `K11180`, P vs. H log~2~FC = +2.73, FDR = 5.5 × 10^−7^, M vs. P log~2~FC = −1.35, FDR = 0.030; *dsrB* `K11181`, M vs. P FDR = 0.0037; *aprB* `K00395`, P vs. H FDR = 2.1 × 10^−5^). Conversely, SRP restored commensal genes governing streptococcal glucan synthesis (*gtfJ* `K23974`, M vs. P log~2~FC = +2.36, FDR = 6.8 × 10^−6^), arginine deiminase transcriptional activation (*arcR* `K21828`, log~2~FC = +1.64, FDR = 0.0036), enterosalivary nitrate/nitrite reduction (*narJ* `K00373`, FDR = 0.0074; *nirK* `K00368`, FDR = 0.034), and commensal heme transport (*hmuT* `K25132`, FDR = 1.1 × 10^−5^). Crucially, whereas mobile class A β-lactamase (*blaTEM* `K18698`), *catA* (`K19271`), and tetracycline efflux *tet35* (`K18218`) fell sharply post-SRP, chromosomally/transposon-borne aminoglycoside phosphotransferase (*aph3-II* `K19300`, M vs. H log~2~FC = +2.69, FDR = 0.0012), glycopeptide resistance sensor (*vanSB* `K18345`, M vs. H log~2~FC = +1.64, FDR = 0.0030), and multidrug efflux fusion protein (*acrE* `K18141`, M vs. H log~2~FC = +1.33, FDR = 0.031) remained significantly elevated in post-SRP plaque relative to healthy controls (**Table 3**, **Figure 2A**).",
    )

    doc.add_table(
        "**Table 3.** Landmark differentially remodeled prokaryotic KEGG Ortholog (`KO`) effector genes across Intact Periodontium (H, *n* = 161), Untreated Periodontitis (P, *n* = 51), and Post-SRP Maintenance (M, *n* = 39).",
        headers=[
            "KO ID (Gene)",
            "Encoded Bacterial Effector Function",
            "P vs. H log~2~FC (FDR)",
            "M vs. P log~2~FC (FDR)",
            "M vs. H log~2~FC (FDR)",
            "Gene Trajectory Archetype",
        ],
        rows=[
            ["`K03406` (*mcp*)", "Methyl-accepting chemotaxis sensor", "+1.86 (1.6 × 10^−7^)", "−2.45 (7.7 × 10^−9^)", "−0.59 (0.17)", "1a. Normalized Disease Gene"],
            ["`K03407` (*cheA*)", "Chemotaxis two-component kinase", "+1.63 (1.1 × 10^−7^)", "−1.89 (2.0 × 10^−7^)", "−0.26 (0.53)", "1a. Normalized Disease Gene"],
            ["`K02406` (*fliC*)", "Bacterial flagellin structural subunit", "+1.49 (1.8 × 10^−6^)", "−1.74 (2.2 × 10^−6^)", "−0.25 (0.55)", "1a. Normalized Disease Gene"],
            ["`K02407` (*fliD*)", "Flagellar hook-associated cap protein 2", "+1.67 (1.4 × 10^−5^)", "−2.05 (6.0 × 10^−6^)", "−0.37 (0.46)", "1a. Normalized Disease Gene"],
            ["`K16089` (*hmuR*)", "Outer-membrane heme/iron receptor", "+1.19 (1.3 × 10^−7^)", "−1.53 (1.2 × 10^−8^)", "−0.34 (0.22)", "1a. Normalized Disease Gene"],
            ["`K11180` (*dsrA*)", "Dissimilatory sulfite reductase α (H~2~S)", "+2.73 (5.5 × 10^−7^)", "−1.35 (0.030)", "+1.38 (0.034)", "1b. Partially Reduced Gene"],
            ["`K00395` (*aprB*)", "Adenylylsulfate reductase β subunit", "+2.58 (2.1 × 10^−5^)", "−1.36 (0.054)", "+1.22 (0.098)", "Sulfate-Reduction Axis"],
            ["`K18698` (*blaTEM*)", "Class A β-lactamase TEM", "+4.07 (5.5 × 10^−8^)", "−5.52 (1.2 × 10^−9^)", "−1.45 (0.11)", "1a. Normalized Disease Gene"],
            ["`K18218` (*tet35*)", "Tetracycline resistance efflux pump", "+1.60 (1.1 × 10^−5^)", "−1.25 (0.0027)", "+0.35 (0.47)", "1a. Normalized Disease Gene"],
            ["`K18141` (*acrE*)", "Multidrug efflux membrane fusion protein", "+2.75 (1.3 × 10^−7^)", "−1.42 (0.016)", "+1.33 (0.031)", "1b. Partially Reduced AMR"],
            ["`K19300` (*aph3-II*)", "Aminoglycoside 3'-phosphotransferase", "+2.21 (0.0013)", "+0.47 (0.59)", "+2.69 (0.0012)", "2. Refractory AMR Gene"],
            ["`K18345` (*vanSB*)", "Glycopeptide resistance sensor kinase", "+1.89 (4.7 × 10^−5^)", "−0.24 (0.68)", "+1.64 (0.0030)", "2. Refractory AMR Gene"],
            ["`K23974` (*gtfJ*)", "Streptococcal glucosyltransferase-J", "−2.19 (1.1 × 10^−6^)", "+2.36 (6.8 × 10^−6^)", "+0.17 (0.80)", "3. Restored Commensal Gene"],
            ["`K25132` (*hmuT*)", "Commensal heme substrate-binding protein", "−1.70 (6.7 × 10^−6^)", "+1.94 (1.1 × 10^−5^)", "+0.24 (0.66)", "3. Restored Commensal Gene"],
            ["`K00373` (*narJ*)", "Nitrate reductase Mo-cofactor chaperone", "−1.39 (4.5 × 10^−6^)", "+0.93 (0.0074)", "−0.46 (0.22)", "3. Restored Commensal Gene"],
            ["`K00368` (*nirK*)", "NO-forming nitrite reductase", "−1.48 (5.4 × 10^−8^)", "+0.66 (0.034)", "−0.82 (0.010)", "3. Restored Commensal Gene"],
            ["`K21828` (*arcR*)", "Arginine deiminase Crp/Fnr regulator", "−0.74 (0.15)", "+1.64 (0.0036)", "+0.91 (0.13)", "5a. Therapy-Enriched Gene"],
        ],
        col_widths_pct=[15, 25, 15, 15, 15, 15],
        footnote="Mixed-effects `limma` CLR linear models across *n* = 251 unique metagenomes blocking on `Subject_ID` (consensus *rho* = 0.283 across 5,078 prevalent prokaryotic KOs) and adjusting for pipeline batch; Benjamini–Hochberg false discovery rate (FDR) reported in parentheses. Full 1,000-KO table in **Supplementary Table S4**.",
    )

    doc.add_figure(
        os.path.join(FIG_DIR, "Fig2_KO_Effector_Genes_and_VFDB_Remodeling.png"),
        "**Figure 2.** Individual KEGG Ortholog (`KO`) effector gene trajectories and paired *VFDB* virulome remodeling. **(A)** CLR log~2~ fold-change heatmap across 18 landmark prokaryotic KO effector genes spanning chemotaxis/motility, sulfate reduction, heme transport, persistent AMR determinants, and restored commensal nitrate/arginine/glucan pathways (*n* = 251 unique profiles). **(B)** Top differentially remodeled *VFDB* virulence factors across 39 paired Study 3 patients from Pre-SRP (P) to 3–4-month Post-SRP Maintenance (M; FDR < 0.05).",
    )

    # --- 2.3 ---
    doc.add_heading(
        "2.3. Phylum-, Genus-, and Species-Level Community Continuum Across Intact Periodontium, Untreated Periodontitis, and Post-SRP Maintenance",
        level=2,
    )
    doc.add_body(
        "Across all **251** unique biological metagenomes, calibrated species-level Bray–Curtis ordination revealed a highly structured, directional trajectory from intact periodontium (H) to untreated periodontitis (P) and post-SRP maintenance (M) (global PERMANOVA *F* = 11.81, *R*^2^ = 8.70%, *p* = 0.0002; ANOSIM *R* = 0.191, *p* = 0.0002; **Figure 1A,B**; **Supplementary Table S2**). Untreated periodontitis diverged strongly from intact periodontium (P vs. H *F* = 16.79, *R*^2^ = 7.40%, *p* = 0.0002)—a finding independently corroborated by a calibration-free sensitivity test restricted exclusively to *NR 2018* profiles (161 Study 2 H vs. 30 Study 1 P: *F* = 10.23, *R*^2^ = 5.14%, *p* = 0.0002). Within Study 3, non-surgical SRP induced a pronounced longitudinal community shift at 3–4 months (subject-stratified paired PERMANOVA *F* = 6.73, *R*^2^ = 8.14%, *p* = 0.0002; ANOSIM *R* = 0.226, *p* = 0.0002) accompanied by ecological pruning of species richness (median 876 to 701 species, paired Wilcoxon *p* = 0.0011) and Shannon diversity (*H'* 4.45 to 4.21, paired *p* = 0.0022; **Figure 1C**). Critically, however, post-SRP maintenance plaque did not fully converge onto intact periodontium, retaining highly significant residual community divergence relative to H (M vs. H PERMANOVA *F* = 8.20, *R*^2^ = 3.98%, *p* = 0.0002; ANOSIM *R* = 0.170, *p* = 0.0002; **Figure 1A,B**). Along the scalar Bray–Curtis Dysbiosis Axis (Dist~H~ − Dist~P~), scores rose from median −0.096 in H to +0.122 in P (*p* = 3.0 × 10^−19^), reversed sharply to −0.011 post-SRP (paired *p* = 8.9 × 10^−8^), yet remained significantly elevated above H (Wilcoxon *p* = 5.3 × 10^−6^; `Age + Sex + Ancestry + Batch` linear mixed model *p* = 0.0047).",
        indent=False,
    )
    doc.add_body(
        "Taxonomic remodeling at the phylum (*n* = 48 phyla, within-subject *rho* = 0.366) and genus (*n* = 557 genera, *rho* = 0.460) levels explained both arms of this partial recovery (**Supplementary Table S4**). *Actinomycetota*—the dominant health-associated phylum—collapsed by more than half from **35.46%** in H to **13.70%** in P (log~2~FC = −1.67, FDR = 1.1 × 10^−19^) and rebounded to **25.43%** post-SRP (M vs. P log~2~FC = +1.50, FDR = 4.5 × 10^−14^; M vs. H FDR = 0.41, complete restoration), driven by genus *Actinomyces* (25.79% → 9.71% → 24.73%; M vs. P FDR = 5.6 × 10^−18^) alongside CLR restoration of *Streptococcus* (M vs. P FDR = 3.0 × 10^−4^; M vs. H FDR = 0.58). Likewise, SRP suppressed *Spirochaetota* (3.24% → 7.67% → 2.27%; M vs. P log~2~FC = −1.29, FDR = 3.9 × 10^−4^; genus *Treponema* 3.83% → 10.97% → 2.54%, FDR = 2.9 × 10^−5^) and fully normalized *Campylobacterota* (1.26% → 1.50% → 0.75%; M vs. H FDR = 0.98). By contrast, four Gram-negative or anaerobic phyla remained persistently elevated in post-SRP plaque relative to H: *Bacteroidota* (17.09% → 31.94% → 27.26%; M vs. H FDR = 1.3 × 10^−9^, reflecting persistent *Prevotella* [9.81%] and *Tannerella* [2.01%] despite partial *Porphyromonas* reduction [6.05% → 2.79%, M vs. P FDR = 0.037]), *Fusobacteriota* (5.66% → 10.36% → 21.00%; M vs. H FDR = 6.8 × 10^−23^), *Synergistota* (0.80% → 3.16% → 1.80%; M vs. H FDR = 4.6 × 10^−6^), and sulfate-reducing *Thermodesulfobacteriota* (0.33% → 1.97% → 0.96%; M vs. H FDR = 4.8 × 10^−8^).",
    )

    # --- 2.4 ---
    doc.add_heading(
        "2.4. Species-Level Trajectory Archetypes Across 636 Oral Taxa: Normalization of Red-Complex Pathogens Versus Refractory Persistence of Filifactor alocis and Secondary Pathobionts",
        level=2,
    )
    doc.add_body(
        "Subject-blocked linear mixed-effects modeling across all **636** prevalent oral species (consensus within-subject correlation *rho* = 0.486; verified in covariate-adjusted models controlling for age, sex, and ancestry; **Supplementary Table S2**) partitioned the subgingival ecosystem into six quantitative disease-to-therapy trajectory archetypes (**Table 4**, **Figure 3A–C**):",
        indent=False,
    )
    doc.add_body(
        "1. **Normalized (`1a`, *n* = 53) and Partially Reduced (`1b`, *n* = 12) Periodontal Pathogens:** Classic red-complex, spirochetal, and sulfate-reducing pathogens surged in untreated periodontitis and contracted sharply after SRP (**Table 4**). *Porphyromonas gingivalis* expanded nearly 3-fold in P (mean 1.26% in H to 3.57% in P; log~2~FC = +2.56, FDR = 1.5 × 10^−6^) and dropped nearly 6-fold post-SRP to **0.63%** (M vs. P log~2~FC = −1.53, FDR = 0.0010), returning to levels statistically indistinguishable from intact periodontium (M vs. H FDR = 0.20). Parallel normalization occurred for *Treponema denticola* (0.74% → 2.33% → 0.49%; M vs. P FDR = 2.7 × 10^−4^, M vs. H FDR = 0.14) and *Treponema socranskii* (0.64% → 1.49% → 0.38%; M vs. P FDR = 6.1 × 10^−5^, M vs. H FDR = 0.91), while *Tannerella forsythia* (1.11% → 4.19% → 1.60%; M vs. P FDR = 0.0066), *Desulfobulbus oralis* (0.39% → 2.06% → 0.99%; M vs. P FDR = 0.019), and *Fretibacterium fastidiosum* (0.45% → 2.02% → 0.95%; M vs. P FDR = 0.048) achieved substantial partial reductions while retaining modest residual elevation above H.",
    )
    doc.add_body(
        "2. **Refractory Dysbiotic Pathobionts (`2`, *n* = 68):** Sixty-eight periodontitis-enriched taxa failed to decline significantly following mechanical debridement (M vs. P FDR ≥ 0.05 or positive shift) and remained significantly enriched in post-SRP plaque relative to H (**Figure 3A,B**). Foremost among these was the Gram-positive, obligately anaerobic rod ***Filifactor alocis***, which surged >3-fold in P (0.33% → 1.13%; log~2~FC = +2.98, FDR = 1.4 × 10^−5^), showed virtually no clearance 3–4 months post-SRP (**0.87%**; M vs. P log~2~FC = −0.32, FDR = 0.65), and remained markedly elevated over H (M vs. H log~2~FC = +2.66, FDR = 0.0088). Co-persisting refractory pathobionts included ***Porphyromonas endodontalis*** (0.68% → 2.02% → 2.11%; M vs. P FDR = 0.81, M vs. H FDR = 0.0060), orange-complex ***Prevotella intermedia*** (1.26% → 2.61% → 1.76%; M vs. P FDR = 0.87, M vs. H FDR = 0.040), and biofilm-bridging ***Fusobacterium nucleatum*** (2.76% → 5.05% → 6.54%; M vs. H FDR = 1.5 × 10^−6^).",
    )
    doc.add_body(
        "3. **Restored Health Commensals (`3`, *n* = 104), Unrecovered Commensals (`4`, *n* = 30), and Therapy-Enriched Colonizers (`5a`, *n* = 48):** Early saccharolytic and nitrate-reducing colonizers depleted in untreated P rebounded vigorously post-SRP, led by *Actinomyces oris* (5.03% → 1.12% → 4.97%; M vs. P FDR = 7.1 × 10^−18^), *Actinomyces johnsonii* (0.55% → 0.19% → 2.66%; FDR = 6.1 × 10^−18^), *Actinomyces naeslundii* (2.71% → 0.64% → 3.10%; FDR = 8.1 × 10^−14^), *Streptococcus sanguinis* (1.34% → 0.35% → 1.04%; FDR = 3.5 × 10^−10^), *Rothia dentocariosa* (FDR = 1.5 × 10^−4^), and *Rothia aeria* (FDR = 1.2 × 10^−4^), whereas 30 health-associated taxa such as *Actinomyces gerencseriae* (2.66% → 0.56% → 0.40%; M vs. H FDR = 0.0079) remained unrecovered at 3–4 months (**Table 4**).",
    )

    doc.add_table(
        "**Table 4.** Representative oral bacterial species across disease-to-therapy trajectory archetypes (*n* = 251 unique plaque metagenomes; mixed-effects CLR models).",
        headers=[
            "Oral Bacterial Species",
            "Mean % H / P / M",
            "P vs. H log~2~FC (FDR)",
            "M vs. P log~2~FC (FDR)",
            "M vs. H log~2~FC (FDR)",
            "Ecological Trajectory",
        ],
        rows=[
            ["*Porphyromonas gingivalis*", "1.26 / 3.57 / 0.63", "+2.56 (1.5 × 10^−6^)", "−1.53 (0.0010)", "+1.03 (0.20)", "1a. Normalized Pathogen"],
            ["*Treponema denticola*", "0.74 / 2.33 / 0.49", "+3.45 (8.1 × 10^−10^)", "−1.98 (2.7 × 10^−4^)", "+1.47 (0.14)", "1a. Normalized Pathogen"],
            ["*Treponema socranskii*", "0.64 / 1.49 / 0.38", "+1.97 (1.8 × 10^−6^)", "−1.86 (6.1 × 10^−5^)", "+0.11 (0.91)", "1a. Normalized Pathogen"],
            ["*Tannerella forsythia*", "1.11 / 4.19 / 1.60", "+3.26 (2.6 × 10^−10^)", "−1.44 (0.0066)", "+1.82 (0.010)", "1b. Partially Reduced"],
            ["*Desulfobulbus oralis*", "0.39 / 2.06 / 0.99", "+5.24 (2.9 × 10^−10^)", "−1.67 (0.019)", "+3.56 (0.0011)", "1b. Partially Reduced"],
            ["*Fretibacterium fastidiosum*", "0.45 / 2.02 / 0.95", "+3.42 (1.2 × 10^−7^)", "−1.13 (0.048)", "+2.29 (0.0051)", "1b. Partially Reduced"],
            ["*Filifactor alocis*", "0.33 / 1.13 / 0.87", "+2.98 (1.4 × 10^−5^)", "−0.32 (0.65)", "+2.66 (0.0088)", "2. Refractory Pathobiont"],
            ["*Porphyromonas endodontalis*", "0.68 / 2.02 / 2.11", "+2.78 (1.5 × 10^−5^)", "−0.17 (0.81)", "+2.61 (0.0060)", "2. Refractory Pathobiont"],
            ["*Prevotella intermedia*", "1.26 / 2.61 / 1.76", "+1.42 (0.0013)", "−0.08 (0.87)", "+1.34 (0.040)", "2. Refractory Pathobiont"],
            ["*Fusobacterium nucleatum*", "2.76 / 5.05 / 6.54", "+0.86 (0.0030)", "+1.06 (2.1 × 10^−5^)", "+1.92 (1.5 × 10^−6^)", "2. Refractory Bridging"],
            ["*Actinomyces oris*", "5.03 / 1.12 / 4.97", "−1.86 (9.5 × 10^−7^)", "+2.92 (7.1 × 10^−18^)", "+1.06 (0.062)", "3. Restored Commensal"],
            ["*Actinomyces naeslundii*", "2.71 / 0.64 / 3.10", "−2.31 (6.4 × 10^−10^)", "+2.43 (8.1 × 10^−14^)", "+0.12 (0.85)", "3. Restored Commensal"],
            ["*Actinomyces johnsonii*", "0.55 / 0.19 / 2.66", "−1.71 (2.3 × 10^−5^)", "+3.13 (6.1 × 10^−18^)", "+1.42 (0.015)", "3. Restored Commensal"],
            ["*Streptococcus sanguinis*", "1.34 / 0.35 / 1.04", "−2.17 (1.9 × 10^−7^)", "+2.29 (3.5 × 10^−10^)", "+0.12 (0.86)", "3. Restored Commensal"],
            ["*Rothia dentocariosa*", "0.46 / 0.12 / 0.43", "−1.81 (3.0 × 10^−4^)", "+1.66 (1.5 × 10^−4^)", "−0.16 (0.84)", "3. Restored Commensal"],
            ["*Rothia aeria*", "0.18 / 0.13 / 0.30", "−1.36 (0.0038)", "+1.55 (1.2 × 10^−4^)", "+0.20 (0.79)", "3. Restored Commensal"],
            ["*Streptococcus cristatus*", "0.35 / 0.44 / 0.45", "+0.13 (0.78)", "+0.98 (0.0038)", "+1.11 (0.038)", "5a. Therapy-Enriched"],
            ["*Actinomyces gerencseriae*", "2.66 / 0.56 / 0.40", "−1.99 (2.6 × 10^−7^)", "+0.48 (0.17)", "−1.51 (0.0079)", "4. Unrecovered Commensal"],
        ],
        col_widths_pct=[22, 16, 15, 16, 15, 16],
        footnote="Calibrated relative abundances (%) and CLR mixed-effects `limma` log~2~ fold-changes (`duplicateCorrelation` blocking on `Subject_ID`, consensus *rho* = 0.486, adjusted for pipeline batch). Full statistics for all 636 prevalent species are provided in **Supplementary Table S2**.",
    )

    doc.add_figure(
        os.path.join(FIG_DIR, "Fig3_Species_Trajectory_Archetypes_and_Biomarkers.png"),
        "**Figure 3.** Two-dimensional species remodeling landscape and trajectory archetypes across 636 prevalent oral species. **(A)** Scatterplot of disease shift (P vs. H CLR log~2~FC, *x*-axis) against non-surgical therapy shift (M vs. P CLR log~2~FC, *y*-axis), highlighting strong inverse restorative remodeling among normalized pathogens (`1a`/`1b`, blue/teal) and restored commensals (`3`, green) alongside non-responsive refractory pathobionts (`2`, red/orange, e.g., *Filifactor alocis*, *Porphyromonas endodontalis*, *Prevotella intermedia*). **(B)** Residual post-SRP dysbiosis relative to intact periodontium (M vs. H CLR log~2~FC). **(C)** Calibrated abundance distributions of flagship normalized, refractory, and restored species across H, P, and M.",
    )

    # --- 2.5 ---
    doc.add_heading(
        "2.5. Complete Post-SRP Restoration of the Antagonistic Streptococcus cristatus / Porphyromonas gingivalis Ecological Switch and Coupling with Gingival Bleeding",
        level=2,
    )
    doc.add_body(
        "Integrating all three cohorts enabled the first evaluation of the *Streptococcus cristatus* to *Porphyromonas gingivalis* (*Sc*/*Pg*) antagonistic ratio across intact health, untreated periodontitis, and longitudinal SRP maintenance (**Figure 4A–D**). Across the 251 unique metagenomes, median log~2~(*Sc*/*Pg*) plunged more than 10-fold (3.40 log~2~ units) from **+0.59** (IQR −2.72 to +2.57) in intact periodontium (H) to **−2.81** (IQR −5.58 to +0.48) in untreated periodontitis (P; Wilcoxon *p* = 3.78 × 10^−5^). Following SRP, paired patient trajectories rebounded by +3.09 log~2~ units to **+0.28** (IQR −2.21 to +2.45; paired Wilcoxon *p* = 5.11 × 10^−5^), driven simultaneously by *P. gingivalis* clearance (FDR = 0.0010) and *S. cristatus* enrichment (M vs. P CLR log~2~FC = +0.98, FDR = 0.0038), restoring the *Sc*/*Pg* balance to complete parity with periodontally intact adults (M vs. H Wilcoxon *p* = 0.98; age-, sex-, ancestry-, and batch-adjusted LMM *p* = 0.89; **Figure 4A**).",
        indent=False,
    )
    doc.add_body(
        "Rather than acting as an isolated two-species interaction, log~2~(*Sc*/*Pg*) polarized the entire subgingival network across all 251 metagenomes (FDR < 0.001; **Figure 4B**), correlating positively with nitrate- and alkali-producing commensals (*Streptococcus sanguinis*, *Actinomyces naeslundii*, *A. oris*, *A. johnsonii*, *Rothia dentocariosa*, and *Corynebacterium matruchotii*) and negatively with proteolytic/sulfidogenic pathobionts (*Tannerella forsythia*, *Treponema denticola*, *Filifactor alocis*, *Fretibacterium fastidiosum*, and *Desulfobulbus oralis*). Consistently, log~2~(*Sc*/*Pg*) correlated strongly and inversely with the microbiome dysbiosis score across all 251 unique metagenomes (Spearman *rho* = −0.651, *p* = 1.17 × 10^−31^; **Figure 4C**), an association that persisted within each clinical state (H: *rho* = −0.673; P: *rho* = −0.650; M: *rho* = −0.633) and after excluding *S. cristatus* and *P. gingivalis* from the dysbiosis calculation (*rho* = −0.620, *p* = 4.46 × 10^−28^). Clinically, across all 224 unique plaque profiles with recorded full-mouth bleeding on probing, log~2~(*Sc*/*Pg*) correlated inversely with gingival bleeding (Spearman *rho* = −0.213, *p* = 0.0013; **Figure 4D**), whereas the microbiome dysbiosis score correlated positively with BOP% (*rho* = +0.291, *p* = 9.68 × 10^−6^) and plaque index PI% (*rho* = +0.205, *p* = 0.0043).",
    )

    doc.add_figure(
        os.path.join(FIG_DIR, "Fig4_Sc_Pg_Antagonistic_Axis_and_Clinical_Recovery.png"),
        "**Figure 4.** Post-SRP recovery of the *Streptococcus cristatus* / *Porphyromonas gingivalis* (*Sc*/*Pg*) abundance ratio, dysbiosis coupling, and clinical associations. **(A)** Distribution and paired trajectories of log~2~(*Sc*/*Pg*) across Intact Periodontium (H, *n* = 161), Untreated Periodontitis (P, *n* = 51), and Post-SRP Maintenance (M, *n* = 39), showing recovery toward reference levels post-SRP (M vs. H *p* = 0.98). **(B)** Pan-cohort Spearman correlation profile linking log~2~(*Sc*/*Pg*) to commensal vs. red/orange-complex and sulfidogenic guilds (*n* = 251, FDR < 0.001). **(C)** Inverse association between log~2~(*Sc*/*Pg*) and the microbiome dysbiosis score (*n* = 251). **(D)** Inverse association between log~2~(*Sc*/*Pg*) and full-mouth bleeding on probing (BOP%, *n* = 224).",
    )

    # --- 2.6 ---
    doc.add_heading(
        "2.6. Ancestral/Ethnic Oral Microbiome Disparities Persist in Untreated Disease but Converge Following Non-Surgical Periodontal Therapy",
        level=2,
    )
    doc.add_body(
        "Linking Study 2's multi-ancestry intact-periodontium cohort (44 AA, 42 CA, 75 HA) with Study 3's previously unstratified longitudinal EHR race/ethnicity records (14 AA, 12 CA, 13 HA) enabled a direct test of whether ancestral/ethnic microbiome disparities persist or resolve following standardized periodontal treatment (**Figure 5A–D**; **Supplementary Table S2**). In **Intact Periodontium (H)**, self-reported ancestry significantly structured plaque beta-diversity (Bray–Curtis PERMANOVA *F* = 2.33, *R*^2^ = 2.87%, *p* = 0.0006; **Figure 5A**): AA adults exhibited higher baseline gingival bleeding (median BOP 32.5% vs. 14.0% in CA and 16.0% in HA), higher species richness, lower protective log~2~(*Sc*/*Pg*) (−0.83 vs. +1.58 in CA), and significantly higher *CARD* antibiotic resistance gene richness (median **41** distinct ARGs in AA vs. **34** in CA and **28** in HA; Kruskal–Wallis *p* < 0.001; **Figure 5D**). In **Untreated Periodontitis (P)**, ancestral/ethnic divergence was **even stronger**, explaining **8.95%** of total community variance (PERMANOVA *F* = 1.77, *p* = 0.0124; ANOSIM *R* = 0.078, *p* = 0.0254). Strikingly, however, 3–4 months after standardized full-mouth **SRP (`M`)**, ancestral/ethnic microbiome divergence **disappeared completely** (PERMANOVA *F* = 0.88, *R*^2^ = 4.65%, *p* = **0.654**; ANOSIM *R* = −0.008, *p* = **0.555**; **Figure 5A–C**), with post-SRP species richness (median 679 AA, 692 CA, 724 HA), Bray–Curtis distance to the healthy centroid (0.541 AA, 0.529 CA, 0.526 HA), and *P. gingivalis* relative abundance (0.54% AA, 0.60% CA, 0.74% HA) equalizing across all three ancestral groups.",
        indent=False,
    )

    doc.add_figure(
        os.path.join(FIG_DIR, "Fig5_Ancestry_Disparities_and_SRP_Convergence.png"),
        "**Figure 5.** Ancestral/ethnic microbiome divergence in health and untreated periodontitis converges after non-surgical periodontal therapy. **(A)** State-stratified Bray–Curtis PERMANOVA variance explained (*R*^2^) across African American (AA), Caucasian American (CA), and Hispanic American (HA) participants, demonstrating significant divergence in Intact Periodontium (H, *p* = 0.0006) and Untreated Periodontitis (P, *R*^2^ = 8.95%, *p* = 0.0124) followed by complete post-SRP convergence in Maintenance (M, *p* = 0.654). **(B,C)** Convergence of community distance to healthy centroid and species richness across AA, CA, and HA following SRP. **(D)** Baseline disparities in *CARD* antibiotic resistance gene (ARG) richness across ancestral groups in NR2018 cohorts.",
    )

    # --- 2.7 ---
    doc.add_heading(
        "2.7. Functional-Level Remodeling Across Carbohydrate-Active Enzymes (CAZy), Prokaryotic KEGG Pathways, eggNOG, Virulence Factors (VFDB), and the Persistent Oral Resistome",
        level=2,
    )
    doc.add_body(
        "Integrating functional annotations across **323** shared *CAZy* enzyme families, **25** Level-2 and **245** Level-3 prokaryotic *KEGG* pathways, **24** *eggNOG* orthologous categories, **548** *VFDB* virulence factors, and *CARD*/*KEGG* resistome modules revealed highly coordinated biochemical restoration alongside a persistent post-therapy resistome scar (**Table 5**, **Figure 6A–C**, **Figure 2B**; **Supplementary Tables S3 and S4**).",
        indent=False,
    )
    doc.add_body(
        "At the glycobiological (*CAZy*) level, **Carbohydrate-Binding Modules (`CBM`)**—which mediate streptococcal and actinomycetal adhesion to salivary pellicle mucins and host glycans—were significantly depleted in untreated periodontitis (P vs. H CLR log~2~FC = −0.193, FDR = 0.0053) and **rebounded completely after SRP** (10.92% → 11.06% → 14.55%; M vs. P log~2~FC = +0.313, FDR = 4.8 × 10^−6^; M vs. H FDR = 0.20; **Figure 6A**). Concurrently, SRP enriched saccharolytic **Glycoside Hydrolases (`GH`)** (41.44% → 45.56% → 56.12%; M vs. P FDR = 1.7 × 10^−5^; mirrored in *eggNOG* category `G: Carbohydrate transport and metabolism`, 6.10% → 5.77% → 8.39%, M vs. P FDR = 1.0 × 10^−13^) and **Carbohydrate Esterases (`CE`)** (FDR = 0.0021), while sharply suppressing **Glycosyl Transferases (`GT`)** involved in Gram-negative lipopolysaccharide (LPS) and capsular biosynthesis (42.42% → 37.31% → 22.03%; M vs. P log~2~FC = −0.686, FDR = 1.5 × 10^−8^).",
    )
    doc.add_body(
        "Across prokaryotic *KEGG* pathways (**Table 5**, **Figure 6B,C**), **Cell motility** (encompassing flagellar assembly `ko02040` and bacterial chemotaxis `ko02030`) nearly doubled in untreated periodontitis (0.71% → 1.22%; log~2~FC = +0.726, FDR = 4.0 × 10^−5^) and **normalized completely following SRP** (0.69%; M vs. P log~2~FC = −0.462, FDR = 0.0064; M vs. H FDR = 0.32). Simultaneously, mechanical debridement restored five core commensal biochemical pillars depleted in disease: oral pH-buffering **Arginine biosynthesis (`ko00220`)** (P vs. H log~2~FC = −0.79, FDR = 1.9 × 10^−8^; M vs. P log~2~FC = +1.14, FDR = 1.8 × 10^−14^; M vs. H FDR = 0.11), enterosalivary **Nitrogen/nitrate metabolism (`ko00910`)** (P vs. H FDR = 1.5 × 10^−7^; M vs. P FDR = 1.9 × 10^−13^; M vs. H FDR = 0.11), assimilatory **Sulfur metabolism (`ko00920`)** (M vs. P FDR = 7.0 × 10^−16^), **Phosphotransferase sugar transport (`ko02060`)** (M vs. P FDR = 1.0 × 10^−15^), and *Actinomycetota* cell-envelope **Lipoarabinomannan biosynthesis (`ko00571`)** (P vs. H FDR = 7.6 × 10^−11^; M vs. P FDR = 9.4 × 10^−11^; M vs. H FDR = 0.94).",
    )
    doc.add_body(
        "Paired *VFDB* virulome profiling across the 39 Study 3 patients (**548** prevalent virulence factors; **175** remodeled at FDR < 0.05; **Figure 2B**; **Supplementary Table S4**) corroborated a decisive shift away from invasive tissue-destructive machinery: **105** virulence factors were significantly suppressed within the post-SRP virulome, led by *Peritrichous flagella* (`VF0732`, log~2~FC = −2.22, FDR = 3.8 × 10^−7^), *Porphyromonas* heme receptor *HmuR* (`VF1250`, log~2~FC = −2.14, FDR = 5.2 × 10^−7^), hemoglobin-binding protein *Hgp* (log~2~FC = −2.37, FDR = 3.2 × 10^−6^), *Type IV pili* (`VF1240`, log~2~FC = −2.31, FDR = 1.6 × 10^−6^), *T. denticola* major outer sheath protein *Msp*, *T. forsythia* surface antigen *BspA*, *K1 capsule* (FDR = 6.3 × 10^−7^), and Gram-negative *O-antigen* endotoxin (FDR = 4.9 × 10^−5^), whereas commensal alkali-generating **Urease** (0.0023% → 0.0146%, log~2~FC = +1.33, FDR = 4.2 × 10^−4^) and *Actinomycetota* cell-wall/regulatory factors (*PhoPQ*, *PcaA*, *DIP1281*) expanded. In stark contrast to motility and central metabolism, however, **`Human Diseases; Drug resistance: antimicrobial`** (`ko01501` β-lactam resistance, `ko01502` vancomycin resistance, and `ko01503` cationic antimicrobial peptide [CAMP] resistance) surged more than 2.5-fold in untreated periodontitis (**1.70% → 4.42%**; P vs. H log~2~FC = +0.717, FDR = 4.0 × 10^−5^) and **persisted unabated after SRP** (M vs. H log~2~FC = **+1.035**, FDR = **4.0 × 10^−5^**; mirrored by *eggNOG* `V: Defense mechanisms`, M vs. H FDR = 4.4 × 10^−4^; **Table 5**, **Figure 6B**).",
    )

    doc.add_table(
        "**Table 5.** Functional remodeling across *CAZy* glycobiology, prokaryotic *KEGG* pathways, *eggNOG* categories, *VFDB* virulence factors, and the antimicrobial resistome.",
        headers=[
            "Database & Functional Pathway / Module",
            "Mean % H / P / M",
            "P vs. H log~2~FC (FDR)",
            "M vs. P log~2~FC (FDR)",
            "M vs. H Status (FDR)",
        ],
        rows=[
            ["*CAZy*: `CBM` (Carbohydrate-Binding Modules)", "10.92 / 11.06 / 14.55", "−0.19 (0.0053)", "+0.31 (4.8 × 10^−6^)", "Restored (0.20)"],
            ["*CAZy*: `GH` (Glycoside Hydrolases)", "41.44 / 45.56 / 56.12", "+0.01 (0.94)", "+0.24 (1.7 × 10^−5^)", "Enriched (<0.001)"],
            ["*CAZy*: `GT` (Glycosyl Transferases, LPS/Capsule)", "42.42 / 37.31 / 22.03", "−0.00 (0.98)", "−0.69 (1.5 × 10^−8^)", "Suppressed (<10^−8^)"],
            ["*KEGG L2*: `Cell motility` (Flagella/Chemotaxis)", "0.71 / 1.22 / 0.69", "+0.73 (4.0 × 10^−5^)", "−0.46 (0.0064)", "Normalized (0.32)"],
            ["*KEGG L3*: `ko00220` Arginine biosynthesis", "0.79 / 0.59 / 0.87", "−0.79 (1.9 × 10^−8^)", "+1.14 (1.8 × 10^−14^)", "Restored (0.11)"],
            ["*KEGG L3*: `ko00910` Nitrogen/nitrate metabolism", "0.52 / 0.41 / 0.58", "−0.68 (1.5 × 10^−7^)", "+1.02 (1.9 × 10^−13^)", "Restored (0.11)"],
            ["*KEGG L3*: `ko00920` Sulfur metabolism", "0.49 / 0.44 / 0.64", "−0.41 (2.4 × 10^−4^)", "+1.08 (7.0 × 10^−16^)", "Enriched (<0.001)"],
            ["*KEGG L3*: `ko02060` PTS sugar transport", "0.86 / 0.61 / 1.11", "−0.62 (4.1 × 10^−6^)", "+1.31 (1.0 × 10^−15^)", "Restored (0.06)"],
            ["*KEGG L3*: `ko00571` Lipoarabinomannan (*Actino.*)", "0.14 / 0.06 / 0.14", "−1.24 (7.6 × 10^−11^)", "+1.26 (9.4 × 10^−11^)", "Restored (0.94)"],
            ["*KEGG L2*: `Drug resistance: antimicrobial`", "1.70 / 4.42 / 3.98", "+0.72 (4.0 × 10^−5^)", "+0.32 (0.068)", "**Persistent (4.0 × 10^−5^)**"],
            ["*eggNOG*: `G` Carbohydrate transport & metabolism", "6.10 / 5.77 / 8.39", "−0.39 (1.0 × 10^−6^)", "+0.64 (1.0 × 10^−13^)", "Enriched (0.032)"],
            ["*eggNOG*: `V` Defense mechanisms (Efflux/AMR)", "2.95 / 3.19 / 3.67", "+0.09 (0.35)", "+0.39 (4.3 × 10^−5^)", "**Persistent (4.4 × 10^−4^)**"],
            ["*VFDB* (Paired S3): *HmuR* / *Hgp* / *Peritrichous flagella*", "— / Pre-SRP / Post-SRP", "Disease Virulome", "−2.14 to −2.37 (<4 × 10^−6^)", "Suppressed Post-SRP"],
            ["*VFDB* (Paired S3): Commensal *Urease*", "— / 0.002% / 0.015%", "Alkali Homeostasis", "+1.33 (4.2 × 10^−4^)", "Restored Post-SRP"],
        ],
        col_widths_pct=[32, 17, 17, 17, 17],
        footnote="CLR linear mixed-effects models across *n* = 251 unique profiles (*CAZy*, *KEGG*, *eggNOG*) and paired subject-blocked models across *n* = 78 Study 3 profiles (*VFDB*). Complete functional tables are provided in **Supplementary Tables S3 and S4**.",
    )

    doc.add_figure(
        os.path.join(FIG_DIR, "Fig6_Functional_CAZy_KEGG_Remodeling.png"),
        "**Figure 6.** Functional remodeling across *CAZy* glycobiology and prokaryotic *KEGG* pathways, contrasting metabolic/motility normalization with persistent antimicrobial resistance. **(A)** *CAZy* class trajectories across H, P, and M showing restoration of Carbohydrate-Binding Modules (`CBM`) and Glycoside Hydrolases (`GH`) alongside suppression of LPS-associated Glycosyl Transferases (`GT`). **(B)** Level-2 prokaryotic *KEGG* remodeling highlighting complete post-SRP normalization of `Cell motility` (M vs. H FDR = 0.32) versus refractory persistence of `Drug resistance: antimicrobial` (M vs. H log~2~FC = +1.035, FDR = 4.0 × 10^−5^). **(C)** Level-3 *KEGG* restoration of Arginine biosynthesis (`ko00220`), Nitrogen/nitrate metabolism (`ko00910`), Sulfur metabolism (`ko00920`), PTS (`ko02060`), and Lipoarabinomannan biosynthesis (`ko00571`).",
    )

    # ==========================================================================
    # 3. DISCUSSION
    # ==========================================================================
    doc.add_heading("3. Discussion", level=1)

    doc.add_heading(
        "3.1. Resolving the Full Disease-to-Maintenance Metagenomic Arc Through Technical Bridge Harmonization",
        level=2,
    )
    doc.add_body(
        "A central challenge in human microbiome research is that individual clinical cohorts rarely span intact health, untreated disease, multi-ethnic population diversity, and longitudinal interventional follow-up simultaneously, while post-hoc pooling of shotgun datasets sequenced across different years is severely confounded by reference database drift [23,24]. By unifying three complementary cohorts (*n* = 269 profiles; 251 unique metagenomes across 212 subjects) collected under an identical clinical protocol and exploiting 18 overlapping baseline periodontitis samples profiled across both *MicroNR 2018-01-02* and *MicroNR 2024.03* releases (microbial subsets of NCBI NR), our study provides two methodological advances with broad relevance for metagenomic meta-analyses. First, we show empirically that uncalibrated comparison of identical dental plaque DNA extracts across 2018 vs. 2024 protein databases produces massive artificial divergence (Bray–Curtis = 0.816), driven both by prokaryotic taxonomic reclassifications [25] and by human/reagent sequence contamination embedded in recent draft bacterial genomes (*E. coli*, *S. aureus*, *L. crispatus*, *B. multivorans*) [23,24]. Second, estimating feature-wise CLR shifts strictly from technical bridge replicates—without touching clinical labels—restored 7-fold taxonomic concordance (Bray–Curtis = 0.117) across all 251 unique biological metagenomes.",
        indent=False,
    )

    doc.add_heading(
        "3.2. Bimodal Ecological Reality of Non-Surgical Therapy: Red-Complex Clearance Versus Refractory Filifactor alocis Persistence",
        level=2,
    )
    doc.add_body(
        "Clinically, scaling and root planing is the gold-standard cornerstone of Phase I periodontal therapy, yet longitudinal clinical trials show that a subset of pockets experience recurrent breakdown during maintenance unless host and microbial risk factors are controlled [21,22,27]. Our species- and gene-level trajectory mapping provides a clear microbiological explanation for this clinical duality. On one hand, SRP successfully dismantled the classic red-complex and spirochetal consortium—normalizing *P. gingivalis* (3.57% → 0.63%), *T. denticola* (2.33% → 0.49%), and *T. socranskii*, reducing *T. forsythia* and sulfate-reducing *D. oralis*, suppressing flagellar/chemotaxis genes (*fliC*, *fliD*, *cheA*, *mcp*), TonB-dependent heme receptors (*hmuR*, *Hgp*), and dissimilatory sulfite reductase (*dsrA*/*dsrB*), and restoring the antagonistic log~2~(*S. cristatus*/*P. gingivalis*) switch (+0.59 → −2.81 → +0.28; M vs. H *p* = 0.89). Together with the rebound of *Actinomyces oris/naeslundii/johnsonii*, *Streptococcus sanguinis*, *Rothia dentocariosa/aeria*, *CAZy* `CBM` adhesins, arginine biosynthesis (`ko00220`, *arcR*), urease, and enterosalivary nitrate reduction (`ko00910`, *narJ*, *nirK*), mechanical debridement re-establishes an oxygenated, pH-buffered, nitric-oxide-generating commensal shield [9–15].",
        indent=False,
    )
    doc.add_body(
        "On the other hand, post-SRP maintenance plaque remained statistically distinct from intact periodontium (*R*^2^ = 3.98%, *p* = 0.0002), anchored by **68** refractory dysbiotic taxa—most prominently ***Filifactor alocis*** (M vs. P FDR = 0.65; M vs. H FDR = 0.0088), ***Porphyromonas endodontalis*** (M vs. H FDR = 0.0060), ***Prevotella intermedia*** (FDR = 0.040), and ***Fusobacterium nucleatum*** (FDR = 1.5 × 10^−6^). *F. alocis* possesses exceptional oxidative-stress resistance, arginine metabolic versatility, neutrophil-subverting exotoxins, and invasive capacity into gingival epithelial cells and dentinal tubules [7,28,29], allowing it to survive mechanical curettage and re-oxygenation far more effectively than *P. gingivalis* or *T. denticola*. Similarly, *F. nucleatum* expresses RadD, Fap2, and FadA adhesins that promiscuously coaggregate early streptococci/actinomycetes with late anaerobic pathobionts [30]. When *F. nucleatum*, *F. alocis*, and *P. intermedia* remain embedded in post-SRP biofilm scaffolds, any lapse in maintenance oral hygiene or rebound in gingival crevicular fluid flow can rapidly re-recruit red-complex pathogens.",
    )

    doc.add_heading(
        "3.3. Therapeutic Equalization of Ancestral/Ethnic Oral Microbiome Disparities",
        level=2,
    )
    doc.add_body(
        "One of the most translationally consequential findings of this meta-analysis is the trajectory of racial/ethnic microbiome disparities across health, untreated disease, and standardized therapy. Consistent with epidemiologic disparities in periodontitis burden [2,17,18], self-reported AA, CA, and HA adults exhibited statistically significant microbiome divergence in intact periodontium (*p* = 0.0006; including lower *Sc*/*Pg* ratio and higher baseline BOP% and *CARD* ARG richness in AA participants) that widened substantially in untreated periodontitis (*R*^2^ = 8.95%, *p* = 0.0124). Yet 3–4 months after standardized non-surgical SRP and oral hygiene instruction at the same academic clinic, ancestral/ethnic divergence in plaque community structure vanished completely (PERMANOVA *p* = 0.654; ANOSIM *R* = −0.008, *p* = 0.555). This post-therapy convergence provides compelling metagenomic evidence that racial and ethnic differences in subgingival dysbiosis are predominantly driven by modifiable ecological, environmental, and care-access determinants rather than fixed host-genetic incompatibilities—underscoring that equitable access to preventive and non-surgical periodontal care can biologically close oral microbiome health disparities [17,18].",
        indent=False,
    )

    doc.add_heading(
        "3.4. The Persistent Post-SRP Oral Resistome Scar and Implications for Periodontal Maintenance",
        level=2,
    )
    doc.add_body(
        "Whereas mechanical debridement normalized bacterial motility and core metabolic pathways, antimicrobial resistance pathways (`KEGG Drug resistance: antimicrobial`, M vs. H FDR = 4.0 × 10^−5^; *eggNOG* `V: Defense mechanisms`, FDR = 4.4 × 10^−4^) and specific chromosomal/transposon-associated AMR determinants (*aph3-II*, *vanSB*, *acrE*) persisted in post-SRP plaque even without systemic antibiotic administration in Study 3 [20,31,32]. In oral biofilms, dense extracellular DNA matrices and conjugative transposons (e.g., Tn*916*/Tn*1545* and *Bacteroidota* mobilizable elements carried by *Prevotella*, *Fusobacterium*, and oral streptococci) stably maintain multidrug efflux pumps and aminoglycoside/macrolide/tetracycline resistance cassettes across commensal and pathobiont hosts [31–33]. Clinically, this persistent resistome scar cautions against empirical, repeated use of systemic or local broad-spectrum antibiotics during routine maintenance and favors targeted ecological or host-modulatory strategies (e.g., arginine/prebiotic nitrate supplementation, *S. cristatus* ArcA-inspired therapeutics, or targeted antiseptic/photodynamic biofilm disruption) to counter refractory pathobiont persistence without further enriching the subgingival resistome.",
        indent=False,
    )

    doc.add_heading("3.5. Limitations", level=2)
    doc.add_body(
        "Several limitations warrant consideration. First, while Study 3 provided paired longitudinal sampling before and 3–4 months after SRP, intact-periodontium controls (Study 2) were cross-sectional and younger on average than periodontitis patients (44.2 vs. 56.4 years); however, all primary dysbiosis, species, and *Sc*/*Pg* findings remained robust in linear mixed-effects sensitivity models explicitly adjusting for age, sex, and ancestry, as well as in uncalibrated within-*NR 2018* comparisons. Second, post-SRP follow-up was evaluated at 3–4 months; longer 12-to-24-month longitudinal cohorts are needed to test whether persistent *F. alocis* and *P. endodontalis* carriage prospectively predicts clinical attachment loss recurrence. Third, shotgun metagenomics measures functional gene potential rather than active transcription; integrating paired metatranscriptomics and crevicular metabolomics will further clarify *in vivo* expression of persistent resistome and pathobiont effectors.",
        indent=False,
    )

    # ==========================================================================
    # 4. MATERIALS AND METHODS
    # ==========================================================================
    doc.add_heading("4. Materials and Methods", level=1)

    doc.add_heading("4.1. Study Design, Ethical Approval, and Clinical Cohorts", level=2)
    doc.add_body(
        "This individual participant data (IPD) shotgun metagenomic meta-analysis integrated three clinical dental plaque cohorts recruited at the School of Dentistry, The University of Texas Health Science Center at Houston (UTHealth Houston) under Institutional Review Board protocol `HSC-DB-17-0636` in accordance with the Declaration of Helsinki [16,19,20]. Written informed consent was obtained from all participants prior to enrollment. Across all cohorts, exclusion criteria included systemic antibiotic therapy within the preceding 3–6 months, current pregnancy or lactation, uncontrolled systemic immunosuppressant/autoimmune conditions, and prior periodontal surgery within the study quadrant. Comprehensive clinical periodontal charting recorded probing pocket depth (PD, mm), clinical attachment level (CAL, mm), full-mouth bleeding on probing (BOP, %), modified O'Leary plaque index (PI, %), remaining natural teeth, age, sex, and self-reported ancestry/ethnicity (African American [AA], Caucasian American [CA], or Hispanic American [HA]).",
        indent=False,
    )
    doc.add_body(
        "**Study 1** (`PRJNA1010809`) comprised **30** untreated generalized Stage II/III periodontitis (`P`) patients stratified by baseline *S. cristatus* / *P. gingivalis* plaque qPCR/metagenomic ratio (`G1` < 1, *n* = 14; `G2` > 100, *n* = 16) [16]. **Study 2** (`PRJNA1160290`, BioSamples `SAMN43928044`–`SAMN43928204`) comprised **161** adults with an intact periodontium (`H`: PD ≤ 3.0 mm, CAL = 0 mm, no radiographic alveolar bone loss; clinical gingival health or localized/generalized gingivitis on an intact periodontium) spanning **44 AA, 42 CA, and 75 HA** participants [19]. **Study 3** (`PRJNA1482867`) comprised **39** Stage II/III periodontitis patients (**14 AA, 12 CA, 13 HA**) sampled longitudinally at baseline prior to treatment (`P`, *n* = 39) and at 3–4 months (`M`, *n* = 39; **78** paired profiles total) following standardized full-mouth non-surgical scaling and root planing (SRP) using ultrasonic and hand Gracey curettes plus standardized oral hygiene instruction [20]. Cross-cohort identifier auditing confirmed **18** overlapping baseline `P` specimens (`P70`–`P248`) analyzed in both Study 1 and Study 3, yielding **251** unique biological metagenomes across **212** subjects (**Supplementary Table S1**).",
    )

    doc.add_heading(
        "4.2. Dental Plaque Sampling, DNA Extraction, NovaSeq 6000 Shotgun Sequencing, and Quality Control",
        level=2,
    )
    doc.add_body(
        "Following cotton-roll isolation and gentle air-drying to avoid salivary contamination, supragingival/subgingival dental plaque was collected using sterile periodontal curettes/endodontic paper points from representative intact sites (Study 2) or the deepest periodontal pockets (PD ≥ 5 mm; Studies 1 and 3, re-sampling the identical index sites 3–4 months post-SRP in Study 3), suspended in Tris-EDTA buffer, and stored at −80 °C [16,19,20]. Total genomic DNA was extracted using standardized enzymatic-mechanical lysis, quantified by Qubit fluorometry and real-time qPCR, and sheared by Covaris ultrasonication to ~350 bp fragments. Paired-end 150 bp (`PE150`) libraries were sequenced on Illumina NovaSeq 6000 instruments at Novogene. Raw reads were quality-filtered using `Readfq` (v8; Studies 1–2) or `fastp` (v0.23.1; Study 3) to remove adapter-contaminated and low-quality reads, and aligned against the human reference genome (`GRCh38`/`hg38`) using `Bowtie2` (v2.2.4; `--end-to-end --sensitive -I 200 -X 400`) [34] to filter host-derived human reads and quantify sample-level host-DNA shedding (`Host_DNA_Est_pct`).",
        indent=False,
    )

    doc.add_heading(
        "4.3. De Novo Metagenomic Assembly, Non-Redundant Gene Catalog Construction, and Multi-Database Annotation",
        level=2,
    )
    doc.add_body(
        "Host-depleted clean reads were assembled *de novo* per sample (plus mixed assembly of unutilized reads in Studies 1–2) using `MEGAHIT` (`--presets meta-large`, v1.0.4 in Studies 1–2; v1.2.9 in Study 3, retaining scaftigs ≥500 bp) [35]. Open reading frames (ORFs ≥100 nt) were predicted using `MetaGeneMark` (v2.10 / v3.05) [36] and clustered per cohort into non-redundant unigene catalogs using `CD-HIT` (v4.5.8; `-c 0.95 -G 0 -aS 0.9 -g 1 -d 0`; 95% nucleotide identity, 90% alignment coverage) [37]. Gene abundances were quantified by mapping clean microbial reads back to each catalog with `Bowtie2` (v2.2.4, filtering genes with ≤2 mapped reads per sample), normalizing read counts by gene length (*L*) as relative abundance *G*~k~ = (*r*~k~ / *L*~k~) / Σ~i~ (*r*~i~ / *L*~i~). For taxonomic profiling, unigenes were aligned via `DIAMOND` (`blastp`, *e*-value ≤ 10^−5^; v0.9.9.110 in Studies 1–2; v2.1.6 in Study 3) [38] against Novogene's *MicroNR* database—comprising bacterial, archaeal, fungal, and viral protein sequences extracted from NCBI's non-redundant (*NR*) database (release *2018-01-02* in Studies 1–2; release *2024.03* in Study 3)—followed by lowest-common-ancestor (`LCA`) taxonomic assignment in `MEGAN`. Functional annotation was performed via `DIAMOND` (`blastp`, *e*-value ≤ 10^−5^, best-hit HSP > 60 bits) against the Kyoto Encyclopedia of Genes and Genomes (`KEGG` pathways and `KO` orthologs; v2018-01-01 / v2024.03), Evolutionary Genealogy of Genes: Non-supervised Orthologous Groups (`eggNOG` v4.5 / v5.0), Carbohydrate-Active Enzymes (`CAZy` v201801 / v2023.03 / v2024.03), Virulence Factor Database (`VFDB` v2024.06, Study 3), and Comprehensive Antibiotic Resistance Database (`CARD` Resistance Gene Identifier `RGI`, *e*-value < 10^−30^).",
        indent=False,
    )

    doc.add_heading(
        "4.4. Taxonomic Synonym Harmonization and Unsupervised 18-Sample Bridge CLR Calibration",
        level=2,
    )
    doc.add_body(
        "To eliminate artificial cross-cohort drift between *MicroNR 2018-01-02* and *MicroNR 2024.03*, post-2021 NCBI prokaryotic binomial reclassifications (17 oral species synonyms, including *Prevotella* → *Segatella*/*Hoylesella*, *Eubacterium* → *Mogibacterium*, and *Propionibacterium* → *Cutibacterium*) were unified to canonical species names (**Supplementary Table S1**), and matrices were intersected across shared features (**7,795** species, **48** phyla, **557** genera, **323** *CAZy* families, **245** prokaryotic *KEGG* L3 pathways, **24** *eggNOG* categories, and **5,654** prokaryotic *KEGG* `KO` orthologs after excluding mammalian/eukaryotic homology hits). Using the **18** exact technical bridge samples (*b* = 1, ..., 18) profiled on both pipelines, we computed centered log-ratio (`CLR`, pseudocount 10^−6^ after total-sum scaling `TSS`) coordinates and estimated the unsupervised feature-wise pipeline offset Δ~j~ = (1/18) Σ~b=1..18~ (CLR~j,b~^2024^ − CLR~j,b~^2018^) without utilizing clinical group labels. Subtracting Δ~j~ from *MicroNR 2024* profiles and mapping back to the probability simplex via softmax *p*~j,i~ = exp(CLR~j,i~^cal^) / Σ~m~ exp(CLR~m,i~^cal^) yielded calibrated relative abundances and CLR matrices across the **251** deduplicated biological metagenomes.",
        indent=False,
    )

    doc.add_heading(
        "4.5. Ecological Ordination and Subject-Blocked Mixed-Effects Statistical Modeling",
        level=2,
    )
    doc.add_body(
        "Species richness, Shannon diversity (*H'*), Pielou evenness, Bray–Curtis dissimilarity, and Aitchison distance were analyzed in `R` (v4.3.3; `vegan` v2.6). Permutational multivariate analysis of variance (`PERMANOVA`, `adonis2`, 4,999 permutations; stratified by `Subject_ID` for paired M vs. P tests) and `ANOSIM` quantified community variance across clinical states and ancestral groups. Differential abundance across **H**, **P**, and **M** was modeled on CLR-transformed matrices using empirical Bayes linear mixed-effects models (`limma` v3.58 `lmFit` + `duplicateCorrelation` blocking on `Subject_ID` as random effect and adjusting for `Pipeline_Batch`, plus multivariable `nlme::lme` sensitivity models adjusting for `Age + Sex + Ancestry + Pipeline_Batch`). Multiple testing was controlled via Benjamini–Hochberg false discovery rate (`FDR` < 0.05). Trajectory archetypes across H → P → M were defined systematically: `1a` Normalized Pathogen (P > H at FDR < 0.05, M < P at FDR < 0.05, M vs. H FDR ≥ 0.05); `1b` Partially Reduced Pathogen (P > H, M < P, M > H all FDR < 0.05); `2` Refractory Dysbiotic (P > H and M > H at FDR < 0.05, M vs. P non-negative or FDR ≥ 0.05); `3` Restored Commensal (P < H and M > P at FDR < 0.05); `4` Unrecovered Commensal (P < H and M < H at FDR < 0.05, M vs. P FDR ≥ 0.05); and `5a`/`5b` Therapy-Enriched/Depleted.",
        indent=False,
    )

    # ==========================================================================
    # 5. CONCLUSIONS
    # ==========================================================================
    doc.add_heading("5. Conclusions", level=1)
    doc.add_body(
        "By harmonizing **269** shotgun dental plaque metagenomes (**251** unique biological specimens across **212** participants and **7.49 million** non-redundant ORFs) via an exact 18-sample technical calibration bridge, this IPD meta-analysis resolves the multi-scale ecological, gene-level, and functional trajectory of human periodontitis and non-surgical periodontal therapy. Scaling and root planing restores the protective *S. cristatus* / *P. gingivalis* switch along with commensal *Actinomycetota*/*Streptococcus* guilds and `CBM`, arginine (`ko00220`), and nitrate (`ko00910`) metabolic networks, and **completely equalizes baseline racial/ethnic microbiome disparities across African American, Caucasian American, and Hispanic American adults**. Nevertheless, post-SRP maintenance plaque retains a distinct residual signature anchored by **68** refractory pathobionts—most notably *Filifactor alocis*, *Porphyromonas endodontalis*, *Prevotella intermedia*, and *Fusobacterium nucleatum*—and a persistent antimicrobial resistome scar, highlighting refractory pathobionts and the subgingival resistome as priority targets for long-term periodontal maintenance.",
        indent=False,
    )

    # ==========================================================================
    # MANUSCRIPT BACK MATTER
    # ==========================================================================
    doc.add_heading("Back Matter", level=1)

    back_matter = [
        (
            "**Supplementary Materials:** The following supporting datasets and statistical workbooks accompany this manuscript: "
            "**Table S1** (`Table_S1_Complete_Patient_Metadata_and_Sequencing_QA.xlsx`: Cohort QA summary, complete per-sample patient clinical metadata, SRA BioProject/BioSample accessions, and NovaSeq sequencing/assembly metrics for all 269 profiles, 251 unique biological samples, and 18 bridge replicates); "
            "**Table S2** (`Table_S2_Ecological_and_Species_MetaAnalysis.xlsx`: Alpha/beta diversity PERMANOVA summary, mixed-effects `limma` and covariate-adjusted trajectory statistics for all 636 prevalent oral species, *S. cristatus*/*P. gingivalis* network correlations, and ancestry-stratified analyses); "
            "**Table S3** (`Table_S3_Functional_and_ML_MetaAnalysis.xlsx`: Full differential statistics for *CAZy* classes/families/ECs, prokaryotic *KEGG* L2/L3 pathways, *eggNOG* categories, and *CARD* resistome summary); "
            "**Table S4** (`Table_S4_Gene_Catalog_KO_Orthologs_Phylum_Genus_and_VFDB.xlsx`: Non-redundant gene catalog architecture across cohorts, phylum and genus mixed-effects trajectories, top 1,000 prokaryotic *KEGG* `KO` effector gene trajectories, and paired Study 3 *VFDB* virulence factor remodeling)."
        ),
        (
            "**Author Contributions:** Conceptualization, B.-Y.W. and Q.W.; methodology, Q.W. and B.-Y.W.; software, formal analysis, data curation, and visualization, Q.W.; clinical investigation and sample collection, B.-Y.W. and clinical co-authors; writing—original draft preparation, Q.W. and B.-Y.W.; writing—review and editing, all co-authors; funding acquisition, B.-Y.W. and Q.W. All authors will review and approve the final version of the manuscript prior to submission."
        ),
        (
            "**Funding:** This research was supported by the National Institute of Dental and Craniofacial Research (NIDCR) and National Institute on Minority Health and Health Disparities (NIMHD) of the National Institutes of Health [grant numbers to be finalized by co-authors prior to submission]."
        ),
        (
            "**Institutional Review Board Statement:** All clinical study procedures were conducted in accordance with the Declaration of Helsinki and approved by the Committee for the Protection of Human Subjects (Institutional Review Board) of The University of Texas Health Science Center at Houston (protocol code `HSC-DB-17-0636`)."
        ),
        (
            "**Informed Consent Statement:** Written informed consent was obtained from all participants involved in the three component clinical cohorts."
        ),
        (
            "**Data Availability Statement:** Raw shotgun metagenomic sequencing reads for all three cohorts are publicly deposited in the NCBI Sequence Read Archive (SRA) under BioProject accessions `PRJNA1010809` (Study 1), `PRJNA1160290` (`SAMN43928044`–`SAMN43928204`, Study 2), and `PRJNA1482867` (Study 3). All harmonized analysis scripts (`01_harmonize_data.R`–`06_build_manuscript_docx.py`) and processed statistical tables are provided in the study repository and Supplementary Materials."
        ),
        (
            "**Conflicts of Interest:** The authors declare no conflicts of interest."
        ),
    ]
    for bm in back_matter:
        doc.add_paragraph(
            bm,
            align="both",
            space_before=30,
            space_after=80,
            line_spacing=250,
            font_size_pt=9.0,
        )

    # ==========================================================================
    # REFERENCES (Numbered Format)
    # ==========================================================================
    doc.add_heading("References", level=1)

    refs = [
        "1. Papapanou, P.N.; Sanz, M.; Buduneli, N.; Dietrich, T.; Feres, M.; Fine, D.H.; Flemmig, T.F.; Garcia, R.; Giannobile, W.V.; Graziani, F.; et al. Periodontitis: Consensus report of workgroup 2 of the 2017 World Workshop on the Classification of Periodontal and Peri-Implant Diseases and Conditions. *J. Clin. Periodontol.* **2018**, *45* (Suppl. S20), S162–S170.",
        "2. Eke, P.I.; Thornton-Evans, G.O.; Wei, L.; Borgnakke, W.S.; Dye, B.A.; Genco, R.J. Periodontitis in US Adults: National Health and Nutrition Examination Survey 2009–2014. *J. Am. Dent. Assoc.* **2018**, *149*, 576–588.e6.",
        "3. Hajishengallis, G.; Chavakis, T. Local and systemic mechanisms linking periodontal disease and inflammatory comorbidities. *Nat. Rev. Immunol.* **2021**, *21*, 426–440.",
        "4. Lamont, R.J.; Koo, H.; Hajishengallis, G. The oral microbiota: Dynamic communities and host interactions. *Nat. Rev. Microbiol.* **2018**, *16*, 745–759.",
        "5. Hajishengallis, G.; Lamont, R.J. Polymicrobial communities in periodontal disease: Their quasi-organismal nature and dialogue with the host. *Periodontol. 2000* **2021**, *86*, 210–230.",
        "6. Socransky, S.S.; Haffajee, A.D.; Cugini, M.A.; Smith, C.; Kent, R.L., Jr. Microbial complexes in subgingival plaque. *J. Clin. Periodontol.* **1998**, *25*, 134–144.",
        "7. Aruni, A.W.; Mishra, A.; Dou, Y.; Chioma, O.; Hamilton, B.N.; Fletcher, H.M. *Filifactor alocis*—A new emerging periodontal pathogen. *Microbes Infect.* **2015**, *17*, 517–530.",
        "8. Cross, K.L.; Chirania, P.; Xiong, W.; Beall, C.J.; Elkins, J.G.; Giannone, R.J.; Griffen, A.L.; Gussa, A.M.; Hettich, R.L.; Joshi, S.S.; et al. Insights into the evolution of host association through the isolation and characterization of a novel human periodontal pathobiont, *Desulfobulbus oralis*. *mBio* **2018**, *9*, e02061-17.",
        "9. Xie, H.; Cook, G.S.; Costerton, J.W.; Bruce, G.; Rose, T.M.; Lamont, R.J. Intergeneric communication in dental plaque biofilms. *J. Bacteriol.* **2000**, *182*, 7067–7069.",
        "10. Wu, J.; Lin, X.; Xie, H. Regulation of *Porphyromonas gingivalis* virulence by *Streptococcus cristatus* arginine deiminase. *J. Med. Microbiol.* **2009**, *58*, 1391–1397.",
        "11. Ho, M.-H.; Lamont, R.J.; Xie, H. Identification of *Streptococcus cristatus* peptides that repress expression of virulence genes in *Porphyromonas gingivalis*. *Sci. Rep.* **2017**, *7*, 1413.",
        "12. Nascimento, M.M.; Alvarez, A.J.; Huang, X.; Browngardt, C.; Jenkins, R.; Sinhoreti, M.C.; Ribeiro, A.P.D.; Dilbone, D.A.; Richards, V.P.; Garrett, T.J.; et al. Metabolic profile of supragingival plaque exposed to arginine and fluoride. *J. Dent. Res.* **2019**, *98*, 1245–1252.",
        "13. Rosier, B.T.; Buetas, E.; Moya-Gonzalvez, E.M.; Artacho, A.; Mira, A. Nitrate as a potential prebiotic for the oral microbiome. *Sci. Rep.* **2020**, *10*, 12895.",
        "14. Vanhatalo, A.; Blackwell, J.R.; L'Heureux, J.E.; Williams, D.W.; Smith, A.; van der Giezen, M.; Winyard, P.G.; Kelly, J.; Jones, A.M. Nitrate-responsive oral microbiome modulates nitric oxide homeostasis and blood pressure in humans. *Free Radic. Biol. Med.* **2018**, *124*, 21–30.",
        "15. Mark Welch, J.L.; Rossetti, B.J.; Rieken, C.W.; Dewhirst, F.E.; Borisy, G.G. Biogeography of a human oral microbiome at the micron scale. *Proc. Natl. Acad. Sci. USA* **2016**, *113*, E791–E800.",
        "16. Wang, B.-Y.; Wu, J.; Lamont, R.J.; Lin, X.; Xie, H.; Wang, Q.; et al. Oral microbiome associated with differential ratios of *Porphyromonas gingivalis* and *Streptococcus cristatus*. *Microbiol. Spectr.* **2024**, *12*, e03482-23. https://doi.org/10.1128/spectrum.03482-23.",
        "17. Borrell, L.N.; Crawford, N.D. Socioeconomic position indicators and periodontitis: Examining the evidence. *Periodontol. 2000* **2012**, *58*, 69–83.",
        "18. Hoffmann, T.; Albandar, J.M. Global epidemiology of periodontal diseases in racially and ethnically diverse populations. *Periodontol. 2000* **2023**, *93*, 7–25.",
        "19. Wang, Q.; Wang, B.-Y.; et al. Diversity and Characteristics of the Oral Microbiome Associated with Self-Reported Ancestral/Ethnic Groups. *Int. J. Mol. Sci.* **2024**, *25*, 13303. https://doi.org/10.3390/ijms252413303.",
        "20. Wang, B.-Y.; Wang, Q.; et al. Effects of Non-Surgical Periodontal Therapy on Dental Plaque Microbiome. *Int. J. Mol. Sci.* **2026**, *27*, 6584. https://doi.org/10.3390/ijms27156584.",
        "21. Sanz, M.; Herrera, D.; Kebschull, M.; Chapple, I.; Jepsen, S.; Beglundh, T.; Sculean, A.; Tonetti, M.S. Treatment of stage I–III periodontitis—The EFP S3 level clinical practice guideline. *J. Clin. Periodontol.* **2020**, *47* (Suppl. S22), 4–60.",
        "22. Shi, B.; Chang, M.; Martin, J.; Mitreva, M.; Lux, R.; Klokkevold, P.; Sodergren, E.; Weinstock, G.M.; Haake, S.K.; Li, H. Dynamic changes in the subgingival microbiome and their potential for diagnosis and prognosis of periodontitis. *mBio* **2015**, *6*, e01926-14.",
        "23. Breitwieser, F.P.; Pertea, M.; Zimin, A.V.; Salzberg, S.L. Human contamination in bacterial genomes has created thousands of spurious proteins. *Genome Res.* **2019**, *29*, 954–960.",
        "24. Gihawi, A.; Ge, Y.; Lu, J.; Puiu, D.; Xu, A.; Cooper, C.S.; Brewer, D.S.; Pertea, M.; Salzberg, S.L. Major data analysis errors invalidate cancer microbiome findings. *mBio* **2023**, *14*, e01607-23.",
        "25. Oren, A.; Garrity, G.M. Valid publication of the names of forty-two phyla of prokaryotes. *Int. J. Syst. Evol. Microbiol.* **2021**, *71*, 005056.",
        "26. Silva, L.M.; Doyle, A.D.; Greenwell-Wild, T.; Dutzan, N.; Tran, C.L.; Abusleme, L.; Juang, L.J.; Leung, J.; Sowerby, J.M.; Moutsopoulos, N.M.; et al. Fibrin is a critical regulator of neutrophil effector function at the oral mucosal barrier. *Science* **2021**, *374*, eabl5450.",
        "27. Johnston, W.; Rosier, B.T.; Artacho, A.; Paterson, M.; Piela, K.; Delaney, C.; Brown, J.L.; Ramage, G.; Mira, A.; Culshaw, S. Mechanical biofilm disruption causes microbial and immunological shifts in periodontitis patients. *Sci. Rep.* **2021**, *11*, 9796.",
        "28. Armstrong, C.L.; Miralda, I.; Neff, A.C.; Tian, S.; Vashishta, A.; Perez, L.; Lamont, R.J.; Uriarte, S.M. *Filifactor alocis* promotes macrophage survival and modulates human neutrophil antimicrobial responses. *Infect. Immun.* **2018**, *86*, e00589-18.",
        "29. Razooqi, Z.; Tjaderhane, L.; Hoglund Aberg, C.; Belibasakis, G.N.; Oscarsson, J. RTX toxin FtxA of *Filifactor alocis* and its role in periodontal pathobiology. *Pathogens* **2022**, *11*, 1425.",
        "30. Brennan, C.A.; Garrett, W.S. *Fusobacterium nucleatum*—Symbiont, opportunist and oncobacterium. *Nat. Rev. Microbiol.* **2019**, *17*, 156–166.",
        "31. Moraes, L.C.; Lang, P.M.; Arcanjo, R.A.; Rampelotto, P.H.; Fatturi-Parolo, C.C.; Ferreira, M.B.C.; Montagner, F. Microbial ecology and resistome of the human oral cavity: Implications for periodontal therapy. *J. Oral Microbiol.* **2022**, *14*, 2046308.",
        "32. Sukumar, S.; Roberts, A.P.; Martin, F.E.; Adler, C.J. Metagenomic insights into transferable antibiotic resistance in oral bacteria. *J. Dent. Res.* **2016**, *95*, 969–976.",
        "33. Escapa, I.F.; Chen, T.; Huang, Y.; Gajare, P.; Dewhirst, F.E.; Lemon, K.P. New insights into human nostril microbiome from the expanded Human Oral Microbiome Database (eHOMD): A resource for the microbiome of the human aerodigestive tract. *mSystems* **2018**, *3*, e00187-18.",
        "34. Langmead, B.; Salzberg, S.L. Fast gapped-read alignment with Bowtie 2. *Nat. Methods* **2012**, *9*, 357–359.",
        "35. Li, D.; Liu, C.-M.; Luo, R.; Sadakane, K.; Lam, T.-W. MEGAHIT: An ultra-fast single-node solution for large and complex metagenomics assembly via succinct *de Bruijn* graph. *Bioinformatics* **2015**, *31*, 1674–1676.",
        "36. Zhu, W.; Lomsadze, A.; Borodovsky, M. *Ab initio* gene identification in metagenomic sequences. *Nucleic Acids Res.* **2010**, *38*, e132.",
        "37. Fu, L.; Niu, B.; Zhu, Z.; Wu, S.; Li, W. CD-HIT: Accelerated for clustering the next-generation sequencing data. *Bioinformatics* **2012**, *28*, 3150–3152.",
        "38. Buchfink, B.; Xie, C.; Huson, D.H. Fast and sensitive protein alignment using DIAMOND. *Nat. Methods* **2015**, *12*, 59–60.",
    ]
    for ref in refs:
        doc.add_paragraph(
            ref,
            align="both",
            space_before=15,
            space_after=45,
            line_spacing=235,
            font_size_pt=8.8,
        )

    doc.save(OUT_DOCX)
    print(f"SUCCESS: Saved manuscript to {OUT_DOCX} ({os.path.getsize(OUT_DOCX) / (1024*1024):.2f} MB)")


if __name__ == "__main__":
    build_manuscript()