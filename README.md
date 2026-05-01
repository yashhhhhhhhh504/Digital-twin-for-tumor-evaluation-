# Digital Twin for Tumour Evolution

**Simulating Clonal Evolution Under Treatment Pressure Using Agent-Based Modelling Parameterised by Real Mutation Data**


---

## Abstract

This project proposes an end-to-end computational pipeline — a patient-specific "digital twin" — that takes real whole-genome sequencing data as input, reconstructs a tumour's subclonal architecture, simulates its evolutionary dynamics under therapeutic pressure using agent-based modelling, and validates predictions against longitudinal clinical genomics data. Unlike existing tumour evolution simulators that operate on synthetic data or hand-tuned parameters, this system automates the entire chain from PCAWG variant calls through GDSC-derived genotype-specific drug sensitivity mapping to treatment strategy comparison, with external validation against the TRACERx longitudinal cohort. The novelty lies not in any single component but in the integrated, data-driven pipeline connecting real genomic measurements to evolutionary treatment optimisation — a pipeline that does not currently exist as a unified, automated system.

**Keywords:** Digital twin, clonal evolution, agent-based modelling, tumour heterogeneity, adaptive therapy, PCAWG, GDSC, subclonal reconstruction, cancer genomics, precision oncology. Also I am a sucker for open source so thats why I am going for this. 

---

## 1. Introduction

### 1.1 Background and Motivation

Cancer is fundamentally an evolutionary disease. Tumours are not monolithic masses of identical cells but rather complex ecosystems of genetically distinct subclonal populations that compete for limited resources within the body. Darwinian selection, operating on heritable genomic variation across successive cell divisions, shapes disease progression, treatment response, and patient survival. Despite decades of progress in targeted therapies and immunotherapy, therapeutic resistance remains the primary cause of treatment failure, driven by the expansion of pre-existing or newly evolved resistant subclones under the selective pressure of treatment.

The concept of a "digital twin" — a patient-specific computational replica of a biological system that can be interrogated in silico — offers a powerful paradigm for addressing this challenge. By reconstructing a tumour's subclonal architecture from real whole-genome sequencing data and simulating its evolutionary dynamics under different therapeutic interventions, we can move beyond static genomic snapshots toward dynamic, predictive models of disease behaviour.

### 1.2 Problem Statement

Current clinical decision-making in oncology is overwhelmingly based on static molecular profiling at a single time point, supplemented by anatomical imaging. Three specific gaps motivate this work:

- **Temporal blindness:** A single biopsy reveals the tumour's composition at one moment but cannot predict how subclones will shift under treatment pressure.
- **Strategy comparison:** There is no established computational framework for systematically comparing evolutionary outcomes of different dosing regimens (continuous vs. adaptive vs. sequential) parameterised by individual patient genomics.
- **Adaptive therapy translation:** Despite promising early clinical trial results from the Moffitt Cancer Center demonstrating that adaptive therapy can more than double time to progression in metastatic prostate cancer, the approach lacks scalable computational tools for patient-specific optimisation.

### 1.3 Aims and Objectives

The overarching aim is to build an end-to-end computational pipeline that takes real tumour genomic data as input, constructs a patient-specific agent-based simulation of clonal evolution, and produces clinically interpretable outputs comparing treatment strategies.

1. Develop a data ingestion pipeline to extract subclonal architecture (clonal phylogenies, cellular prevalences, driver annotations, copy number profiles) from PCAWG whole-genome sequencing datasets using PyClone-VI.
2. Map genotype-specific drug sensitivity parameters using the GDSC and CTRP pharmacogenomic databases to link each simulated subclone's genetic profile to quantitative treatment response.
3. Implement a stochastic agent-based model using the Mesa framework in Python, where each cell agent follows biologically grounded rules for division, death, mutation, and spatial competition.
4. Simulate and compare four treatment paradigms: maximum tolerated dose, adaptive therapy, sequential monotherapy rotation, and combination therapy.
5. Validate model predictions against longitudinal multi-region sequencing data from the TRACERx study.
6. Build an interactive visualisation dashboard producing Muller plots, tumour burden curves, annotated phylogenetic trees, and sensitivity analyses.

---

## 2. Related Work and Differentiation

### 2.1 Existing Tumour Evolution Simulators

The field of tumour evolution simulation is crowded. The following table summarises the major existing tools and their capabilities:

| Simulator | Type | Spatial | Treatment | Real Data Input | Validation | Year |
|-----------|------|---------|-----------|-----------------|------------|------|
| **PhysiCell** | Off-lattice ABM | 3D | Limited | No | Internal | 2018 |
| **HAL** (Moffitt) | On-lattice ABM | 2D | Adaptive therapy | No (stylised) | Internal | 2017 |
| **CompuCell3D** | Multi-scale ABM | 3D | Limited | No | Internal | 2012 |
| **Chaste** | On/off-lattice ABM | 2D/3D | No | No | Internal | 2009 |
| **J-SPACE** | Spatial + synthetic NGS | 3D | No | No | Synthetic | 2022 |
| **PSiTE** | Phylogeny-guided | No | No | No | Synthetic | 2019 |
| **HeteroGenesis** | Genome simulator | No | No | No | Synthetic WES | 2019 |
| **tugHall** | Hallmark-linked ABM | No | Limited | No | Internal | 2020 |
| **tugMedi** | Hallmark + treatment | No | Targeted therapy | Partial | Internal | 2025 |
| **SISTEM** | Agent-based + NGS | No | No | No | Synthetic | 2025 |
| **Warlock** | Deme-based spatial | Deme graph | No | No | Internal | 2023 |
| **MetaSpread** | Mesa-based ABM | 2D | No | No | Internal | 2024 |
| **This project** | Data-driven ABM pipeline | 2D (optional) | 4 strategies | **PCAWG + GDSC** | **TRACERx (external)** | 2026 |

### 2.2 Identified Gaps in the Literature

**Gap 1 — Real-data parameterisation is almost never done end-to-end.** Nearly every simulator uses synthetic data or manually tuned parameters. They state "this could be parameterised from real WGS data" but almost none actually implement it. The automated pipeline from PCAWG VCF → PyClone-VI subclonal tree → GDSC-derived genotype-specific kill rates → simulation → validation against TRACERx does not exist as a turnkey system.

**Gap 2 — No simulator integrates pharmacogenomic databases to automatically assign drug sensitivity per subclone.** Existing treatment simulators use manually assigned "sensitive" and "resistant" labels. Nobody is automatically querying GDSC/OncoKB with a subclone's actual driver genotype to derive quantitative kill-rate parameters. This genotype-to-phenotype mapping layer is genuinely missing.

**Gap 3 — Head-to-head treatment strategy comparison on real patient backgrounds.** The Moffitt group compares adaptive vs. MTD, but on stylised 2-population models (sensitive + resistant) with assumed parameters. No tool systematically compares MTD vs. adaptive vs. sequential vs. combination therapy across a panel of real PCAWG patient backgrounds with measured subclonal architectures and data-derived resistance profiles.

**Gap 4 — Validation against longitudinal clinical data is extremely rare.** Reviews of cancer digital twins consistently identify validation as the critical bottleneck. Most simulators validate internally (does it produce realistic-looking VAF distributions?) but not externally (does it predict what actually happened in a patient?). Using TRACERx — with temporally separated genomic snapshots — for external validation is a strong differentiator.

**Gap 5 — Bridging the Moffitt evolutionary therapy framework with real WGS data.** The Moffitt group has the best adaptive therapy models but uses simplified genotype representations. The PCAWG community has the richest genomic data but doesn't simulate treatment. Nobody has connected these two worlds.

### 2.3 Novelty Statement

The contribution of this project is not a new simulator — it is a new **integration architecture** that connects existing tools and data sources into a pipeline that does not currently exist:

```
Real WGS data (PCAWG)
    → Automated subclonal reconstruction (PyClone-VI)
        → Automated drug sensitivity mapping (GDSC/OncoKB lookup)
            → Agent-based simulation with 4 treatment strategies
                → External validation against real longitudinal outcomes (TRACERx)
```

Each component exists independently. The automated, data-driven pipeline connecting them into a single system — where a clinician or researcher can input a patient's VCF and receive a treatment strategy comparison validated against real outcomes — does not.

---

## 3. Datasets

### 3.1 Primary Genomic Data Sources

#### 3.1.1 PCAWG (Pan-Cancer Analysis of Whole Genomes)

The PCAWG dataset is the primary source of tumour genomic data for initialising the simulation.

| Attribute | Details |
|-----------|---------|
| Full Name | ICGC/TCGA Pan-Cancer Analysis of Whole Genomes |
| Total Genomes | 5,789 whole genomes (2,834 donors) |
| Tumour Types | 39 distinct types (e.g., Breast-AdenoCa, Liver-HCC, Lung-SCC, Panc-AdenoCa, Prost-AdenoCa) |
| Sequencing | Illumina whole-genome paired-end sequencing, 100–150 bp reads |
| Data Types | Somatic SNVs, indels, SVs, CNAs, mutational signatures, subclonal reconstructions, gene expression |
| Avg. Drivers | 4–5 driver mutations per genome (coding + non-coding) |
| Access | ICGC Data Portal (dcc.icgc.org); controlled access via DACO for raw data; open-access consensus calls |
| Use in Project | Provides somatic variant calls (VCFs), copy number profiles, and subclonal reconstruction inputs |

#### 3.1.2 TRACERx (Tracking Cancer Evolution through Therapy)

TRACERx is the primary validation dataset, providing temporally separated genomic snapshots of the same tumours.

| Attribute | Details |
|-----------|---------|
| Full Name | TRACERx: Tracking Non-Small-Cell Lung Cancer Evolution through Therapy (Rx) |
| Patients | 842 enrolled; 421 with published comprehensive analyses |
| Tumour Regions | 1,644 tumour regions (multi-region sampling per patient) |
| Study Design | Prospective longitudinal: primary tumour + lymph node metastases + relapse biopsies |
| Key Findings | 22/40 common cancer genes under subclonal selection; 25% early metastatic divergence; 32% polyclonal dissemination |
| Institutions | 6 UK sites: London, Leicester, Manchester, Aberdeen, Birmingham, Cardiff |
| Access | Published summary data via Nature supplementary materials; raw data via EGA under controlled access |
| Use in Project | Fit model to Time Point 1, predict Time Point 2, compare with observed clonal dynamics |

### 3.2 Pharmacogenomic Data Sources

#### 3.2.1 GDSC (Genomics of Drug Sensitivity in Cancer)

| Attribute | Details |
|-----------|---------|
| Full Name | Genomics of Drug Sensitivity in Cancer |
| Institutions | Wellcome Sanger Institute (UK) and Massachusetts General Hospital (USA) |
| Cell Lines | ~1,000 genetically characterised human cancer cell lines |
| Compounds | >500 anti-cancer compounds (cytotoxic + targeted therapies) |
| Dose-Response | >576,000 dose-response curves (Release 8.5, Oct 2023); IC50 values in micromolar |
| Genomic Features | Somatic mutations, CNVs, gene expression, methylation (from COSMIC) |
| Access | Freely available without restriction at cancerrxgene.org |
| Use in Project | Maps genotype → drug sensitivity: given a subclone's driver profile, look up IC50/AUC to set kill-rate parameters |

#### 3.2.2 CTRP (Cancer Therapeutics Response Portal)

The CTRP, developed by the Broad Institute, provides drug sensitivity profiles for a partially overlapping panel of cell lines and compounds, enabling cross-validation of GDSC-derived parameters and extending compound coverage. Integrative analysis of GDSC and CTRP using adjusted AUC metrics has been shown to improve robustness of genotype-drug response associations.

### 3.3 Annotation and Knowledge Databases

#### 3.3.1 COSMIC (Catalogue of Somatic Mutations in Cancer)

COSMIC is the most comprehensive database of somatic mutations in cancer, containing curated data on coding mutations, non-coding mutations, genomic rearrangements, fusion genes, copy number aberrations, and gene expression variants. The Cancer Gene Census (CGC) catalogues 719 genes with documented causal roles in human cancer, classified into Tier 1 and Tier 2. In this project, COSMIC provides the reference list of driver genes used to classify mutations as drivers versus passengers.

#### 3.3.2 IntOGen

IntOGen identifies cancer driver genes by combining seven computational tools using a weighted consensus approach validated against the COSMIC CGC. The latest release contains over 200 million somatic mutations and identifies 568 cancer driver genes with associated fitness effects. IntOGen supplements COSMIC by providing per-gene, per-cancer-type driver significance scores and fitness estimates used to quantify selective advantage in the simulation.

#### 3.3.3 OncoKB

OncoKB, maintained by Memorial Sloan Kettering Cancer Center, annotates the biological and clinical significance of cancer gene alterations. Critically, it provides evidence-level annotations linking specific mutations to drug sensitivities and resistance mechanisms (e.g., EGFR L858R confers sensitivity to erlotinib; T790M confers resistance). These annotations inform the genotype-drug mapping layer of the simulation.

### 3.4 Dataset Integration Summary

| Dataset | Data Type | Scale | Access | Role in Project |
|---------|-----------|-------|--------|-----------------|
| PCAWG | WGS variants, CNAs, subclonal trees | 2,834 donors | Controlled + open | Model initialisation |
| TRACERx | Longitudinal multi-region WES/WGS | 421 patients | Controlled (EGA) | Model validation |
| GDSC | Drug IC50, dose-response curves | ~1,000 lines | Open | Drug kill-rate parameters |
| CTRP | Drug sensitivity (AUC) | ~860 lines | Open | Cross-validation of GDSC |
| COSMIC/CGC | Driver gene annotations | 719 genes | Open (academic) | Driver vs. passenger classification |
| IntOGen | Driver significance, fitness scores | 568 driver genes | Open | Fitness advantage quantification |
| OncoKB | Mutation-drug actionability | ~700 genes | Open (academic) | Genotype-drug resistance mapping |

---

## 4. Methodology

### 4.1 System Architecture

```
┌──────────────────────────────────────────────────────────────────┐
│                     DATA INGESTION LAYER                         │
│                                                                  │
│  PCAWG VCFs ──► Battenberg/ASCAT (CNA) ──► PyClone-VI           │
│                                              │                   │
│                                        Subclonal Tree            │
│                                        + Clone Prevalences       │
│                                              │                   │
│  COSMIC/IntOGen ──► Driver Annotation ───────┤                   │
│                                              │                   │
│  GDSC/OncoKB ──► Drug Sensitivity Map ───────┘                   │
│                         │                                        │
│              Parameterised Patient Model                         │
└─────────────────────────┬────────────────────────────────────────┘
                          │
                          ▼
┌──────────────────────────────────────────────────────────────────┐
│                    SIMULATION ENGINE (Mesa ABM)                   │
│                                                                  │
│  Cell Agents:                                                    │
│    • Genotype (inherited drivers + new mutations)                │
│    • Fitness = Π(1 + sᵢ) for all driver mutations i             │
│    • Drug sensitivity vector k(D, genotype) per drug D          │
│    • Spatial position (2D lattice) or well-mixed index           │
│                                                                  │
│  Rules per time step:                                            │
│    DIVIDE: P(div) ∝ (1+s) × (1 - N/K)                          │
│    MUTATE: P(mut) = μ per division; P(driver) ~ 0.001–0.01      │
│    DIE:    P(death) = d₀ + k(D,g) × C(t)                       │
│    COMPETE: spatial — requires empty neighbour site              │
└─────────────────────────┬────────────────────────────────────────┘
                          │
                          ▼
┌──────────────────────────────────────────────────────────────────┐
│                     EXPERIMENT RUNNER                             │
│                                                                  │
│  Treatment Arms:                                                 │
│    1. Maximum Tolerated Dose (MTD) — continuous full dose        │
│    2. Adaptive Therapy — dose on/off triggered by tumour burden  │
│    3. Sequential Therapy — Drug A → Drug B rotation              │
│    4. Combination Therapy — multi-drug simultaneous              │
│                                                                  │
│  100 stochastic replicates per arm per patient                   │
│  1,000–5,000 time steps per replicate                            │
└─────────────────────────┬────────────────────────────────────────┘
                          │
                          ▼
┌──────────────────────────────────────────────────────────────────┐
│                VISUALISATION & VALIDATION LAYER                   │
│                                                                  │
│  Outputs:                                                        │
│    • Muller plots (subclone proportions over time)               │
│    • Tumour burden curves (total cell count per arm)             │
│    • Annotated phylogenetic trees (surviving branches)           │
│    • Sensitivity analysis tornado plots                          │
│                                                                  │
│  Validation:                                                     │
│    • Internal: exponential growth, logistic saturation,          │
│      competitive release                                         │
│    • External: TRACERx Time 1 → predict Time 2                  │
│    • Metrics: V-measure, MAD of cellular prevalences             │
└──────────────────────────────────────────────────────────────────┘
```

### 4.2 Data Ingestion Pipeline

#### 4.2.1 Subclonal Reconstruction

Somatic variant calls (VCFs) and allele-specific copy number profiles from PCAWG are processed through PyClone-VI to infer clonal population structure. For each patient, the pipeline outputs: (a) the number of distinct subclones, (b) the cellular prevalence belonging to each subclone, (c) the set of mutations assigned to each subclone, and (d) a clonal phylogenetic tree. Copy number profiles are derived using Battenberg or ASCAT, providing allele-specific estimates of total and minor allele copy number — required inputs for PyClone-VI to correctly adjust variant allele frequencies.

#### 4.2.2 Driver Annotation and Fitness Assignment

Each mutation is classified as a driver or passenger by cross-referencing against the COSMIC Cancer Gene Census (Tier 1 and Tier 2) and IntOGen driver catalogues. Driver mutations are assigned a selective fitness advantage parameter (s) drawn from published estimates or IntOGen's per-gene fitness scores. Passengers are assigned s = 0. Compound fitness of a subclone is computed as the product of individual driver effects under a multiplicative epistasis model:

```
Fitness(clone) = Π (1 + sᵢ)  for all driver mutations i in the clone
```

#### 4.2.3 Drug Sensitivity Mapping — The Key Novel Component

This is where the project diverges most sharply from existing simulators. For each subclone, its driver mutation profile is used to **automatically query** the GDSC database and OncoKB annotations:

1. For a given drug D, identify cell lines in GDSC harbouring the same driver mutations as the subclone.
2. Extract the median IC50 of those matching cell lines.
3. Normalise to a [0,1] sensitivity score: `sensitivity = 1 - (log(IC50) - log(IC50_min)) / (log(IC50_max) - log(IC50_min))`.
4. Check OncoKB for known resistance mutations (e.g., T790M for EGFR inhibitors). If present, override sensitivity to a minimal value representing intrinsic resistance.
5. The final kill-rate parameter `k(D, genotype)` is set proportional to the sensitivity score.

**Why this matters:** Existing simulators (HAL, tugHall, PhysiCell) assign drug sensitivity manually — the modeller decides which cells are "sensitive" and "resistant." This project automates that assignment from real pharmacogenomic data, making the simulation genuinely patient-specific rather than researcher-assumption-specific.

### 4.3 Agent-Based Simulation Engine

#### 4.3.1 Agent Definition

Each agent represents a tumour cell (or, for computational efficiency, a cohort of 10–50 cells with identical genotype). An agent possesses:

- **Genotype:** set of driver mutations inherited from parent clone, plus newly acquired mutations
- **Clone ID:** assignment to a subclone in the phylogenetic tree
- **Fitness:** scalar computed from multiplicative effect of all driver mutations
- **Drug sensitivity profile:** vector of kill rates for each drug, determined by the genotype-drug mapping layer
- **Spatial position:** coordinates on a 2D lattice (spatial model) or well-mixed index
- **Cell cycle state:** proliferating, quiescent, or apoptotic

#### 4.3.2 Simulation Rules

At each discrete time step (~24–48 hours of biological time):

**Division:** `P(division) ∝ (1 + s) × (1 − N/K)` where s is fitness, N is population size, K is carrying capacity. Logistic growth ensures density-dependent competition.

**Mutation:** At each division, with probability μ (calibrated from PCAWG mutational signatures, ~1–10 mutations per division), the daughter acquires a new mutation. With probability p_driver (~0.001–0.01), this hits a driver gene and confers additional fitness.

**Death:** `P(death) = d₀ + k(D, g) × C(t)` where d₀ is baseline death rate, k(D,g) is the genotype-specific kill rate from the GDSC mapping, and C(t) is drug concentration at time t.

**Competition:** In the spatial model, division requires an empty neighbouring lattice site, creating local competitive interactions. In the well-mixed model, competition is global through the carrying capacity term.

#### 4.3.3 Treatment Strategies

| Strategy | Description | Mechanism |
|----------|-------------|-----------|
| **MTD** | Continuous drug at full concentration | All sensitive cells experience maximum kill rate every step |
| **Adaptive** | Dose on when burden >50% initial; off when <50% | Mirrors Moffitt prostate cancer trial protocol |
| **Sequential** | Drug A for N cycles → Drug B for M cycles → repeat | Alternating selective pressures prevent single-clone dominance |
| **Combination** | Two+ drugs simultaneously at reduced individual doses | Cell must resist ALL drugs to survive |

### 4.4 Experiment Design

For each patient case: 100 stochastic replicates per treatment arm, 1,000–5,000 time steps per replicate. Output metrics include time to progression (burden exceeding 2× nadir), subclonal composition at progression, total drug exposure, and identity of the dominant resistant clone at relapse.

### 4.5 Validation Strategy

**Internal validation:** The model must reproduce known biological phenomena — exponential growth without treatment, logistic saturation at carrying capacity, clonal sweeps when a high-fitness driver is introduced, and competitive release of resistant subclones upon drug application.

**External validation (the differentiator):** The model is fitted to TRACERx subclonal composition at the primary surgical time point, run forward under the observed treatment regimen, and predictions are compared to subclonal composition at relapse biopsy. Agreement is quantified using V-measure (normalised conditional entropy metric) and mean absolute deviation of predicted vs. observed cellular prevalences.

---

## 5. Technology Stack

| Component | Tool / Library | Justification |
|-----------|---------------|---------------|
| Core Language | Python 3.10+ | Ecosystem support for bioinformatics, ML, ABM |
| ABM Framework | Mesa 2.x | Mature Python ABM with scheduler, grid, data collection; published use in tumour simulations |
| Subclonal Reconstruction | PyClone-VI | Bayesian VI, 10–100× faster than PyClone, validated on PCAWG and TRACERx |
| Copy Number Calling | Battenberg / ASCAT | Allele-specific CNA calling required for PyClone-VI |
| Workflow Orchestration | Snakemake / Nextflow | Reproducible, parallelisable pipeline across patients |
| Data Manipulation | pandas, NumPy, SciPy | Fast array operations for stochastic simulation |
| Visualisation | Matplotlib, Plotly, seaborn | Muller plots, burden curves, heatmaps |
| Dashboard | Streamlit or React + Flask | Interactive parameter exploration |
| Version Control | Git + GitHub | Reproducibility and CI/CD |
| Computation | HPC (Slurm) / Cloud | Parallel replicates for parameter sweeps |

---

## 6. What Makes This Project Unique — Honest Assessment

### 6.1 What Already Exists (And What We Don't Replicate)

We are not building a new simulator engine. Mesa, HAL, and PhysiCell already provide excellent ABM frameworks. We are not inventing adaptive therapy modelling — the Moffitt group has done this for a decade. We are not the first to propose cancer digital twins — the concept is well-established in the literature.

### 6.2 What Genuinely Does Not Exist

**The automated, data-driven integration pipeline.** Specifically:

1. **Automated genotype-to-drug-sensitivity mapping from pharmacogenomic databases.** No existing simulator queries GDSC/OncoKB programmatically to derive per-subclone kill rates from real IC50 data. Every existing treatment simulator uses hand-assigned sensitivity labels.

2. **Treatment strategy comparison on real patient genomic backgrounds.** The Moffitt group compares adaptive vs. MTD on stylised 2-population models. We compare 4 strategies across a panel of real PCAWG patients with 3–6 genomically measured subclones each, using data-derived (not assumed) resistance profiles.

3. **External validation against longitudinal sequencing data.** Most simulators validate only internally. Using TRACERx to test whether the model predicts real observed clonal shifts under real treatment is a genuine validation step that the literature identifies as critically lacking.

4. **A turnkey pipeline from VCF to treatment recommendation.** No existing tool lets a researcher input a patient's VCF and receive a comparative treatment strategy analysis parameterised by that patient's actual genomics.

### 6.3 Framing the Contribution

The contribution is best understood as **systems integration for translational impact** rather than algorithmic novelty. This is analogous to how Galaxy and nf-core made existing bioinformatics tools accessible through integrated pipelines — we make existing evolutionary oncology tools accessible through an integrated digital twin pipeline.

---

## 7. Expected Outputs and Deliverables

### 7.1 Visualisation Outputs

- **Muller Plots:** Stacked area charts showing temporal evolution of each subclone's proportion, with drug treatment windows overlaid as shaded regions.
- **Tumour Burden Curves:** Time series of total cell count under each treatment arm, revealing time to progression, depth of response, and durability of control.
- **Annotated Phylogenetic Trees:** Subclonal tree annotated with which branches survive each treatment regimen.
- **Sensitivity Analysis (Tornado Plots):** Visualisation of how output metrics vary as each input parameter is perturbed.

### 7.2 Software Deliverables

- A modular, documented Python package (pip-installable) containing the simulation engine, data loaders, treatment modules, and plotting utilities.
- A Snakemake/Nextflow pipeline for end-to-end execution from PCAWG VCFs to simulation outputs.
- An interactive Streamlit dashboard for exploratory analysis.
- Comprehensive test suite with unit and integration tests.

---

## 8. Project Timeline

| Phase | Activities | Deliverables |
|-------|-----------|--------------|
| **Month 1–2** | Literature review; PCAWG data access (DACO application); run PyClone-VI on 5–10 tumours across 2–3 cancer types; build subclonal tree data structures | Subclonal reconstruction pipeline; initial parameterised patient cases |
| **Month 3–4** | Implement core ABM engine in Mesa: cell agent class, birth/death/mutation rules, carrying capacity, spatial grid; validate exponential and logistic growth dynamics | Working simulation engine; baseline biological validation report |
| **Month 5–6** | Build GDSC/OncoKB drug sensitivity mapping module (the novel component); implement 4 treatment strategy modules; run comparative simulations | Treatment comparison results; preliminary Muller plots and burden curves |
| **Month 7–8** | TRACERx external validation: fit to primary, predict relapse; sensitivity analyses; build Streamlit dashboard; package code | Validation report; dashboard; documented code repository |
| **Month 9+** | Extensions: RL-based adaptive therapy optimisation; knowledge graph integration for resistance pathway queries; spatial 3D modelling; manuscript preparation | Conference abstract or manuscript draft; extended capabilities |

---

## 9. Risks and Mitigation

| Risk | Impact | Mitigation |
|------|--------|------------|
| PCAWG controlled data access delays | High | Begin DACO application immediately; use open-access consensus calls for development; prepare synthetic test data |
| Computational cost of large ABM simulations | Medium | Use cohort agents (1 agent = 50 cells); HPC via Slurm; NumPy vectorisation of hot loops |
| Overfitting simulation parameters | Medium | Cross-validate across patient cases; hold out TRACERx for independent validation; report confidence intervals |
| Drug sensitivity mapping uncertainty | Medium | Cross-validate GDSC with CTRP; ensemble sensitivity estimates; sensitivity analysis on kill-rate parameters |
| Model biological over-simplification | Low–Medium | State assumptions clearly; modular architecture for incremental additions (immune interactions, pharmacokinetics) |

---

## 10. Ethical Considerations

All patient-derived data (PCAWG, TRACERx) are accessed through established governance mechanisms. PCAWG requires DACO application. TRACERx data are hosted on the European Genome-Phenome Archive under controlled access agreements mandating institutional ethics approval, data security protocols, and restrictions on re-identification. No primary patient recruitment is involved. The system is explicitly positioned as a research hypothesis-generation platform, not a clinical diagnostic tool. Model assumptions, limitations, and uncertainty ranges are transparently documented in all outputs.

---

## 11. Conclusion

This project addresses a genuine gap in the computational oncology landscape: the absence of an automated, data-driven pipeline connecting real patient genomics to evolutionary treatment strategy comparison with external clinical validation. While individual components exist — PyClone-VI for subclonal reconstruction, Mesa for agent-based modelling, GDSC for pharmacogenomics, and the Moffitt framework for adaptive therapy — no system integrates them into a unified digital twin pipeline. The specific novelty lies in the automated genotype-to-drug-sensitivity mapping layer, the systematic comparison of four treatment paradigms across real patient genomic backgrounds, and the external validation against TRACERx longitudinal data. This integration architecture provides a platform for translational research in evolutionary oncology and precision medicine.

---

## 12. References

1. The ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium. Pan-cancer analysis of whole genomes. *Nature*, 578, 82–93, 2020.
2. Gillis, S. & Roth, A. PyClone-VI: scalable inference of clonal population structures using whole genome data. *BMC Bioinformatics*, 21, 571, 2020.
3. Yang, W. et al. Genomics of Drug Sensitivity in Cancer (GDSC): a resource for therapeutic biomarker discovery in cancer cells. *Nucleic Acids Research*, 41(D1), D955–D961, 2013.
4. Frankell, A.M. et al. The evolution of lung cancer and impact of subclonal selection in TRACERx. *Nature*, 616, 525–533, 2023.
5. Jamal-Hanjani, M. et al. Tracking the Evolution of Non–Small-Cell Lung Cancer. *NEJM*, 376(22), 2109–2121, 2017.
6. Zhang, J. et al. Integrating evolutionary dynamics into treatment of metastatic castrate-resistant prostate cancer. *Nature Communications*, 8, 1816, 2017.
7. Strobl, M.A.R. et al. Turnover modulates the need for a cost of resistance in adaptive therapy. *Cancer Research*, 81(4), 1135–1147, 2021.
8. Masad, D. & Kazil, J. MESA: An Agent-Based Modeling Framework. *Proceedings of the 14th Python in Science Conference*, 53–60, 2015.
9. Tashakor, G. & Suppi, R. Agent-based model for tumour-analysis using Python+Mesa. arXiv:1909.01885, 2019.
10. Gallagher, K. et al. Deep reinforcement learning for personalised adaptive therapy. *Cancer Research*, 2024.
11. Forbes, S.A. et al. COSMIC: somatic cancer genetics at high-resolution. *Nucleic Acids Research*, 45(D1), D777–D783, 2017.
12. Gonzalez-Perez, A. et al. IntOGen-mutations identifies cancer drivers across tumor types. *Nature Methods*, 10, 1081–1082, 2013.
13. Tate, J.G. et al. COSMIC: the Catalogue Of Somatic Mutations In Cancer. *Nucleic Acids Research*, 47(D1), D941–D947, 2019.
14. Basu, A. et al. An Interactive Resource to Identify Cancer Genetic and Lineage Dependencies Targeted by Small Molecules (CTRP). *Cell*, 166(3), 740–754, 2016.
15. Espiritu, S.M.G. et al. A community effort to create standards for evaluating tumour subclonal reconstruction. *Nature Biotechnology*, 38, 97–107, 2020.
16. Kim, E. et al. Adaptive Therapy for Metastatic Melanoma: Predictions from Patient Calibrated Mathematical Models. *Cancers*, 13(4), 823, 2021.
17. Chakrabarti, S. & Bhatt, S. In Silico Investigations of Multi-Drug Adaptive Therapy Protocols. *Cancers*, 14(11), 2699, 2022.
18. Weiner, S. & Bansal, M.S. SISTEM: simulation of tumor evolution, metastasis, and DNA-seq data under genotype-driven selection. *Bioinformatics*, 41(12), 2025.
19. Warlock: an automated computational workflow for simulating spatially structured tumour evolution. arXiv:2301.07808, 2023.
20. Nagornov, Y. et al. tugHall: a simulator of cancer-cell evolution based on the hallmarks of cancer and tumor-related genes. *Bioinformatics*, 36(11), 3597–3599, 2020.
