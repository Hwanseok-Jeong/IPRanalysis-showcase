![Workflow overview](overview_metro_map.svg)

# Unified IPR Analysis & Machine Learning Pipeline

> **Version 2.0** | A reproducible comparative genomics framework linking protein domains, gene family evolution, and complex multicellularity
>
> *Supervised by Kenny Bogaert*

---

## 🆕 What's New in v2.0

This pipeline represents a **complete restructuring** of the original IPRanalysis framework (v1 by Ilke Dhont). Only **four core utility scripts** were retained from v1:

| Retained Script | Original Purpose | v2 Modifications |
|-----------------|------------------|------------------|
| `ipr_matrix.py` | IPR count matrix generation | No updates |
| `analysis_qc.R` | Quality control plots | Updated for two-axis model |
| `analysis_pca.R` | PCA visualization | Updated for MORPHO_STATE |
| `analysis_enrichment.R` | Enrichment heatmaps | Updated for two-axis model |

**All other components are newly developed in v2**, including:
- **Two-axis trait encoding** (MULTI_CELL × DEV_COMPLEXITY)
- **Phylogenetically-informed PGLMM** with glmmTMB (replacing simple GLM)
- **Gene-content-based tree inference** via Fitch parsimony
- **Variance decomposition & ICC** for phylogenetic signal quantification
- **Random Forest + SHAP** machine learning pipeline
- **Automated ML splits** with phylogenetic stratification
- **Permutation-based validation** (mock analysis)

---

## Overview

This pipeline provides an end-to-end workflow for comparative genomics and trait prediction, integrating:

- **InterPro (IPR) domain annotation** across proteomes
- **Orthogroup-based gene family analysis** with phylogenetic context
- **Phylogenetically informed statistical models** (glmmTMB)
- **Machine learning** (Random Forest + SHAP) for trait prediction and interpretability

**Key Features:**
- **Two-Axis Multicellularity Model**: MULTI_CELL × DEV_COMPLEXITY classification
- Scalable and phylogenetically aware
- Tested on 108 species across Archaeplastida and Stramenopiles (except embryophyta)
- Caching to avoid re-running completed steps
- Auto-generation of ML splits with phylogenetic stratification

---

## Two-Axis Classification Model

The pipeline uses a **two-axis model** for multicellularity classification:

| MULTI_CELL | DEV_COMPLEXITY | MORPHO_STATE | Examples |
|:----------:|:--------------:|:------------:|----------|
| 0 | 0 | **UNICELLULAR** | *Chlamydomonas*, diatoms |
| 0 | 1 | **INTERMEDIATE** | Siphonous algae (*Caulerpa*, *Bryopsis*), Oomycetes |
| 1 | 0 | **SM** (Simple Multicellular) | *Ulva mutabilis*, *Klebsormidium*, *Porphyra* |
| 1 | 1 | **CM** (Complex Multicellular) | Phaeophyceae, Florideophyceae |

**ML Split Strategy:**
- **TRAIN/VALIDATION**: UNICELLULAR + CM (the extremes) — stratified 70:30 by trait × LINEAGE
- **PREDICTION**: INTERMEDIATE + SM — test where intermediate forms fall between extremes

This tests the hypothesis that intermediate morphologies show domain composition between unicellular and CM organisms.

---

## Analysis Modes

| Mode | Orthology Method | Tree Inference | Gene Family Dynamics | Speed | Use Case |
|:----:|------------------|----------------|---------------------|-------|----------|
| **Mode 1** (default) | EggNOG | Fitch Parsimony | OG count statistics | Fast | Large datasets, exploratory |
| **Mode 2** (`-f`) | OrthoFinder | STAG species tree | CAFE5 (gain/loss) | Slower | High-resolution analyses |

- **Mode 1** prioritizes **speed** and **scalability**
- **Mode 2** prioritizes **orthology accuracy** and **evolutionary inference**

---

## Quick Start

```bash
# Full pipeline (PGLMM + ML) with auto-generated splits
# Auto-generates MORPHO_STATE and ML splits from MULTI_CELL × DEV_COMPLEXITY
bash whole_process.sh -p /path/to/dataset -m design.csv

# Full pipeline with custom ML split files (legacy mode)
bash whole_process.sh -p /path/to/dataset -m design.csv \
  -T train_set.csv -V validation_set.csv -P prediction_set.csv

# PGLMM only (skip ML stage)
bash whole_process.sh -p /path/to/dataset -m design.csv --no-ml

# Or use the dedicated PGLMM-only wrapper:
bash run_pglmm_only.sh -p /path/to/dataset -m design.csv

# Mode 2: OrthoFinder + CAFE5 (slower, more accurate)
bash whole_process.sh -p /path/to/dataset -m design.csv -f -t 24

# Single-trait mode (legacy: analyze one trait at a time)
bash whole_process.sh -p /path/to/dataset -m design.csv -r MULTICELLULAR
```

**Flag reference:**
- `-p <path>`: Dataset folder (required)
- `-m <file>`: Design matrix CSV (required)
- `-T <file>`: Training set CSV (legacy mode)
- `-V <file>`: Validation set CSV (legacy mode)
- `-P <file>`: Prediction set CSV (legacy mode)
- `--no-ml`: Skip ML stage (run PGLMM only)
- `-r <TRAIT>`: Single trait column (default: two-axis model)
- `-f`: Switch to OrthoFinder mode
- `-t <N>`: Set thread count (default: 20)
- `-k`: Run mock analysis (permutation test)

---

## Configuration

This repository is designed to be **portable** and uses environment variables for configuration.

### Required Setup

The main entrypoint is [`whole_process.sh`](whole_process.sh). Create `env.config`:

```bash
cp env.config.example env.config
# Edit env.config with your paths
```

**Required variables:**
- `INTERPROSCAN_HOME`: Path to InterProScan installation
- `Rpath`: Path to `Rscript` (defaults to system Rscript)

**Optional:**
- `R_LIBS_USER`: Custom R library path
- `IPRtool`: Path to this repo (auto-detected)

**Example configuration:**
```bash
export INTERPROSCAN_HOME=/path/to/interproscan
export Rpath=$(command -v Rscript)

bash whole_process.sh -p /path/to/dataset -m design.csv
```

---

## env.config Parameters

All configurable parameters can be set in `env.config`. The file is organized by **pipeline execution order**:

```bash
# 1. Environment & Paths
INTERPROSCAN_HOME="/path/to/interproscan"
Rpath="/opt/R-4.5.0/bin/Rscript"
R_LIBS_USER="$HOME/R_libs"

# 2. InterProScan Options
INTERPROSCAN_DATABASE="Pfam,TIGRFAM,SUPERFAMILY,PRINTS,CDD"
INTERPROSCAN_COMBI="pfam"

# 3. Tree Construction
TREE_THREADS="20"

# 4. Orthogroup Analysis Options
IPR_OMNIBUS="FALSE"  # Omnibus test in analysis_pca.R, analysis_enrichment.R

# 5. PGLMM Analysis Options
PGLMM_PZEROS="0.68"   # Remove IPRs with >68% zeros

# 6. Mock Analysis Options
MOCK_NPERM="10"      # Number of permutations
MOCK_NFEATURES="500" # Number of features to test

# 7. Boruta Feature Selection Options
BORUTA_MAXRUNS="100"
BORUTA_PVALUE="0.01"

# 8. Random Forest Options
RF_NTREES="500"
RF_CV_FOLDS="5"

# 9. Output Options
PACK_RESULTS="true"  # Auto-pack results at end
OUTPUT_NAME=""       # Custom output folder name (auto-generated if empty)
```

---

## Smart Caching & Re-runs

The pipeline **automatically skips completed steps**:

| Step | Cache Detection | Force Re-run |
|------|----------------|--------------|
| InterProScan | `.tsv` files in `tsv_files/` | Delete `tsv_files/*.tsv` |
| EggNOG | `.emapper.annotations` files | Delete `EGGNOG_results/*.emapper.annotations` |
| Matrix Generation | `OG_count_matrix.csv` exists | Delete matrix file |
| Tree Generation | `ptree.txt` or `ptree_fitch.txt` | Delete tree file |

**Example:** To force InterProScan re-run:
```bash
rm dataset/tsv_files/*.tsv
bash whole_process.sh -p dataset -m design.csv
```

---

## Input Requirements

```
dataset/
├── design.csv              # Species metadata & traits (MULTI_CELL, DEV_COMPLEXITY)
└── whole_proteome/         # Protein sequences
    ├── species1.fasta
    ├── species2.fa
    └── ...
```

### design.csv Format (Two-Axis Model)

| Column | Description | Requirements |
|--------|-------------|--------------|
| `Scientific name` | Species name | Unique identifier |
| `description` | **FASTA filename** | Must match files in `whole_proteome/` |
| `MULTI_CELL` | Number of cells (Uni / Multi) (0/1) | Required for two-axis model |
| `DEV_COMPLEXITY` | Developmental complexity (0/1) | Required for two-axis model |
| `LINEAGE` | Phylogenetic lineage | Used for stratification |
| `Class` | Taxonomic class | Optional (used in RF GroupKFold) |

**Example:**
```csv
Scientific name,description,LINEAGE,Class,MULTI_CELL,DEV_COMPLEXITY
Chlamydomonas reinhardtii,Creinhardtii.fa,chlorophyta_odb12,Chlorophyceae,0,0
Caulerpa lentillifera,Clentillifera.faa,chlorophyta_odb12,Ulvophyceae,0,1
Ulva mutabilis,Ulvmu.aa,chlorophyta_odb12,Ulvophyceae,1,0
Ectocarpus siliculosus,Esiliculosus.fa,stramenopiles_odb12,Phaeophyceae,1,1
```

**MORPHO_STATE** (auto-generated):
- Pipeline auto-generates `MORPHO_STATE` column from `MULTI_CELL × DEV_COMPLEXITY`
- (0,0)=UNICELLULAR, (0,1)=INTERMEDIATE, (1,0)=SM, (1,1)=CM

⚠️ **Important:**
- File matching uses the `description` column, **not** `Scientific name`
- For two-axis model: `MULTI_CELL` and `DEV_COMPLEXITY` columns are required

### ML Split Files

**Auto-generation (recommended):**
- Pipeline auto-generates splits if `MULTI_CELL`, `DEV_COMPLEXITY` columns exist
- TRAIN/VAL from UNICELLULAR + CM, stratified by trait × LINEAGE
- PREDICTION from INTERMEDIATE + SM

**Manual curation (legacy):**
If you need full control, provide curated CSV files:

| File | Purpose | Example Species |
|------|---------|-----------------|
| `train_set.csv` | Model training | UNICELLULAR + CM species |
| `validation_set.csv` | Model validation | Held-out UNICELLULAR + CM |
| `prediction_set.csv` | External prediction | INTERMEDIATE + SM species |

**Default behavior:**
- If `MULTI_CELL` and `DEV_COMPLEXITY` exist → auto-generate splits
- If curated split files exist → use them
- Use `--no-ml` to explicitly skip ML

---

## Pipeline Structure

### Stage 1: Comparative Genomics & Statistics

```
Proteomes
  ↓ InterProScan
  ↓ IPR count matrix
  ↓ Phylogeny-aware statistics (glmmTMB)
  ↓
Results: Domain-level enrichment, p-values, effect sizes

Proteomes
  ↓ Orthogroup inference (EggNOG or OrthoFinder)
  ↓ Gene family dynamics (counts or CAFE5)
  ↓ Statistical analysis
  ↓
Results: Orthogroup enrichment, expansion/contraction
```

#### 1. InterPro Domain Analysis
- **Databases:** Pfam, TIGRFAM, SUPERFAMILY, PRINTS, CDD
- **Normalization:** Counts per proteome size
- **Caching:** Reuses precomputed `.tsv` files

#### 2. Phylogenetic Tree Construction
- **Mode 1:** Orthogroup presence/absence → Fitch parsimony → ultrametric tree (`ptree_fitch.txt`)
- **Mode 2:** OrthoFinder gene trees → STAG species tree → R `chronos` → ultrametric tree (`ptree.txt`)

**Additionally, the pipeline generates:**
- **NCBI Taxonomy Tree:** Uses `ete3` to query NCBI Taxonomy database and build a reference topology (`NCBI_tree/ptree_NCBI.txt`)
- **Tree Visualizations:** PDF images of both trees using `matplotlib`
  - `EGGNOG_tree/tree_fitch_visualization.pdf` — Fitch parsimony tree
  - `NCBI_tree/tree_NCBI_visualization.pdf` — NCBI taxonomy reference tree

#### 3. Statistical Model (IPR & OG)

All domain and gene family analyses use a **phylogenetically informed GLMM**:

**Two-Axis Model (default):**
```r
count ~ MULTI_CELL * DEV_COMPLEXITY + BUSCO + offset(log(proteome_size)) 
      + phylogenetic_random_effect
```

**Single-Trait Model (with -r flag):**
```r
count ~ trait + BUSCO + offset(log(proteome_size)) 
      + phylogenetic_random_effect
```

| Component | Implementation | Purpose |
|-----------|----------------|---------|
| Framework | `glmmTMB` | Generalized linear mixed models |
| Family | Negative binomial (`nbinom2`) | Overdispersion handling |
| Fallback | `nbinom1` → `poisson` | Auto-fallback on convergence failure |
| Phylogeny | `propto()` correlation matrix | Account for evolutionary relationships |
| BUSCO | Fixed effect covariate | Control for assembly completeness |
| Proteome size | Log-scaled offset | Normalization for sampling effort |

**Two-Axis Model Outputs:**
- Main effects: MULTI_CELL, DEV_COMPLEXITY
- Interaction: MULTI_CELL:DEV_COMPLEXITY
- Allows detecting domains associated with multicellularity, complexity, or both

**Controls for:**
- ✅ Proteome size bias
- ✅ Assembly quality
- ✅ Phylogenetic non-independence

#### Mock Analysis (Permutation Test)

Validate GLMM results by comparing against randomized trait labels:

```bash
# Quick validation (10 perm × 500 features)
bash whole_process.sh -p ./dataset -m design.csv -k

# Balanced validation (20 perm × 2000 features)
bash run_mock_analysis.sh -p ./dataset -n 20 -f 2000

# Thorough validation (50 perm × 5000 features)
bash run_mock_analysis.sh -p ./dataset -n 50 -f 5000
```

**What it does:**
1. Run GLMM with **real** trait labels → count significant IPRs
2. Run GLMM with **permuted** (randomized) trait labels × N times
3. Compare: If real >> permuted → results are robust

**Two-Axis Mode:**
- Permutes both MULTI_CELL and DEV_COMPLEXITY together (preserving row structure)
- Tests robustness of the interaction model

**Output:**
- `mock_summary.csv`: Z-score, empirical p-value
- `mock_histogram_*.pdf`: Real vs. null distribution
- `mock_volcano_real.pdf`: Effect sizes of real analysis

**Interpretation:**
- **Z-score > 2**: Real trait shows significantly more hits than random → ✓ robust
- **Z-score ~ 0**: Real ≈ permuted → ⚠ potential false positives

**Note:** In practice, 10–20 permutations can be sufficient when the signal is strong; use more permutations when effect sizes are subtle.

---

### Stage 2: Machine Learning & Explainability

**Goal:** Predict multicellularity phenotype from IPR domain composition using two-axis model

**Note**: Although the ML stage is executed per-axis (MULTI_CELL and DEV_COMPLEXITY), the training labels include only the extremes (UNICELLULAR = (0,0) and CM = (1,1)). As a result, both axis-specific models are mathematically equivalent and yield the same probability score, interpreted here as a CM-likeness score (Prob_CM).

#### 1. Dataset Stratification (Auto-Generated)

**Current approach (Two-Axis Mode):**
- Pipeline auto-generates splits from `MORPHO_STATE`
- Separate analysis for `MULTI_CELL` and `DEV_COMPLEXITY`

| Category | Role | Stratification |
|----------|------|----------------|
| UNICELLULAR + CM | Train/Validation | 70:30 by trait × LINEAGE |
| INTERMEDIATE + SM | Prediction | Shared between both traits |

**Why this split?**
- UNICELLULAR and CM are the "extreme" phenotypes → train robust classifiers
- INTERMEDIATE and SM are the "intermediate" forms → predict where they fall
- Tests whether domain composition places intermediates between extremes

**Legacy mode:**
If custom split files exist (`train_set.csv`, etc.), they are used instead.

#### 2. Feature Selection (Boruta)
- Random Forest–based wrapper method ("all-relevant" selection)
- **Applied to:** Training data only (per trait)
- **Reduces:** ~12,000 IPR domains → compact feature set

#### 3. Model Training (`ml_3_model_training.py`)
- **Algorithm:** Random Forest classifier
- **Imbalance handling:** `class_weight='balanced'`
- **CV strategy:** **StratifiedGroupKFold grouped by taxonomic Class** — prevents closely related species from appearing in both train and validation folds during hyperparameter tuning
- **Hyperparameters:** Grid search optimization (ROC-AUC objective)
- **Per-trait models:** Separate RF for MULTI_CELL and DEV_COMPLEXITY

#### 4. Model Explainability (SHAP)
- **Global:** Summary plots (feature importance)
- **Local:** Waterfall plots (per-species predictions)

---

## PGLMM Output Interpretation Guide

### Two-Axis Model Structure

The PGLMM model estimates the following effects:

```
count ~ MULTI_CELL * DEV_COMPLEXITY + busco + offset(log_proteome) + propto(species|dummy, A_rel)
```

**Coefficient Interpretation:**

| Coefficient | Meaning | Biological Question |
|-------------|---------|---------------------|
| `Intercept` | Baseline = UNICELLULAR (M=0, D=0) | Expected count in unicellular organisms |
| `Est_MULTI_CELL` (β₁) | Effect of multicellularity alone | Do simple multicellular organisms have more/less? |
| `Est_DEV_COMPLEXITY` (β₂) | Effect of developmental complexity alone | Do developmentally complex unicellulars have more/less? |
| `Est_INTERACTION` (β₃) | Synergy/antagonism when both present | Does the CM combination show non-additive effects? |

**Group-wise Effects:**

| Group | Effect Formula | Meaning |
|-------|---------------|---------|
| UNICELLULAR (M=0, D=0) | Intercept | Baseline |
| SM (M=1, D=0) | β₁ | Simple multicellular vs unicellular |
| INTERMEDIATE (M=0, D=1) | β₂ | Intermediate vs unicellular |
| CM (M=1, D=1) | β₁ + β₂ + β₃ | Complex multicellular vs unicellular |

### Contrast Columns

The pipeline outputs **6 pairwise comparisons** using `emmeans`:

| Folder | Comparison | Formula | Research Question |
|--------|------------|---------|-------------------|
| `UNI_vs_CM/` | UNICELLULAR vs CM | β₁ + β₂ + β₃ | RQ1: Full multicellularity effect |
| `SM_vs_CM/` | SM vs CM | β₂ + β₃ | RQ2: Developmental complexity in MC |
| `UNI_vs_SM/` | UNICELLULAR vs SM | β₁ | RQ3: Simple multicellularity emergence |
| `UNI_vs_INTER/` | UNICELLULAR vs INTER | β₂ | RQ4: Developmental complexity emergence |
| `INTER_vs_SM/` | INTERMEDIATE vs SM | β₁ - β₂ | RQ5: Two intermediate paths comparison |
| `INTER_vs_CM/` | INTERMEDIATE vs CM | β₁ + β₃ | RQ6: Intermediate to complex MC |

**Why use emmeans-based contrasts?**
- Correct SE calculation using covariance matrix: $SE(\beta_1 + \beta_3) = \sqrt{Var(\beta_1) + Var(\beta_3) + 2 \cdot Cov(\beta_1, \beta_3)}$
- Proper p-value calculation with appropriate degrees of freedom
- FDR-corrected p-values (`FDR_CM_vs_*` columns)

### Variance Decomposition

Each InterPro (IPR) feature is associated with its own variance components, estimated from the phylogeny-aware GLMM. Both components are computed on the **latent (log) scale** to enable additive decomposition.

| Column | Meaning | Formula |
|--------|---------|---------|
| `Var_phylo` | Phylogenetic variance | Random effect variance from VarCorr() |
| `Var_residual` | Distribution-specific variance | $\log(1 + CV^2)$ approximation (Nakagawa et al. 2017) |
| `Total_Var` | Total unexplained variance | Var_phylo + Var_residual |
| `ICC` | Intra-class correlation | Var_phylo / (Var_phylo + Var_residual) |

**Residual Variance Formulas (latent scale):**

The observation-scale variance is transformed to latent scale using the $\log(1 + CV^2)$ approximation:

| Distribution | Residual Variance Formula |
|--------------|---------------------------|
| Poisson | $\sigma^2_{res} = \overline{\log(1 + 1/\hat{\mu}_i)}$ |
| NB2 (nbinom2) | $\sigma^2_{res} = \overline{\log(1 + 1/\hat{\mu}_i + 1/\hat{\theta})}$ |
| NB1 (nbinom1) | $\sigma^2_{res} = \overline{\log(1 + (1+\hat{\alpha})/\hat{\mu}_i)}$ |

where $\hat{\mu}_i$ are fitted mean values, $\hat{\theta}$ (NB2) and $\hat{\alpha}$ (NB1) are dispersion parameters, and the overline denotes averaging across species.

**ICC Interpretation:**

The ICC represents the proportion of unexplained variance attributable to phylogenetic relatedness:

| ICC Range | Phylogenetic Signal | Interpretation |
|-----------|---------------------|----------------|
| 0.8–1.0 | Very strong | Strongly conserved across phylogeny; variation largely explained by shared ancestry |
| 0.5–0.8 | Strong | Substantial phylogenetic signal with some lineage-specific deviation |
| 0.2–0.5 | Moderate | Mixed phylogenetic and lineage-independent contributions |
| 0.0–0.2 | Weak / none | Largely phylogeny-independent; consistent with convergence or frequent gain–loss dynamics |

⚠️ **Important notes on interpretation**

- ICC values should be interpreted as a **continuous measure**, not as strict categorical thresholds.
- **High ICC does not imply greater biological relevance** for the focal trait; it indicates stronger phylogenetic conservatism.
- Conversely, **low ICC does not imply noise**; it highlights features whose variation is largely independent of shared ancestry.
- All variance components are **IPR-specific** — each feature has its own degree of phylogenetic signal.

**Using ICC in biological interpretation:**

- **Low-ICC + significant trait association** = candidate for convergent/lineage-independent evolution
- **High-ICC + significant trait association** = interpret cautiously; may reflect shared ancestry rather than repeated adaptation
- **Low-ICC + high SHAP importance** = strongest candidates for direct functional involvement

---

## Output Overview

```
dataset/
├── output_EGGNOG_IPR/           # Mode 1: IPR domain results
│   ├── out_qc/, out_pca/, out_enrich/  # Quality control, PCA, enrichment plots
│   ├── workfiles/               # Intermediate data files
│   ├── PGLMM_RESULTS/           # Two-axis GLMM results 
│   │   ├── PGLMM_all_results.csv  # All effects combined
│   │   ├── BETA_ESTIMATES/      # Main effects (β coefficients)
│   │   │   ├── MULTI_CELL/      # β₁: SM vs UNI effect
│   │   │   │   ├── MULTI_CELL_Enriched_FDR.csv
│   │   │   │   ├── MULTI_CELL_Depleted_FDR.csv
│   │   │   │   ├── MULTI_CELL_Volcano_plot.pdf
│   │   │   │   └── MULTI_CELL_Heatmap_*.pdf
│   │   │   ├── DEV_COMPLEXITY/  # β₂: INTER vs UNI effect
│   │   │   │   └── (same structure)
│   │   │   └── INTERACTION/     # β₃: synergistic effect
│   │   │       └── (same structure)
│   │   └── CONTRASTS/           # 6 pairwise comparisons (emmeans)
│   │       ├── UNI_vs_CM/       # RQ1: Full multicellularity
│   │       │   ├── UNI_vs_CM_Enriched_FDR.csv
│   │       │   ├── UNI_vs_CM_Depleted_FDR.csv
│   │       │   ├── UNI_vs_CM_Volcano_plot.pdf
│   │       │   └── UNI_vs_CM_Heatmap_*.pdf
│   │       ├── SM_vs_CM/        # RQ2: Dev complexity in MC
│   │       ├── UNI_vs_SM/       # RQ3: Simple MC emergence
│   │       ├── UNI_vs_INTER/    # RQ4: Dev complexity emergence
│   │       ├── INTER_vs_SM/     # RQ5: Two paths comparison
│   │       └── INTER_vs_CM/     # RQ6: Intermediate to CM
│   ├── PGLMM_comparison/        # 3-way Venn comparison of effects
│   │   ├── Venn_3way_all_significant.pdf
│   │   ├── Barplot_effects_comparison.pdf
│   │   └── Features_*.csv
│   ├── mock_analysis/           # (-k flag) Permutation test validation
│   │   ├── mock_summary.csv
│   │   ├── mock_permutation_distribution.csv
│   │   ├── mock_histogram_p05.pdf
│   │   ├── mock_volcano_real.pdf
│   │   └── mock_analysis.log
│   └── glmmTMB_detailed.log     # Full statistical output
│
├── output_EGGNOG_OG/            # Mode 1: Gene family results
│   ├── QC_PCA_Enrichment/
│   ├── PGLMM_RESULTS/           # Same structure as IPR
│   └── PGLMM_comparison/        # 3-way Venn comparison
│
├── comparison_output/           # Unified comparison results
│   ├── MAIN_EFFECTS_comparison/ # Beta effects comparison (3-way Venn)
│   │   ├── Venn_3way_all_significant.pdf
│   │   ├── Barplot_effects_comparison.pdf
│   │   ├── Overlap_summary.csv
│   │   ├── Features_all_three_effects.csv
│   │   ├── Features_MULTI_CELL_DEV_COMP_overlap.csv
│   │   ├── Features_MULTI_CELL_INTER_overlap.csv
│   │   ├── Features_DEV_COMP_INTER_overlap.csv
│   │   ├── Features_MULTI_CELL_unique.csv
│   │   ├── Features_DEV_COMP_unique.csv
│   │   └── Features_INTERACTION_unique.csv
│   │
│   ├── CONTRASTS_comparison/    # Pairwise contrasts comparison
│   │   ├── Venn_3way_contrasts.pdf
│   │   ├── Barplot_contrasts_comparison.pdf
│   │   ├── Overlap_summary.csv
│   │   ├── Features_CM_specific_all_contrasts.csv
│   │   ├── Features_UNI_SM_overlap_DevComplex.csv
│   │   ├── Features_UNI_INT_overlap_MultiCell.csv
│   │   └── Features_*_unique.csv
│   │
│   └── GLMM_vs_Boruta/          # Per-trait PGLMM vs Boruta (with ML)
│       ├── Summary_PGLMM_vs_Boruta.csv
│       ├── Barplot_PGLMM_vs_Boruta.pdf
│       ├── MULTI_CELL/
│       └── DEV_COMPLEXITY/
│
├── BORUTA_OUTPUT/               # Machine learning results (Two-Axis)
│   ├── MULTI_CELL/              # MULTI_CELL trait analysis
│   │   ├── design_train.csv     # Training data (from UNICELLULAR+CM)
│   │   ├── design_validation.csv
│   │   ├── design_predict.csv   # Prediction (INTERMEDIATE+SM)
│   │   ├── Step1_Boruta/        # Boruta feature selection
│   │   │   └── boruta_results.csv
│   │   └── Step3_RF_results/    # Random Forest outputs
│   │       ├── rf_model.pkl
│   │       ├── shap_summary.pdf
│   │       └── shap_waterfall_*.pdf
│   │
│   ├── DEV_COMPLEXITY/          # DEV_COMPLEXITY trait analysis
│   │   ├── design_train.csv     # Same structure as MULTI_CELL
│   │   ├── design_validation.csv
│   │   ├── design_predict.csv   # (shared with MULTI_CELL)
│   │   ├── Step1_Boruta/
│   │   └── Step3_RF_results/
│   │
│   └── logs/                    # Execution logs per trait
│
├── workfiles/                   # Intermediate files
│   ├── IPRmatrix_[counts/genenames]_output.csv
│   ├── Rdataframe.csv           # Main IPR matrix for PGLMM
│   ├── Rdataframe_MULTI_CELL_train.csv    # Per-trait/split matrices
│   ├── Rdataframe_MULTI_CELL_validation.csv
│   ├── Rdataframe_MULTI_CELL_predict.csv
│   ├── Rdataframe_DEV_COMPLEXITY_*.csv
│   └── *.log                    # Execution logs
│
├── EGGNOG_tree/                 # (Mode 1) Fitch parsimony tree outputs
│   ├── ptree_fitch.txt          # Ultrametric tree (scientific names)
│   └── tree_fitch_visualization.pdf
│
├── NCBI_tree/                   # NCBI taxonomy reference tree
│   ├── ptree_NCBI.txt
│   └── tree_NCBI_visualization.pdf
│
└── whole_results_TWO_AXIS/      # 📦 Packed final results
    ├── design_updated.csv       # BUSCO-updated design + MORPHO_STATE
    ├── workfiles/
    ├── output_EGGNOG_IPR/
    ├── output_EGGNOG_OG/
    ├── comparison_output/
    │   ├── MAIN_EFFECTS_comparison/   # Beta effects Venn
    │   ├── CONTRASTS_comparison/      # Pairwise contrasts Venn
    │   └── GLMM_vs_Boruta/            # (with ML stage)
    ├── BORUTA_OUTPUT/
    ├── EGGNOG_tree/
    ├── NCBI_tree/
    └── inputs/
        └── design.csv
```

**Mode 2 (OrthoFinder) Output Structure:**
```
dataset/
├── output_ORTHOFINDER_IPR/      # Same structure as output_EGGNOG_IPR
│   ├── QC_PCA_Enrichment/
│   ├── PGLMM_RESULTS/
│   ├── PGLMM_comparison/
│   └── mock_analysis/
│
├── output_ORTHOFINDER_OG/       # OrthoFinder orthogroup results
│   ├── QC_PCA_Enrichment/
│   ├── PGLMM_RESULTS/
│   ├── PGLMM_comparison/
│   └── OG_to_IPR_*.csv          # OG → IPR mapping files
│
├── orthofinder/                 # OrthoFinder raw outputs
├── CAFE5/                       # CAFE5 gene family analysis
│
└── whole_results_TWO_AXIS/      # 📦 Packed (same structure)
```

**Notes:**
- All main result folders are **automatically moved** into `whole_results_<TRAIT>/` with **symlinks left in place** for backward compatibility
- Original large cache folders (`whole_proteome/`, `tsv_files/`, `busco_downloads/`, `EGGNOG_results/`) remain in dataset root for efficient re-runs
- Phylogenetic tree files (`ptree*.txt`) are **copied** (not moved) to preserve caching for future runs
- All intermediate files, logs, and decisions are preserved for **full reproducibility**

---

### `run_pglmm_only.sh` Options

| Flag | Description | Default |
|------|-------------|---------|
| `-p` | Dataset folder path | (required) |
| `-m` | Design matrix CSV | (required) |
| `-f` | Use OrthoFinder mode | EggNOG |
| `-t` | Thread count | 20 |
| `-r` | Trait column | MULTICELLULAR |

### Notes on design.csv vs design_updated.csv

- `-m <file>` is copied to `design.csv` in the dataset folder
- 'design_morpho.csv' is created after adding MORPHO_STATE column based on MULTI_CELL and DEV_COMPLEXITY columns.
- Based on it, `design_updated.csv` is created with addition of BUSCO completeness score and proteome size.
- Downstream scripts use `design_updated.csv` and the output folder only contains design_updated.csv.

---

## ⚠️ Interpretation Notes

- **Statistical enrichment** = association, not causation
- **ML predictions** = probabilistic support, not categorical truth
- **Missing features** in prediction species are explicitly logged
- **Method agreement** (Boruta vs GLMM):
  - **High overlap** = robust, reproducible signal
  - **GLMM-only** = statistically significant but low predictive power
  - **Boruta-only** = predictive but may not control for phylogeny/confounders
  - Both methods provide **complementary** perspectives on feature importance

---

## OG → IPR Architecture Mapping

Orthogroup (OG) results can be functionally interpreted by mapping OG member genes to InterPro (IPR) annotations.
The mapping is architecture-based: each gene is represented by a sorted “domain architecture” string (joined by `+`).

**Key outputs (in `output_*_OG/`):**
- `OG_to_IPR_long.csv`: gene-level mapping (`ORTHOGROUP, IPR_ID, SPECIES, GENE`)
- `OG_to_IPR_summary.csv`: per-OG **Top-1** consensus architecture and its representativeness (`RATIO`)
- `OG_to_IPR_architecture.csv`: per-OG **Top1–Top3** architectures + diversity/QC metrics

**How to interpret `ARCH_RATIO` (consensus representativeness):**
- High = most genes share the same architecture (conserved)
- Low = heterogeneous architectures (polymorphic/divergent) or `No_IPR` dominance (annotation missing)

**Why Shannon entropy is included (as a secondary metric):**
- `ARCH_RATIO` alone tells how dominant the Top-1 architecture is.
- Shannon entropy summarizes how evenly architectures are distributed.
  - Low entropy: architectures concentrated in one/few variants (more “conserved”)
  - High entropy: many variants more evenly distributed (more “diverse”)
- In practice, interpret entropy **together** with `ARCH_RATIO` and `N_UNIQUE_ARCHITECTURES`.

**Important behavior: `No_IPR` TOP1 fallback in IPR-mapped FDR tables**

In `*_IPR_MAPPED_FDR.csv`, the `IPR_COMBI/IPR_DESC/ARCH_RATIO` are taken from `OG_to_IPR_architecture.csv`.
If an OG’s `TOP1_ARCHITECTURE` is `No_IPR` but `TOP2_ARCHITECTURE` contains real IPR hits, the pipeline **uses TOP2** for mapping.
This avoids reporting `No_IPR` when a minority of genes in the OG does carry informative IPR domains.

---

## Dependencies

### Core Software

| Tool | Version (Tested) | Purpose | Installation |
|------|------------------|---------|------------|
| **InterProScan** | 5.76+ | Protein domain annotation | [Download](https://interproscan-docs.readthedocs.io/) |
| **Python** | 3.8 - 3.12 | Scripting, ML | System package manager |
| **R** | 4.5.0 | Statistical analysis | [CRAN](https://cran.r-project.org/) |

---

### Python Packages

```bash
pip install pandas numpy scikit-learn shap biopython matplotlib tqdm psutil joblib
```

| Package | Version (Tested) | Used For |
|---------|------------------|----------|
| `pandas` | 1.3+ | Data manipulation |
| `numpy` | 1.21+ | Numerical operations |
| `scikit-learn` | 1.0+ | Random Forest, CV |
| `shap` | 0.41+ | Model explainability |
| `biopython` | 1.79+ | Sequence parsing |
| `matplotlib` | 3.5+ | Tree visualization |
| `tqdm` | 4.65+ | Progress bars |
| `psutil` | 5.9+ | Memory monitoring |
| `joblib` | 1.3+ | Model serialization |

> **Note:** These are tested versions. Newer versions should work but have not been validated.

---

### R Packages

> **Note:** Exact versions shown below were used in development. Compatibility with newer versions likely but not guaranteed.

**Core statistical packages:**
```r
install.packages(c(
  "ape",           # 5.8-1   - Phylogenetic trees
  "phangorn",      # 2.12.1  - Fitch parsimony
  "glmmTMB",       # 1.1.13  - Phylogenetic GLMMs
  "lme4",          # 1.1-37  - Mixed models
  "MASS",          # 7.3-65  - Statistical functions
  "emmeans"        # 1.10+   - Estimated Marginal Means & contrasts
))
```

**Phylogenetic comparative methods:**
```r
install.packages(c(
  "geiger",        # 2.0.11  - Trait evolution
  "phytools"       # 2.5-2   - Phylogenetic tools
))
```

**Machine learning & feature selection:**
```r
install.packages(c(
  "Boruta",        # 9.0.0   - Feature selection
  "randomForest",  # 4.7-1.2 - RF classifier
  "caret"          # 7.0-1   - ML framework
))
```

**Data manipulation & visualization:**
```r
install.packages(c(
  "ggplot2",       # 4.0.1   - Plotting
  "dplyr",         # 1.1.4   - Data wrangling
  "tidyr",         # 1.3.1   - Data tidying
  "reshape2",      # 1.4.4   - Data reshaping (melt)
  "forcats",       # 1.0.0   - Factor manipulation
  "scales",        # 1.3.0   - Axis scaling
  "VennDiagram",   # 1.7.3   - Venn diagrams for method comparison
  "grid",          # 4.5.0   - Grid graphics
  "gridExtra"      # 2.3     - Arrange multiple plots
))
```

**Visualization extensions (PCA, heatmaps):**
```r
install.packages(c(
  "ggfortify",     # 0.4.17  - Autoplot for prcomp
  "ggrepel",       # 0.9.6   - Non-overlapping labels
  "factoextra",    # 1.0.7   - PCA visualization
  "viridis",       # 0.6.5   - Color palettes
  "pheatmap",      # 1.0.12  - Heatmaps
  "colorRamps",    # 2.3.4   - Color gradients
  "matrixStats"    # 1.4.1   - Row/column statistics
))
```

**Bioconductor packages:**
```r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c(
  "limma",         # 3.58.1  - Differential analysis
  "metaMA"         # 3.1.3   - Meta-analysis
))
```

---

### Conda Environments

The pipeline uses **mode-specific conda environments** with pinned versions for reproducibility:

#### Mode 1 (EggNOG): `eggnog_env`
```bash
conda create -n eggnog_env -c bioconda -c conda-forge \
  eggnog-mapper=2.1.13 \
  mmseqs2=15.6f452
```
# eggNOG database used (tested): v5.0.2

#### Mode 1 (BUSCO): `busco_env`
```bash
conda create -n busco_env -c bioconda -c conda-forge \
  busco=6.0.0
```

#### Mode 2 (OrthoFinder): `phylo_env`
```bash
conda create -n phylo_env -c bioconda -c conda-forge \
  orthofinder=2.5.5
```

#### Mode 2 (CAFE5): `cafe_env`
```bash
conda create -n cafe_env -c conda-forge python=3.8
pip install cafeplotter==0.2.0
# Note: CAFE5 must be installed separately and available in PATH
```

#### NCBI Taxonomy Tree: `ete3_env`
```bash
conda create -n ete3_env -c conda-forge python=3.9
conda activate ete3_env
pip install ete3 pandas
# First run will download NCBI taxonomy database (~500MB)
```

**Installation notes:**
- Versions listed were used during development; newer versions may work but are untested
- FastTree, IQ-TREE, MAFFT, Augustus, MetaEuk are **not required** (may be in some envs but unused)
- CAFE5 binary (v5.0.0+) must be installed manually and accessible as `cafe5` command

---

## Scripts Reference

### Core Pipeline Scripts (called by whole_process.sh)

| Script | Purpose |
|--------|---------|
| `ipr_matrix.py` | Generate IPR count matrix from InterProScan TSV |
| `create_ml_splits.py` | Auto-generate train/validation/prediction splits |
| `run_BUSCO.sh` | Run BUSCO analysis for assembly QC |
| `run_EGGNOG_MMseqs2.sh` | EggNOG-mapper annotation |
| `run_EGGNOG_fitch.sh` | Fitch parsimony tree construction |
| `build_orthofinder_tree.sh` | OrthoFinder pipeline (Mode 2) |
| `build_orthofinder_tree_Rchronos.R` | Tree ultrametricization with chronos |
| `generate_ncbi_tree.py` | NCBI taxonomy tree generation |
| `tree_visualization.py` | Tree visualization (PDF output) |
| `og_matrix.py` | Orthogroup count matrix generation |
| `map_orthogroups_to_ipr.py` | OG → IPR mapping |
| `CAFE5_prepare_input.py` | CAFE5 input preparation |
| `analysis_qc.R` | Quality control analysis |
| `analysis_pca.R` | PCA analysis |
| `pglmm_analysis.R` | **Main PGLMM analysis** |
| `pglmm_mock.R` | Mock/permutation analysis |
| `analysis_enrichment.R` | Enrichment visualization |
| `compare_results_unified.R` | **Unified comparison** (3-way GLMM + Boruta) |

### ML Pipeline Scripts (called by ml_pipeline.sh)

| Script | Purpose |
|--------|---------|
| `ml_pipeline.sh` | ML pipeline orchestrator |
| `ml_1_prepare_matrix.sh` | Data matrix preparation for ML |
| `ml_2_feature_selection.R` | Boruta feature selection |
| `ml_3_model_training.py` | Random Forest training + SHAP |

### Standalone Wrappers

| Script | Purpose |
|--------|---------|
| `run_pglmm_only.sh` | Run PGLMM stage only (wrapper) |
| `run_mock_analysis.sh` | Run mock analysis (wrapper) |
| `pglmm_mock.R` | Permutation test for PGLMM validation |
| `compare_models_AIC_BIC.R` | Binary vs Two-Axis model comparison |

### NOT USED in Pipeline (Utility/Standalone)

| Script | Status |
|--------|--------|
| `BORUTA_PCA.R` | Standalone PCA for Boruta features |
| `BORUTA_rerun_after_curation.sh` | Manual re-run after curation |
| `thesis_generate_venn.R` | Thesis-specific Venn diagrams |
| `RF_distance.R` | RF distance analysis (standalone) |

---

## Reproducibility

- Fixed random seeds for data splits and ML
- Explicit logging of excluded taxa and missing features
- Versioned outputs per run
- Fully script-driven execution

---

## What is intentionally NOT committed

To keep the repository lightweight and reproducible, the following are excluded via [.gitignore](.gitignore):

| Category | Excluded Items |
|----------|---------------|
| Large databases/caches | `eggnog_db/`, `busco_downloads/` |
| Large inputs | `whole_proteome/` |
| Run outputs | `EGGNOG_results/`, `busco_results/`, `orthofinder/`, `workfiles/`, `output_*` |
| Logs & figures | `*.log`, `*.pdf`, `*.png` |
| Backup/scratch | `backup/`, `NOT_USED_FILES/`, `thesis_writing/`, `_tmp*/` |
| User-specific files | `env.config`, `design_*.csv` (except `design_example.csv`) |

### Example Design File

A minimal example design file (`design_example.csv`) is included to demonstrate the required format:

```csv
Scientific name,description,MULTI_CELL,DEV_COMPLEXITY,LINEAGE,Class
Chlamydomonas reinhardtii,Creinhardtii.fasta,0,0,chlorophyta_odb12,Chlorophyceae
Caulerpa lentillifera,Clentillifera.fasta,0,1,chlorophyta_odb12,Ulvophyceae
Ulva mutabilis,Ulvmu.fasta,1,0,chlorophyta_odb12,Ulvophyceae
Ectocarpus siliculosus,Esiliculosus.fasta,1,1,stramenopiles_odb12,Phaeophyceae
```

To run the pipeline with your own data:
1. Prepare your `design.csv` following this format
2. Place proteome FASTA files in `your_dataset/whole_proteome/`
3. Run: `bash whole_process.sh -p your_dataset -m design.csv`

---

## Intended Use

This pipeline is intended for:
- Comparative genomics research
- Methodological transparency for reviewers

---

## Citations

If you use this pipeline, please cite the following tools:

- **InterProScan**: Jones et al. (2014) Bioinformatics
- **EggNOG-mapper**: Cantalapiedra et al. (2021) Mol Biol Evol
- **OrthoFinder**: Emms & Kelly (2019) Genome Biol
- **CAFE5**: Mendes et al. (2020) Bioinformatics
- **glmmTMB**: Brooks et al. (2017) R Journal
- **Boruta**: Kursa & Rudnicki (2010) J Stat Softw
- **SHAP**: Lundberg & Lee (2017) NeurIPS
- **GLMM variance decomposition**: Nakagawa et al. (2017) J R Soc Interface

---

**Version:** 2.0 (supervised by Kenny Bogaert)
**Based on:** v1 by Ilke Dhont
**Current maintainer:** Hwanseok Jeong / hwanseok.jeong@ugent.be
**Status:** Private (thesis work)
