# Language-Cognition Components

> Mapping the shared variance between speech/language features and cognitive performance using Regularized Generalized Canonical Correlation Analysis (RGCCA) and multi-modal neuroimaging correlates.

---

## Overview

This repository contains the analysis pipeline for identifying latent components that link **Iowa Speech Sample (ISS) language features** to **cognitive performance** (IQ and NIH toolbox scores), and subsequently maps those components onto neuroimaging phenotypes. The project leverages multi-modal brain data (fMRI, sMRI, DTI) to characterize the neural substrates of language-cognition covariance.

The pipeline is organized as a sequence of numbered R scripts, each representing a distinct analytical stage — from data preprocessing to neuroimaging correlates.

---

## Repository Structure

```
language-cognition-components/
├── src/                         # Analysis scripts (run in order)
│   ├── 00_age-sex-correction.R
│   ├── 01_lang-and-cog-CCA.R
│   ├── 02_lang-and-cog-CC1-correction.R
│   ├── 03_lang-and-cog-components-meaning.R
│   ├── 04_01_00_fMRI-correlates_metrics-derivation-functions.R
│   ├── 04_01_01_fMRI-correlates.R
│   ├── 04_02_sMRI-correlates.R
│   └── 04_03_DTI-correlates.R
├── figs/                        # Output figures and reports
├── data/                        # Input data and derivatives (not tracked)
│   └── derivatives/             # Processed/intermediate outputs
└── .gitignore
```

---

## Analysis Pipeline

### Step 0 — Age & Sex Correction (`00_age-sex-correction.R`)

Residualizes all behavioral, cognitive, language, and neuroimaging variables for the effects of age and sex using linear regression. Outputs z-scored residuals for:

- **Cognitive scores**: IQ composites (WASI/WPPSI) and NIH Toolbox standard scores
- **Language features**: ISS task-based features from COWAT (phonemic fluency), WAT (semantic fluency), RAN, and face-matching duration
- **fMRI metrics**: resting-state and task-based functional connectivity, fALFF, and ReHo (Schaefer 17-network parcellation)
- **sMRI metrics**: brain volumes (ICV-normalized), T1/T2 ratios, surface area, and cortical thickness
- **DTI metrics**: white matter tract-level diffusion statistics (FA, MD, etc.)

---

### Step 1 — Language × Cognition CCA (`01_lang-and-cog-CCA.R`)

Fits a **Regularized GCCA (RGCCA)** model between age/sex-corrected language and cognition feature blocks using the `RGCCA` package. Key steps:

- **Hyperparameter tuning**: Grid search over regularization parameters (τ) for each block using 5-fold cross-validation repeated 10 times
- **Final model**: Fits RGCCA with optimal τ values on the full sample using the Horst scheme (correlation maximization)
- **Stability assessment**:
  - Split-half reliability (n = 500 splits) with Spearman-Brown correction
  - Leave-one-out cross-validation (LOOCV) stability of canonical correlation
- **Feature loadings**: Identifies top-contributing language and cognition features by canonical loading magnitude
- **Outputs**: Complete results object saved to `data/derivatives/rgcca-results/complete_results.rds`; figures to `figs/rgcca_results/`

---

### Step 2 — CC1 Correction (`02_lang-and-cog-CC1-correction.R`)

Extracts the first canonical component (CC1) scores from the RGCCA model and uses them as covariates or derived phenotypes for downstream analyses. This step isolates the shared language-cognition axis for subsequent neuroimaging correlation analyses.

---

### Step 3 — Component Interpretation (`03_lang-and-cog-components-meaning.R`)

Characterizes the biological and psychological meaning of the extracted canonical components by examining:

- Feature loading patterns across language tasks and cognitive domains
- Relationship of CC1 scores to demographic and clinical variables
- Visualization of component structure for interpretation

---

### Step 4 — Neuroimaging Correlates

#### 4.01 — fMRI Helper Functions (`04_01_00_fMRI-correlates_metrics-derivation-functions.R`)

Defines reusable functions for deriving functional connectivity and activity metrics used in the main fMRI correlation script.

#### 4.01 — fMRI Correlates (`04_01_01_fMRI-correlates.R`)

Correlates language-cognition canonical component scores with:

- **Resting-state functional connectivity** (ROI-to-ROI, Schaefer parcellation)
- **Task-based functional connectivity**
- **fALFF** (fractional amplitude of low-frequency fluctuations) per network
- **ReHo** (regional homogeneity) per network

#### 4.02 — sMRI Correlates (`04_02_sMRI-correlates.R`)

Maps canonical component scores onto structural MRI phenotypes:

- ICV-normalized regional brain volumes (SynthSeg)
- T1/T2 signal ratios (proxy for myelin)
- Cortical thickness and surface area (DL+DiReCT)

#### 4.03 — DTI Correlates (`04_03_DTI-correlates.R`)

Correlates canonical component scores with white matter tract metrics derived from DSI/DTI tractography, including FA, MD, and other diffusion statistics per tract.

---

## Key Methods

| Method | Purpose | Implementation |
|---|---|---|
| Linear regression residualization | Age/sex correction | `z_from_lm()` per feature |
| RGCCA (Horst scheme) | Language-cognition CCA | `RGCCA::rgcca()` |
| 5-fold repeated CV (×10) | Regularization tuning | Parallelized with `future.apply` |
| Split-half reliability | Model stability | Spearman-Brown corrected, n=500 |
| LOOCV | Canonical correlation stability | Leave-one-out loop |
| Mass-univariate correlation | Neuroimaging mapping | Per-ROI/tract correlations |

---

## Author

**Muhammad Elsadany**  
Interdisciplinary Graduate Program in Genetics (Computational Genetics Track)  
Department of Psychiatry, University of Iowa  
[GitHub: melsadany](https://github.com/melsadany)

---

## License

This project is intended for academic use. Please contact the author before reusing or adapting code for other projects.
