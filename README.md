# Computational Design and Prioritisation of Tryptanthrin Analogs for Anticancer Drug Discovery

## Overview

This project presents an integrated computational drug-discovery workflow for generating, screening, evaluating, and prioritising tryptanthrin-derived analogs for further anticancer research.

Tryptanthrin is a natural indoloquinazoline scaffold with reported anticancer-related biological activity. Structural modifications may influence its biological activity and physicochemical properties. Rather than experimentally screening a large number of compounds, this study uses computational approaches to identify promising analogs for further investigation.

The workflow integrates:

- Literature review and scaffold/SAR analysis
- Virtual analog library generation
- Drug-likeness and early ADMET-related screening
- Target-specific bioactivity prediction using machine learning
- Molecular docking and interaction analysis
- Candidate prioritisation
- AI-assisted retrosynthetic feasibility assessment

> **Important:** This is a computational drug-discovery study. The shortlisted compounds are computationally prioritised candidates, not experimentally validated anticancer drugs.

---

## Research Aim

Develop an integrated computational workflow to generate, screen, and prioritise tryptanthrin-derived analogs for further anticancer research.

## Research Objectives

- Generate a structurally diverse tryptanthrin analog library.
- Evaluate drug-likeness and early ADMET-related liabilities.
- Predict target-specific bioactivity using machine learning.
- Investigate protein–ligand binding through molecular docking.
- Assess synthetic accessibility and retrosynthetic feasibility.
- Integrate computational evidence for final candidate prioritisation.

---

## Computational Workflow

The project follows a staged computational discovery workflow:

1. **Literature, Scaffold and SAR Analysis**  
   Understand the parent tryptanthrin scaffold, reported biological evidence, and possible structural modification strategies.

2. **Analog Library Generation**  
   Generate structurally modified tryptanthrin analogs while maintaining the core scaffold.

3. **Drug-Likeness and Early ADMET Screening**  
   Evaluate molecular properties and structural alerts to identify compounds suitable for further computational investigation.

4. **Bioactivity Data Curation**  
   Collect and curate target-specific bioactivity data from ChEMBL.

5. **Target-Specific Machine Learning Models**  
   Train regression models to predict bioactivity for the selected biological targets.

6. **Candidate Shortlisting**  
   Integrate predicted bioactivity, molecular properties, applicability, and other computational evidence.

7. **Molecular Docking and Interaction Review**  
   Investigate potential binding poses and protein–ligand interactions.

8. **Retrosynthesis and Final Integration**  
   Assess predicted synthetic routes and integrate the computational results for candidate prioritisation.

---

## Biological Targets

Five biological targets were selected for computational investigation.

| Target | Biological relevance investigated |
|---|---|
| **EGFR** | Cell growth and signalling |
| **VEGFR2 / KDR** | Angiogenesis and blood-vessel formation |
| **PI3Kα / PI3KCA** | Cell survival and PI3K/AKT signalling |
| **IDO1** | Tryptophan metabolism and tumour immunity |
| **TDO2** | Tryptophan metabolism and tumour immunity |

Target selection was based on biological relevance, published evidence, available bioactivity data, and structural availability for computational investigation.

The evidence strength differs across targets. Computational screening does not establish experimental inhibition or target engagement.

---

## 1. Virtual Analog Library Generation

A virtual library of tryptanthrin-derived analogs was generated through structural modification of the parent scaffold.

### Results

| Metric | Result |
|---|---:|
| Unique analogs generated | **11,393** |
| SMILES parsing | **100%** |
| Synthetic accessibility score | **SA score < 3 for all analogs** |
| Molecular representation | SMILES |
| Structure processing | RDKit-based |
| Library standardisation | Canonicalisation and duplicate removal |

The analog generation workflow included:

- Parent tryptanthrin scaffold
- Scaffold-preserving structural modifications
- SMILES validation
- Molecular standardisation
- Library tracking through analog identifiers
- Synthetic accessibility scoring

---

## 2. Drug-Likeness and Early ADMET Screening

Molecular descriptors were calculated using **RDKit**, including:

- Molecular Weight (MW)
- LogP
- Topological Polar Surface Area (TPSA)
- Quantitative Estimate of Drug-Likeness (QED)

Screening criteria included:

- Lipinski's Rule of Five
- Veber rules
- PAINS structural alerts
- Brenk structural alerts
- NIH structural alerts

### Screening Results

| Screening outcome | Number of analogs |
|---|---:|
| Retain | **8,369** |
| Flag | 2,986 |
| Exclude | 38 |
| Total | **11,393** |

The 38 excluded compounds were removed based on the applied structural-alert filtering criteria. Flagged compounds were retained for further evaluation rather than automatically discarded.

### Interpretation

The screening stage reduced the library to a more manageable set of compounds for downstream computational investigation.

This stage represents **rule-based physicochemical and structural-alert screening**, rather than experimental toxicity testing or a fully validated quantitative ADMET prediction model.

---

## 3. Machine Learning-Based Bioactivity Prediction

### Bioactivity Dataset

Target-specific IC50 measurements were curated from **ChEMBL** and converted to pIC50 values.

### Molecular Features

Molecular representations were generated using:

- RDKit
- Morgan molecular fingerprints
- 2,048-bit fingerprints

### Models

Two regression models were developed:

- Random Forest Regressor
- XGBoost Regressor

### Validation Strategy

Models were evaluated using scaffold-based data splitting to assess their ability to generalise across different molecular scaffolds.

Evaluation metrics included:

- Mean Absolute Error (MAE)
- Root Mean Squared Error (RMSE)
- R²

Applicability was additionally investigated using molecular similarity based on Tanimoto similarity.

### Model Performance

#### Held-out scaffold test results

| Target | Random Forest Test R² | XGBoost Test R² | Repeated RF Scaffold R² (Mean ± SD) |
|---|---:|---:|---:|
| EGFR | 0.629 | 0.634 | 0.554 ± 0.011 |
| VEGFR2 | 0.559 | 0.556 | 0.507 ± 0.039 |
| PI3Kα | 0.619 | **0.661** | 0.607 ± 0.041 |
| IDO1 | 0.624 | 0.633 | 0.572 ± 0.025 |
| TDO2 | 0.505 | 0.557 | 0.339 ± 0.055 |

### Key Observations

- XGBoost achieved a higher test R² than Random Forest for four of the five targets.
- PI3Kα showed the highest R² on the original held-out scaffold split.
- TDO2 showed weaker generalisation under repeated scaffold validation.
- Model predictions were used as one component of candidate prioritisation rather than as experimental activity measurements.

---

## 4. Molecular Docking

Molecular docking was performed using **AutoDock Vina 1.2.7**.

### Docking Protocol

| Parameter | Setting |
|---|---|
| Docking engine | AutoDock Vina 1.2.7 |
| Sampling exhaustiveness | 32 |
| Number of binding modes | 9 |
| Random seed | 42 |
| Search box | 22 × 22 × 22 Å |
| Box centre | Co-crystal ligand centroid |

### Protein Structures and Redocking Validation

| Target | PDB ID | Reference ligand | Redocking RMSD | Validation |
|---|---|---|---:|---|
| EGFR | 1M17 | AQ4 (erlotinib) | 1.716 Å | Pass |
| VEGFR2 | 3VHE | 42Q | 0.550 Å | Pass |
| PI3Kα | 4JPS | Alpelisib (1LT) | 0.604 Å | Pass |
| IDO1 | 9FOZ | A1H93 | 0.444 Å* | Pass* |
| TDO2 | 8VTQ | A1ADX | 1.488 Å | Pass |

\*IDO1 requires special interpretation because of heme handling and pose/geometry considerations.

### Docking Interpretation

Docking scores were interpreted **within each target and docking protocol**.

Docking scores from different proteins should not be directly compared because differences in protein structure, binding pocket geometry, and docking conditions influence the scores.

Docking scores and predicted poses are computational estimates and do not prove binding affinity, inhibition, or biological activity.

---

## 5. Final Candidate Shortlist

Ten analogs were shortlisted, comprising one primary candidate and one backup candidate for each target.

### EGFR

| Candidate | Vina score (kcal/mol) | Consensus pIC50 | SA score | Route steps | Status |
|---|---:|---:|---:|---:|---|
| TRY_d75d8cfc4947cbd8 | -9.278 | 6.484 | 2.484 | 3 | Provisional primary |
| TRY_0268c2efe76f90a9 | -9.098 | 6.488 | 2.508 | 2 | Backup |

### VEGFR2

| Candidate | Vina score (kcal/mol) | Consensus pIC50 | SA score | Route steps | Status |
|---|---:|---:|---:|---:|---|
| TRY_c8cdc786b96d72b0 | -12.027 | 6.259 | 2.465 | 2 | Provisional primary |
| TRY_7b1bcb6a14c88658 | -11.288 | 6.558 | 2.264 | 2 | Backup |

### PI3Kα

| Candidate | Vina score (kcal/mol) | Consensus pIC50 | SA score | Route steps | Status |
|---|---:|---:|---:|---:|---|
| TRY_c88335488290afb4 | -10.261 | 6.254 | 2.444 | 3 | Provisional primary |
| TRY_6db5e7a7802259ab | -10.290 | 6.294 | 2.488 | 4 | Backup |

The PI3Kα candidates had nearly tied docking scores. The provisional primary was prioritised based on route and synthetic-accessibility advantages.

### IDO1

| Candidate | Vina score (kcal/mol) | Consensus pIC50 | SA score | Route steps | Status |
|---|---:|---:|---:|---:|---|
| TRY_b79da49d45504836 | -10.910 | 6.553 | 2.460 | 2 | Hold for pose review |
| TRY_62b0878d0fc0ffb9 | -10.260 | 6.401 | 2.262 | 3 | Hold for pose review |

IDO1 candidates remain qualified pending pose and geometry review. The docking setup involved special heme handling, and unusually short reported contacts require further investigation.

### TDO2

| Candidate | Vina score (kcal/mol) | Consensus pIC50 | SA score | Route steps | Status |
|---|---:|---:|---:|---:|---|
| TRY_91b948175b25d8f6 | -9.837 | 6.541 | 2.572 | 4 | Provisional primary |
| TRY_ebbb95c0d5acdd8d | -9.592 | 6.533 | 2.183 | 1 | Backup |

The backup TDO2 candidate has a simpler predicted retrosynthetic route.

---

## 6. AI-Assisted Retrosynthesis

Retrosynthetic feasibility was assessed using **AiZynthFinder** in an isolated Python 3.11 environment.

The analysis was used to investigate whether the shortlisted structures could be computationally decomposed into potential starting materials through predicted reaction pathways.

### Retrosynthesis Results

| Metric | Result |
|---|---:|
| Candidates analysed | 10 |
| Candidates with predicted routes | **10/10** |
| Predicted route steps | **1–4** |
| Predicted stock precursors | **2–5** |
| Reaction models | USPTO-based |
| Stock model | ZINC |

### Interpretation

All ten shortlisted candidates generated predicted retrosynthetic routes.

The predicted routes suggest potential synthetic pathways for further investigation. However, retrosynthesis predictions do not confirm:

- Actual laboratory synthesis
- Reaction success
- Reaction yield
- Experimental availability of every precursor
- Practical synthesis cost
- Scalability

Experimental chemists would need to review and validate the predicted routes.

---

## 7. Integrated Prioritisation Strategy

Candidate prioritisation integrated multiple computational criteria:

- Predicted bioactivity
- Molecular docking scores
- Drug-likeness
- Synthetic accessibility
- Predicted retrosynthetic route complexity
- Structural and computational review

The strategy selected a primary candidate and a backup candidate for each target to provide alternatives for subsequent experimental investigation.

### Primary Candidates

| Target | Primary Candidate |
|---|---|
| EGFR | TRY_d75d8cfc4947cbd8 |
| VEGFR2 | TRY_c8cdc786b96d72b0 |
| PI3Kα | TRY_c88335488290afb4 |
| IDO1 | TRY_b79da49d45504836 — pending pose review |
| TDO2 | TRY_91b948175b25d8f6 |

The IDO1 primary and backup candidates remain qualified pending further geometry and interaction review.

---

## 8. Key Results

- **11,393** unique tryptanthrin analogs generated.
- **100%** of generated analogs passed SMILES parsing.
- **8,369** analogs retained after strict-clean screening.
- **5** target-specific machine learning models developed.
- Random Forest and XGBoost regression models evaluated using scaffold-based splits.
- Molecular docking performed across five biological targets.
- Redocking validation performed for the selected protein structures.
- **10** final candidates shortlisted.
- **10/10** shortlisted candidates generated predicted retrosynthetic routes.
- Predicted route complexity ranged from **1–4 steps**.

---

## 9. Limitations

This study has several limitations:

- No biochemical, cell-based, animal, or clinical experiments were performed.
- Machine learning predictions depend on curated ChEMBL bioactivity data.
- Assay heterogeneity may affect model reliability.
- Model applicability varies across targets and chemical structures.
- Docking scores are approximate computational estimates.
- Docking poses and interactions do not prove binding or inhibition.
- IDO1 docking requires further geometry review because of unusually short reported contacts and special heme preparation.
- Drug-likeness and early ADMET screening were rule-based.
- AiZynthFinder routes are model-generated predictions and do not establish successful synthesis.
- Predicted pIC50 values and Vina scores must not be interpreted as experimental measurements.

---

## 10. Conclusion

An integrated computational workflow was developed to generate, screen, evaluate, and prioritise tryptanthrin-derived analogs for further anticancer research.

The workflow generated 11,393 unique analogs, retained 8,369 strict-clean compounds after screening, developed target-specific machine learning models for five biological targets, investigated shortlisted compounds through molecular docking, and assessed predicted retrosynthetic feasibility.

Ten candidates were prioritised across EGFR, VEGFR2, PI3Kα, IDO1, and TDO2.

The final shortlist represents a starting point for experimental investigation—not a set of validated anticancer drugs.

---

## Team

- Shipra
- Nakshathra V
- Abhi P Vijay
- Sravana Nambiar
- Ayana Santhosh Khan

## Acknowledgement

This project was conducted as a collaborative computational drug-discovery study integrating cheminformatics, machine learning, molecular docking, and AI-assisted retrosynthesis.

---

**Keywords:** Tryptanthrin, Anticancer Drug Discovery, Cheminformatics, Drug Design, RDKit, Machine Learning, ChEMBL, Random Forest, XGBoost, Molecular Docking, AutoDock Vina, AiZynthFinder, Bioactivity Prediction, Retrosynthesis, Computational Drug Discovery
