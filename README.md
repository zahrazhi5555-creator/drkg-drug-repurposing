# DRKG Drug Repurposing

A graph-based drug repurposing pipeline using topological features extracted from the **Drug Repurposing Knowledge Graph (DRKG)**, paired with a `log1p`-transformed Logistic Regression classifier and **leakage-free, multi-disease ranking evaluation** (`MAP`, `MRR`, `P@K`, `R@K`, and `NDCG@K`).

## Overview

While binary drug-disease classifiers often achieve high pairwise discrimination (e.g., ROC-AUC ~0.91), real-world drug repurposing requires ranking **~19,000 candidate compounds per disease** under severe label sparsity. This repository implements an interpretable baseline pipeline that:

1. Extracts gene-level topological features from DRKG for drug-disease pairs.
2. Trains a standardized `log1p` + `LogisticRegression` pipeline without train/test leakage.
3. Ranks candidate drugs using the raw decision score (**`logit_z`**) rather than probability (`predict_proba`) to avoid top-end probability saturation and artificial ties.
4. Evaluates performance via **macro-averaged ranking metrics across 382 diseases** containing unseen test positives.

## Features

For each `(drug, disease)` pair, the pipeline computes topological features based on drug-gene and disease-gene neighborhoods:

- `common_gene_count`
- `jaccard`
- `adamic_adar`
- `drug_coverage`
- `disease_coverage`
- `drug_target_count`
- `disease_gene_count`

## Methodology

- **Preprocessing & Model:** `log1p` transformation $\rightarrow$ `StandardScaler` $\rightarrow$ `LogisticRegression`
- **Leakage Verification:** Strict separation between training and test positive pairs (`Overlap train & test = 0`).
- **Scoring:** Candidate ranking is performed using `model.decision_function` (`logit_z`).
- **Evaluation Modes:**
  - **All eligible drugs:** Evaluates all known positives against ~19k eligible drugs per disease.
  - **Excluding train positives (unseen/test):** Removes pairs seen as positive during training to measure true generalization on unseen drug-disease links.

## Results

### Macro-Averaged Ranking Evaluation (382 Diseases)

Evaluated across all **382 diseases** with at least one unseen positive pair in the test set:

| Split | `n_diseases` | MAP | MRR | P@5 | R@5 | NDCG@5 | P@10 | R@10 | NDCG@10 | P@20 | R@20 | NDCG@20 | P@50 | R@50 | NDCG@50 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **All eligible drugs** | 382 | 0.0390 | 0.0826 | 0.0398 | 0.0230 | 0.0398 | 0.0327 | 0.0415 | 0.0421 | 0.0314 | 0.0762 | 0.0557 | 0.0245 | 0.1377 | 0.0790 |
| **Excluding train positives (unseen/test)** | 382 | 0.0255 | 0.0417 | 0.0099 | 0.0226 | 0.0196 | 0.0084 | 0.0374 | 0.0249 | 0.0089 | 0.0759 | 0.0369 | 0.0070 | 0.1508 | 0.0549 |

> **Key Takeaway:** Recall in the top 20–50 candidates (`R@20 = 0.0759`, `R@50 = 0.1508`) remains strong on unseen test pairs despite strict removal of training positives.

### Case Study: Parkinson Disease (`MESH:D010300`) & Label Sparsity

Per-disease ranking on raw DRKG labels often underestimates true pharmacological relevance due to **incomplete treatment coverage (label sparsity)**. In the Parkinson Disease evaluation, several well-established dopaminergic and monoamine-related agents rank inside the **Top 20** while carrying `0` labels in the filtered `known_treatments` reference set:

- **Dopamine agonists:** `pergolide mesylate` (rank 1), `cabergoline` (rank 3), `lisuride` (rank 4), `quinpirole` (rank 7), `(6S)-rotigotine` (rank 18, labeled positive), `ropinirole hydrochloride` (rank 19), `bromocriptine mesylate` (rank 20)
- **MAO / COMT inhibitors:** `clorgiline` (rank 6), `pargyline` (rank 9), `nebicapone` (rank 15)

Consequently, macro-averaged `MAP`, `MRR`, and `NDCG@K` should be interpreted alongside external pharmacological/literature hit rates.

## Repository Structure


```
drkg-drug-repurposing/
├── DRKG_Baseline.ipynb   # Main Colab notebook: feature engineering, modeling, & ranking evaluation
└── README.md             # Project documentation
```

## Requirements
_Python 3.x
_numpy, pandas, scikit-learn, matplotlib, requests

## Data Source

This project uses the Drug Repurposing Knowledge Graph (DRKG) (~5.87M triplets).
Please download the DRKG dataset separately from its official source before running DRKG_Baseline.ipynb.
