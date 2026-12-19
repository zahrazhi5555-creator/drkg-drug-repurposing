# DRKG Drug Repurposing

A graph-based drug repurposing baseline on the [Drug Repurposing Knowledge Graph (DRKG)](https://github.com/gnn4dr/DRKG). It predicts drug–disease treatment links with an interpretable logistic regression model and, importantly, evaluates it **without the popularity (node-degree) shortcut** that inflates many reported results.

## Key idea

With randomly sampled negatives, a classifier reaches ROC-AUC ≈ 0.92, but a model that sees **only the number of genes linked to the drug and the disease** reaches ≈ 0.91. The model is learning node popularity, not biology. This repository replaces random negatives with **degree-matched negatives**, which removes the shortcut and gives a more honest estimate.

| Setting | Degree-only AUC | Full-model AUC |
|---|---|---|
| Random negatives | 0.91 | 0.92 |
| Degree-matched negatives | 0.53 | 0.81 |

(Random-negative numbers come from the first baseline feature set, before similarity, pathway and direction features were added.)

## Pipeline

1. **Graph parsing:** DRKG (~5.87M triples, 97,238 nodes) is parsed into drug–gene, disease–gene and compound–disease edges.
2. **Positives:** 3,683 recorded treatments (Hetionet `CtD` + DrugBank `treats`) whose drug and disease both have gene links.
3. **Negatives (degree-matched):** for each positive `(drug, disease)`, keep the same disease and sample a different drug from the same gene-count bin (20 equal-sized bins) that has no recorded compound–disease relation with it.
4. **Split:** 80/20 random split at the pair level (2,946 / 737 positives and the same number of negatives for train / test). Train/test pair overlap is verified to be 0.
5. **Features:** 13 features (below).
6. **Model:** `log1p` on skewed count features → `StandardScaler` → `LogisticRegression`.
7. **Scoring:** candidates are ranked by the raw decision score `logit_z` (`model.decision_function`), not by probability, to avoid probability saturation near 1.0.

## Features

| Group | Features | Meaning |
|---|---|---|
| Gene overlap | `common_gene_count`, `jaccard`, `drug_coverage`, `disease_coverage`, `adamic_adar` | Overlap between the drug's gene set and the disease's gene set |
| Degree | `drug_target_count`, `disease_gene_count` | Number of genes linked to the drug / disease |
| Drug similarity | `sim_max`, `sim_top5_mean` | Shrunk Jaccard similarity (`inter / (union + 5)`) to drugs that treat the same disease in the **training set only**; leave-one-out so a drug is never compared with itself |
| Pathway | `pathway_common`, `pathway_jaccard` | Shared pathways reached through drug and disease genes |
| Direction of action | `dir_sim_max`, `dir_conflict_max` | Agreement / conflict in the direction of action (+1 agonist/activator, −1 antagonist/inhibitor) with training-set treatments of the same disease; built from DGIdb and GNBR relations |

## Results

### Pairwise classification (held-out test pairs, single split)

| Metric | Value |
|---|---|
| ROC-AUC | 0.812 |
| PR-AUC | 0.840 |
| Accuracy | 0.761 |
| F1 | 0.728 |
| Degree-only AUC (ablation) | 0.529 |

### Sampled ranking (true drug vs. 100 degree-matched candidates)

| Hits@1 | Hits@5 | Hits@10 | MRR |
|---|---|---|---|
| 0.282 | 0.551 | 0.647 | 0.407 |

Random expectation: Hits@1 ≈ 0.01, Hits@5 ≈ 0.05, Hits@10 ≈ 0.10.

### Full ranking over all eligible drugs (macro-average over 382 test diseases)

| Split | n_diseases | MAP | MRR | P@5 | R@5 | NDCG@5 | P@10 | R@10 | NDCG@10 | P@20 | R@20 | NDCG@20 | P@50 | R@50 | NDCG@50 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| All eligible drugs | 382 | 0.0390 | 0.0826 | 0.0398 | 0.0230 | 0.0398 | 0.0327 | 0.0415 | 0.0421 | 0.0314 | 0.0762 | 0.0557 | 0.0245 | 0.1377 | 0.0790 |
| Excluding train positives (unseen/test) | 382 | 0.0255 | 0.0417 | 0.0099 | 0.0226 | 0.0196 | 0.0084 | 0.0374 | 0.0249 | 0.0089 | 0.0759 | 0.0369 | 0.0070 | 0.1508 | 0.0549 |

- **All eligible drugs:** all known positives are ranked against ~19,400 drugs per disease.
- **Excluding train positives:** drugs that were positives for that disease in training are removed from the candidates, which measures generalization to unseen links.

**Interpretation.** In the unseen setting, 15% of true treatments appear in the top 50 of ~19,400 candidates, about 58× the random expectation (≈ 0.26%). Absolute performance is nevertheless **modest** (MRR ≈ 0.04), and precision is low because most diseases have only one or two unseen positives and many "false positives" are simply unlabeled.

### Case study: Parkinson disease (MESH:D010300) and label sparsity

Per-disease ranking on raw DRKG labels underestimates pharmacological relevance because treatment coverage is incomplete. In the evaluation, several dopaminergic and monoamine-related agents rank in the top 20 while having no label in the reference treatment set:

- **Dopamine agonists:** pergolide mesylate (rank 1), cabergoline (3), lisuride (4), quinpirole (7), (6S)-rotigotine (18), ropinirole hydrochloride (19), bromocriptine mesylate (20)
- **MAO / COMT-related:** clorgiline (6), pargyline (9), nebicapone (15)

Macro-averaged MAP, MRR and NDCG@K should therefore be read together with external pharmacological and literature evidence.

## Limitations

- Pair-level random split, single seed. 31% of test drugs and 17% of test diseases do not appear among training positives, so most of the evaluation is warm-start.
- "Negative" pairs are **unlabeled**, not proven non-treatments.
- Scores are ranking scores, **not probabilities**: the model is trained on a 50/50 balanced set.
- The model captures gene-level association and, for about half of the drugs, direction of action; it cannot assess safety, dose, tissue exposure or mechanism.
- Predictions are hypotheses and require experimental and clinical validation.

## Repository structure

```
drkg-drug-repurposing/
├── DRKG_Baseline.ipynb   # Colab notebook: parsing, features, modeling, evaluation
└── README.md
```

## Requirements

Python 3, `numpy`, `pandas`, `scikit-learn`, `matplotlib`, `seaborn`, `requests`, `tqdm`. The notebook was written for Google Colab (it mounts Google Drive to cache `drkg.tsv`).

## Data and name sources

- **DRKG** (~5.87M triples): the notebook downloads it from the official DGL S3 bucket if it is not found in Google Drive (`MyDrive/DRKG_Dataset/drkg.tsv`). Do not commit the dataset to this repository.
- **Disease and some compound names:** MeSH descriptor and supplementary-concept XML files from the U.S. National Library of Medicine.
- **Drug names (DrugBank, ChEMBL IDs):** retrieved from Wikidata via SPARQL.

## How to run

1. Open `DRKG_Baseline.ipynb` in Google Colab.
2. Run the cells in order: load DRKG → build graph → positives and degree-matched negatives → features → dataset → model → evaluation.
3. To inspect another disease, change `selected_disease` and `disease_label` in the ranking cell.

## Reference

Ioannidis, V. N. et al. *DRKG – Drug Repurposing Knowledge Graph for Covid-19.* https://github.com/gnn4dr/DRKG
