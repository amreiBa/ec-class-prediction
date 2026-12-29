# Enzyme EC-Class Prediction

Multi-class classification of enzymes into their seven main Enzyme Commission (EC) classes based on protein sequence embeddings.

This repository covers **Part 2** (EC class prediction) of a two-stage university project (*PBL, TUM, SoSe 25 – WiSe 25/26*). Part 1 (binary classification: enzyme vs. non-enzyme) was developed separately by a teammember. Part 2 was a shared task by a different team member and me.

Contributions (Part 2):
  - Amrei Barfus (me): Data cleaning, MMseqs2 homology removal, multinomial regression (k-mer), final residual FNN model.
  - teammember : Length correction, dataset statistics & stratification, Random Forest baseline.

## Context: Two-Stage Pipeline
1. **Model 1 – Enzyme Detection** *(not in this repo)*: Binary PyTorch FNN on ProtT5 embeddings (MCC: 0.85 ± 0.02 on test set).
2. **Model 2 – EC-Class Prediction** *(this repo)*: Multi-class classification of identified enzymes into EC main classes 1–7.

## Approach & Models (Part 2)
All models were evaluated using the Matthews Correlation Coefficient (MCC) due to strong class imbalances across EC classes.

- **Multinomial Logistic Regression** (k-mer counts, `ngram_range=(4,4)`, `solver="lbfgs"`, `max_iter=1000`, `class_weight="balanced"`)
  - Also tested with One-Hot encoding (36% acc), One-Hot + length (35% acc), and ProtT5 (17% acc).
- **Random Forest** (`n_estimators=500`, `min_samples_leaf=2`, `class_weight="balanced"`) using `protlearn` features (AAC, AAindex, sequence length).
- **Functional FNN with Residual Connection** *(final model)*
  - Input: Per-protein ProtT5 embeddings (`1024` units)
  - Architecture: 3 blocks / 5 Dense layers with residual shortcut in block 2 (`512 -> 256 (res) -> 128 -> 7 softmax`)
  - Regularization: `BatchNormalization`, `Dropout` (`0.4`, `0.3`, `0.2`), `GELU` activation, `AdamW` optimizer

## Results (EC-Class Prediction)

| Model | Features | Bootstrap Validation Performance MCC |
| :--- | :--- | :---: |
| Baseline | — | — |
| Multinomial Regression | k-mer counts (4,4) | `0.225 ± 0.002` |
| Random Forest | AAC + AAindex + Length | `0.228 ± 0.002` |
| **Functional FNN (Residual)** | **ProtT5 Embeddings** | **`0.820 ± 0.020`** | 

- Combined two-stage pipeline (Model 1 + Model 2): Test MCC `0.80 ± 0.02` (`0.69 ± 0.06` under balanced evaluation).
- Detailed dataset documentation and preprocessing steps can be found in [`data/README.md`](data/README.md).


## Limitations & Next Steps
- Only predicts main EC classes (Level 1); no sub-classes (Levels 2–4).
- Trimming extreme sequence lengths (5% at both ends) limits applicability to very short or very long proteins.
- Strong taxonomic bias in UniProtKB (overrepresentation of model organisms such as human, mouse, yeast, *A. thaliana*, and *E. coli*).
- Future work: include sub-class prediction, test further class-imbalance handling (e.g. focal loss), refactor scripts into a single runnable pipeline with unit tests.

## Repository Structure & Workflow

This repository documents the workflow and final models of our university project rather than a plug-and-play CLI pipeline.

- `src/preprocessing/data_cleaning.py` – Validates amino acid sequences, checks EC number formatting, and removes exact duplicates.
- `src/preprocessing/mmseqs2_1000.sh` – Clusters sequences with MMseqs2 to remove homologous redundancy.
- `src/preprocessing/lengths_correction.py` - Filters out very short and very long sequences.
- `src/classification/main.py` – Trains and evaluates the final residual FNN on precomputed ProtT5 embeddings (`.h5`).
- `results/` – Key plots (loss curve, confusion matrix, model comparison).

Dependencies are listed in `requirements.txt`.
