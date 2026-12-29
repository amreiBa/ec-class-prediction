# EC-Class Prediction
Note: This repository focuses on *Part 2* (EC-Class Classification) of a two-stage university Machine Learning project.

Project Overview
The overarching goal of our university project was to build a two-stage Machine Learning pipeline for protein classification:
1. *Binary Classification:* Distinguishing between enzymes and non-enzymatic proteins *(developed by another team member)*.
2. *Multi-Class Classification (this repository):* Predicting the specific **Enzyme Commission (EC) class** of identified enzymes based on their amino acid sequences.

**Status:** University Proof of Concept (Completed as coursework, with clear potential for further optimization).

---

## 📊 Dataset & Preprocessing Pipeline
Due to file size limits, the raw and intermediate datasets are not included in this repository. The data originates from **UniProtKB** (reviewed entries with experimental function annotation).

To ensure high data quality and prevent data leakage, the following preprocessing pipeline was implemented in `src/preprocessing/`:
1. **Data Cleaning (`data_cleaning.py`):** Filtering and formatting raw UniProt records.
2. **Sequence Clustering (`mmseqs2_1000.sh`):** Using MMSeqs2 to reduce sequence redundancy and prevent similar sequences from appearing in both train and test sets.
3. **Length Correction & Organism Analysis:** Handling sequence length distributions and analyzing organism origins to detect potential biases.
4. **Stratification:** Creating balanced/stratified train-test splits across EC classes.

### Feature Engineering (`src/features/`)
* **Amino Acid Composition (`amino_acid_composition.py`):** Extracting frequency-based features from protein sequences.
* **One-Hot Encoding (`one_hot_encoding.py`):** Sequence encoding for downstream model training.

---

## 🤖 Model & Results
*(Add your final metrics table or plot here once ready)*

| Model | Features | Accuracy | Macro F1-Score |
| :--- | :--- | :---: | :---: |
| [z. B. Random Forest] | Amino Acid Composition | `[0.XX]` | `[0.XX]` |
| [z. B. Neural Network / Model 2] | One-Hot Encoding | `[0.XX]` | `[0.XX]` |

*(Optional: Embed a confusion matrix or dataset statistics plot here: `![Results](results/confusion_matrix.png)`)*

---

## 🚀 Future Improvements (Backlog)
Because this was developed within the scope of a university course, there are several clear next steps to improve performance:
- [ ] **Modern Protein Embeddings:** Replace One-Hot Encoding / AAC with pre-trained protein language models (e.g., ESM-2 or ProtBERT).
- [ ] **Class Imbalance:** Experiment further with class weights or focal loss for underrepresented EC classes.
- [ ] **Hyperparameter Tuning:** Systematic optimization (e.g., via Optuna).
- [ ] **Hierarchical Prediction:** Extend prediction from main EC classes (Level 1) to subclasses (Levels 2–4).
- [ ] **Code Refactoring:** Add unit tests, CLI arguments, and a single reproducible pipeline script.

---

## ⚙️ Usage
1. Clone this repository:
   ```bash
   git clone [https://github.com/](https://github.com/)<DEIN-USERNAME>/enzyme-ec-class-prediction.git
   cd enzyme-ec-class-prediction
