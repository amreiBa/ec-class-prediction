```markdown
# Dataset

Raw and intermediate data files are not stored in this repository due to size limits.

## Source
- **Database:** UniProtKB (TSV export)
- **Query:** `(cc_function_exp:*) AND (reviewed:true) AND (existence:1 OR existence:2)`
- **Retrieved:** `Juli 2025`
- **Initial entries:** `92,121`

## Preprocessing
1. **Validation (`data_cleaning.py`):** Checked amino acid characters (including `X`, `U`, `B`, `Z`, `O`) and EC number formatting.
2. **Duplicate removal:** Removed `1,478` identical sequences (no duplicate entry IDs found).
3. **Sequence clustering (`mmseqs2_1000.sh`):** Reduced redundancy with MMseqs2 at a similarity threshold of `0.35` (removed `53,174` sequences / `58.66%`).
4. **Length trimming:** Removed the top and bottom `5%` of sequence lengths to exclude extreme outliers.
5. **Final dataset:** `33,762` entries total (`11,386` enzymes / `22,376` non-enzymes; ratio ~1:2).
6. **Split:** Stratified `70%` train / `15%` validation / `15%` test.

## EC Main Class Distribution (Enzymes only)
| EC Class | Name | Share |
| :---: | :--- | :---: |
| 1 | Oxidoreductases | `16.7%` |
| 2 | Transferases | `36.4%` |
| 3 | Hydrolases | `32.7%` |
| 4 | Lyases | `6.0%` |
| 5 | Isomerases | `3.8%` |
| 6 | Ligases | `2.9%` |
| 7 | Translocases | `1.5%` |


## Taxonomic Bias
Most entries originate from well-studied model organisms, mainly *Homo sapiens*, *Mus musculus*, *Saccharomyces cerevisiae*, *Arabidopsis thaliana*, and *Escherichia coli*.
