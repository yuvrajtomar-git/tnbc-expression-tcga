# TNBC expression analysis on public TCGA-BRCA data

Does the expression of **SPP1, LOX, FN1 and COL5A1** differ between ER-positive, HER2-positive and triple-negative (TNBC) breast cancer? This repository reproduces that style of analysis on public TCGA-BRCA data using Python.

It was inspired by an undergraduate research internship project on TNBC gene expression. No internship data is included here. Everything below uses public data.

## Question

Are these four extracellular matrix and tumour microenvironment genes expressed differently across three breast cancer groups?

## Data

Public TCGA-BRCA data from UCSC Xena (xenabrowser.net):

- a gene-level RNA-seq expression matrix (genes in rows, samples in columns)
- the matching clinical or phenotype table with ER, PR and HER2 status

Download both files and save them as `data/expression.tsv` and `data/clinical.tsv` (unzip if needed). Raw data files are not stored in this repository. If your clinical file uses different column names, change the `CONFIG` block at the top of `tnbc_analysis.py`.

## Methods

1. Samples are grouped using clinical receptor status:
   - **TNBC:** ER-negative, PR-negative, HER2-negative
   - **ER-positive:** ER-positive, HER2-negative
   - **HER2-positive:** HER2-positive
2. Expression of the four genes is taken from the matrix (log2 values).
3. Each gene is compared between each pair of groups with a two-sided Mann-Whitney U test.
4. p-values are corrected across all comparisons with the Benjamini-Hochberg method (adjusted p < 0.05 counted as significant).
5. A boxplot of expression by group is saved for each gene.

## How to run

```bash
pip install -r requirements.txt
python tnbc_analysis.py
```

Outputs are written to `results/`:

- `pairwise_tests.csv`: medians, p-values and adjusted p-values for every comparison
- `expression_by_subtype.png`: boxplots by group

## Results

_Add after running on the real data._

- Samples per group: ER-positive [n], HER2-positive [n], TNBC [n]
- Summary of the significant comparisons: [fill from `pairwise_tests.csv`]
- Figure: `results/expression_by_subtype.png`

## Limitations

- Groups are defined from clinical annotations, which can contain missing or inconsistent receptor labels.
- Non-parametric tests on bulk tumour expression do not account for tumour purity, stage or batch effects.
- Statistical significance on large cohorts does not mean a gene is a useful biomarker.
- This is an exploratory analysis, not a validated biomarker study.

## Licence

MIT
