# TNBC expression analysis on public TCGA-BRCA data

Does the expression of **SPP1, LOX, FN1 and COL5A1** differ between ER-positive, HER2-positive and triple-negative (TNBC) breast cancer? This repository reproduces that style of analysis on public TCGA-BRCA data using Python.

It was inspired by an undergraduate research internship project on TNBC gene expression. No internship data is included here. Everything below uses public data.

## Question

Are these four extracellular matrix and tumour microenvironment genes expressed differently across three breast cancer groups?

## Data

Public TCGA-BRCA data from UCSC Xena (xenabrowser.net, TCGA Hub):

- a gene-level RNA-seq expression matrix (genes in rows, samples in columns, values on a log2 scale as provided by Xena)
- the matching clinical (phenotype) table with ER, PR and HER2 status

Save the files as `data/expression.gz` and `data/clinical.tsv`. Raw data files are not stored in this repository. If your clinical file uses different column names, change the `CONFIG` block at the top of `tnbc_analysis.py`.

## Methods

1. Samples are grouped using clinical receptor status:
   - **TNBC:** ER-negative, PR-negative, HER2-negative
   - **ER-positive:** ER-positive, HER2-negative
   - **HER2-positive:** HER2-positive
2. Expression of the four genes is taken from the matrix.
3. Each gene is compared between each pair of groups with a two-sided Mann-Whitney U test.
4. p-values are corrected across all 12 comparisons with the Benjamini-Hochberg method (adjusted p < 0.05 counted as significant).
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

TCGA-BRCA samples were grouped by receptor status: ER-positive (n = 486), HER2-positive (n = 114) and TNBC (n = 123). Values in brackets are Benjamini-Hochberg adjusted p-values.

| Gene | ER+ vs HER2+ | ER+ vs TNBC | HER2+ vs TNBC |
|------|--------------|-------------|----------------|
| SPP1 | not significant (0.054) | higher in TNBC (0.0027) | not significant (0.39) |
| LOX | higher in HER2+ (0.0005) | not significant (0.89) | lower in TNBC (0.0038) |
| FN1 | higher in HER2+ (<0.0001) | lower in TNBC (0.0007) | lower in TNBC (<0.0001) |
| COL5A1 | higher in HER2+ (0.016) | lower in TNBC (<0.0001) | lower in TNBC (<0.0001) |

Full results are in `results/pairwise_tests.csv`.

FN1 and COL5A1 differed significantly in all three comparisons and had the lowest expression in TNBC. LOX separated HER2-positive tumours from the other two groups but not ER-positive from TNBC. SPP1 was significantly higher in TNBC than in ER-positive tumours only.

![Expression by subtype](results/expression_by_subtype.png)

These patterns partly differ from an earlier internship analysis I did on a TCGA-derived dataset, and I have not yet reconciled the two. Likely reasons include differences in dataset, normalisation, subtype definition and statistical testing.

## Limitations

- Groups are defined from clinical annotations, which can contain missing or inconsistent receptor labels.
- Non-parametric tests on bulk tumour expression do not account for tumour purity, stage or batch effects.
- Statistical significance on large cohorts does not mean a gene is a useful biomarker.
- This is an exploratory analysis, not a validated biomarker study.

## Licence

MIT
