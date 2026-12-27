# Project 05: Bioinformatics Data Integration using Python

> **Simulated educational data.** The expression values are invented. They are **not** real patient or experimental data. Gene symbols are real human genes used only as familiar examples, so the up or down directions say nothing about their real behaviour.

## Objective
Integrate gene expression information with gene annotation information.

## Datasets
- `data/gene_expression.csv`: 10 genes, 3 control and 3 treated values (arbitrary units, assumed already normalized).
- `data/gene_annotations.csv`: gene name, chromosome and a short, simplified function for each gene.

## Workflow
1. Load both files and check columns, missing values, duplicate gene symbols and numeric values.
2. Merge on `gene_symbol` (one-to-one).
3. Calculate control and treated means (both must be above zero).
4. Calculate `log2FC = log2(treated mean / control mean)`.
5. Sort by absolute log2FC and export.

## Reading log2 fold change
| log2FC | Meaning |
|---|---|
| +1 | treated mean is 2 times the control mean |
| 0 | no change |
| -1 | treated mean is half the control mean |

## Folder structure
```
project-05-bioinformatics-data-integration/
├── README.md
├── requirements.txt
├── data/gene_expression.csv
├── data/gene_annotations.csv
├── scripts/integrate_gene_data.py
└── results/
```

## Installation

Requires Python 3.10 or newer. Run these from the repository folder.

```bash
cd project-05-bioinformatics-data-integration
python -m venv .venv
# Windows:
.venv\Scripts\activate
# macOS / Linux:
source .venv/bin/activate
pip install -r requirements.txt
```

## Run

```bash
python scripts/integrate_gene_data.py
```

## Output
`results/integrated_gene_data.csv`: expression values, annotations, group means, log2 fold change and direction, sorted by size of change.

## Error handling
The script stops with a clear message for a missing file or column, missing or non-numeric values, duplicate genes, genes without annotation, or a group mean of zero. Annotations without expression data give a warning.

## Limitations
This is not a differential expression analysis: there are no p-values or multiple-testing correction. Real RNA-seq count data need proper normalization and tools such as DESeq2 or edgeR.

## Skills practised
Data merging, validation, fold change calculation, sorting and CSV export with Pandas.
