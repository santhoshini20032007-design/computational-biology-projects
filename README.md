# Computational Biology — First Practical Project

## What this project does
Loads a small illustrative gene-expression table, calculates average expression
for control and treatment groups, calculates log2 fold change, saves a summary
CSV file, and creates a plot.

**Data note:** The supplied numbers are simulated for learning. They are not
real patient data, experimental results, or evidence about these genes.

## Project structure
- `data/` — input CSV dataset
- `scripts/` — Python analysis script
- `results/` — generated outputs appear here after running the script

## What you need
Python 3, pandas, and matplotlib.

Install the libraries:
```bash
python -m pip install pandas matplotlib
```

Run from the project folder:
```bash
python scripts/analyse_expression.py
```

## What to inspect
1. Open `results/gene_expression_summary.csv`.
2. Open `results/gene_expression_log2fc.png`.
3. A positive log2 fold change means the treatment-group mean is higher
   in this illustrative dataset; a negative value means it is lower.

## Learning note
This is a descriptive practice exercise only. It does not perform statistical
significance testing, differential-expression modelling, or clinical analysis.
Those are later topics.
