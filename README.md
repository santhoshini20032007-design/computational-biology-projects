# Project 04: Biological Data Visualization using Python

> **Simulated educational data.** All values were computer-generated for learning. They are not experimental results and support no biological conclusion.

## Objective
Visualize biological measurements using Python, Pandas and Matplotlib.

## Dataset
`data/biological_measurements.csv` has 18 samples: 3 groups (Control, Treatment_A, Treatment_B) with 6 replicates each.

| Column | Meaning |
|---|---|
| sample_id | Unique sample label |
| group | Experimental group (hypothetical) |
| replicate | Replicate number within the group |
| protein_concentration_ug_ml | Protein concentration (µg/mL) |
| enzyme_activity_u_ml | Enzyme activity (U/mL) |
| data_type | Always `simulated` |

## Workflow
1. Load and validate the data (columns, missing or non-numeric values, negative values, duplicates, group names, replicate count).
2. Calculate the mean and sample standard deviation (SD) for each group.
3. Draw bar charts with error bars and boxplots.
4. Export the summary table.

## Folder structure
```
project-04-biological-data-visualization/
├── README.md
├── requirements.txt
├── data/biological_measurements.csv
├── scripts/visualize_data.py
└── results/
```

## Installation

Requires Python 3.10 or newer. Run these from the repository folder.

```bash
cd project-04-biological-data-visualization
python -m venv .venv
# Windows:
.venv\Scripts\activate
# macOS / Linux:
source .venv/bin/activate
pip install -r requirements.txt
```

## Run

```bash
python scripts/visualize_data.py
```

## Outputs (in `results/`)
| File | Content |
|---|---|
| summary_statistics.csv | n, mean, SD per group and measurement |
| bar_protein_concentration_ug_ml.png | Mean ± SD, protein |
| bar_enzyme_activity_u_ml.png | Mean ± SD, enzyme activity |
| boxplot_protein_concentration_ug_ml.png | Spread of protein values |
| boxplot_enzyme_activity_u_ml.png | Spread of enzyme values |

![Protein bar chart](results/bar_protein_concentration_ug_ml.png)
![Enzyme boxplot](results/boxplot_enzyme_activity_u_ml.png)

## How to read the charts
- **Error bars** show ±1 SD (spread of replicates), not standard error or a confidence interval.
- **Boxplot:** the middle line is the median, the box covers the middle 50% of values, and each dot is one sample.

## Limitations
The data are simulated and the sample size is small. No statistical significance test is performed, so differences between bars must not be called significant.

## Skills practised
Pandas grouping, descriptive statistics, Matplotlib plotting, input validation.
