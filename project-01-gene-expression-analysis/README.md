# Project 01: Gene Expression Analysis

Objective: summarise and visualise an illustrative gene-expression dataset by comparing control and treatment replicates.

Input: data/gene_expression_demo.csv contains eight example genes with three control and three treatment values each. Values are simulated, not patient or experimental data.

Workflow: load CSV with Pandas; calculate group means; calculate log2 fold change using a small pseudocount; export a summary table; save a horizontal bar chart.

Run: pip install -r requirements.txt && python scripts/analyse_expression.py

Outputs: results/gene_expression_summary.csv and results/gene_expression_log2fc.png.

Limitation: this learning exercise does not calculate p-values or multiple-testing correction and is not a differential-expression pipeline.
