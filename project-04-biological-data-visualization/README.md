# Project 04: Biological Data Visualization

Objective: summarise simulated protein-concentration and enzyme-activity measurements across Control, Treatment_A and Treatment_B groups.

Input: data/biological_measurements.csv; six observations per group. All values are simulated educational data, not laboratory results.

Workflow: validate the input; calculate sample count, mean and standard deviation; save summary statistics; generate mean ± SD bar charts and replicate-level boxplots.

Run: pip install -r requirements.txt && python scripts/visualize_data.py

Outputs: results/summary_statistics.csv and charts in results/.

Limitation: descriptive visualization only; no inferential statistical test or biological conclusion is performed.
