# Project 03: Protein Sequence Analysis

Objective: read a protein FASTA sequence and calculate amino-acid composition and approximate molecular weight.

Input: data/sample_protein.fasta, a short educational example.

Workflow: parse FASTA; validate amino-acid symbols; count residues and calculate percentages; estimate the mass of an unmodified linear polypeptide; export a composition table and report.

Run: python scripts/protein_analysis.py (Python standard library only).

Outputs: results/protein_analysis_report.txt and results/amino_acid_composition.csv.

Limitation: the mass estimate is approximate and is not a substitute for a validated protein-analysis tool or database record.
