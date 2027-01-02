# Project 15 — Comparative Genomics and Multiple Sequence Alignment

## Project overview
This project compares homologous nucleotide or protein sequences supplied in FASTA format. It performs basic sequence-quality checks, creates a multiple sequence alignment (MSA) using MUSCLE, calculates alignment conservation summaries, and produces a simple alignment visualisation.

The workflow uses user-supplied sequences. It does not infer evolutionary relationships from unrelated sequences, and it does not claim orthology solely from sequence similarity.

## Objectives
1. Validate FASTA records and summarise sequence lengths and composition.
2. Run MUSCLE to create a multiple sequence alignment.
3. Calculate alignment-column gap fraction and conservation.
4. Export an alignment summary and conservation plot.
5. Document sequence provenance and alignment parameters.

## Input and provenance
Prepare a FASTA file containing homologous sequences of the same broad type (all nucleotide or all protein). Record accession IDs, organism names, database, retrieval date and any sequence preprocessing. Useful public resources include [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/), [NCBI Protein](https://www.ncbi.nlm.nih.gov/protein/) and [UniProt](https://www.uniprot.org/).

Do not combine DNA and protein sequences in one alignment. Avoid mixing partial fragments and full-length sequences without documenting the reason. For a biologically meaningful comparison, select sequences that are plausibly homologous and use comparable regions.

## Requirements
- Python 3.9+
- Biopython
- pandas
- NumPy
- Matplotlib
- MUSCLE executable (v5 recommended)

Install Python dependencies:

\`\`\`bash
python -m pip install -r requirements.txt
\`\`\`

Install MUSCLE separately from its official source: https://github.com/rcedgar/muscle

Check that the executable is available:

\`\`\`bash
muscle -version
\`\`\`

## Run

\`\`\`bash
python comparative_msa.py --input homologs.fasta --out msa_results
\`\`\`

For a protein FASTA file:

\`\`\`bash
python comparative_msa.py --input protein_homologs.fasta --type protein --out protein_msa
\`\`\`

The default is nucleotide mode. Specify \`--type protein\` for amino-acid sequences.

## Workflow
1. Parse FASTA records and reject empty or duplicate identifiers.
2. Check that sequences are all nucleotide-like or protein-like according to the selected mode.
3. Save an input sequence summary.
4. Run MUSCLE on the FASTA input.
5. Parse the aligned FASTA output.
6. Calculate per-column gap fraction and conservation.
7. Export per-column metrics and plot the conservation profile.

## Outputs

| File | Description |
|---|---|
| \`input_sequence_summary.csv\` | Input sequence lengths and composition summaries |
| \`aligned_sequences.fasta\` | MUSCLE multiple sequence alignment |
| \`alignment_column_metrics.csv\` | Gap fraction and conservation by alignment column |
| \`alignment_summary.txt\` | Alignment dimensions and summary statistics |
| \`conservation_profile.png\` | Conservation across alignment positions |

## How conservation is calculated
For each alignment column, the script removes gap characters and calculates the frequency of the most common residue among remaining sequences. A column with one residue type among all non-gap entries has conservation 1.0. A column with several residue types has a lower value. Columns containing only gaps are assigned a missing conservation value.

This is a simple identity-based measure. It is not a phylogenetic model and does not account for substitution matrices, evolutionary distance or sequence weighting.

## Interpretation
- Highly conserved regions may indicate structural or functional constraints, but experimental or domain-level evidence is needed to interpret them.
- Gaps may reflect insertions/deletions, sequence fragments, uncertain alignment or poor input selection.
- A high similarity score does not by itself prove that sequences are orthologs.
- MSA quality depends on sequence selection, sequence length, divergence and the algorithm/settings used.

## Limitations
- The script does not retrieve sequences automatically or verify accession metadata.
- It does not build a phylogenetic tree or estimate evolutionary rates.
- It does not perform reciprocal-best-hit analysis, synteny analysis or orthology inference.
- The basic conservation metric treats all sequences equally and does not use phylogenetic weighting.
- Highly divergent or non-homologous sequences can produce misleading alignments.
- MUSCLE installation and command-line behaviour may vary by operating system/version.

## References and resources
1. Edgar RC. MUSCLE: multiple sequence alignment with high accuracy and high throughput. *Nucleic Acids Research*. 2022;50(24):e144. https://doi.org/10.1093/nar/gkac878
2. Cock PJA, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*. 2009;25(11):1422–1423. https://doi.org/10.1093/bioinformatics/btp163
3. NCBI BLAST: https://blast.ncbi.nlm.nih.gov/Blast.cgi
4. UniProt: https://www.uniprot.org/

## Reproducibility statement
This repository contains code and documentation. Users must supply and document their FASTA sequences and MUSCLE installation. No biological conclusion is claimed until a documented sequence set has been aligned and reviewed.
