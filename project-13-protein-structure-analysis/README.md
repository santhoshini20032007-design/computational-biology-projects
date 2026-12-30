# Project 13 — Protein 3D Structure Analysis and Molecular Visualization

## Project overview
This project provides a reproducible Python workflow for basic analysis of a protein structure supplied as a local PDB or mmCIF file. It extracts protein-chain information, generates C-alpha distance and contact maps, and reports simple geometric summaries.

**The workflow is descriptive and educational.** It does not predict protein function, binding affinity, stability, pathogenicity, or experimental structure quality.

## Objectives
1. Parse a PDB or mmCIF coordinate file using Biopython.
2. Identify amino-acid polymer residues in each selected chain.
3. export residue identifiers, amino-acid sequence and C-alpha coordinates.
4. Calculate pairwise C-alpha distances and a contact map using a user-defined distance threshold.
5. Estimate the C-alpha radius of gyration (Rg) for each chain.
6. Save tabular outputs, plots and a concise text summary.

## Input data and provenance
The program requires a local protein structure file. It does not silently download a structure or invent a biological input. Obtain a structure from a trusted source such as the [RCSB Protein Data Bank](https://www.rcsb.org/) and record its PDB ID, organism, experimental method, resolution (where applicable), chain selected, and access date in your project notes. Respect the structure record's citation and usage information.

## Requirements
- Python 3.9 or later
- Biopython
- NumPy
- pandas
- Matplotlib

Install dependencies:

\`\`\`bash
python -m pip install -r requirements.txt
\`\`\`

## Run the analysis

For a PDB file:

\`\`\`bash
python protein_structure_analysis.py --structure example.pdb
\`\`\`

For an mmCIF file:

\`\`\`bash
python protein_structure_analysis.py --structure example.cif
\`\`\`

To analyse one chain and change the C-alpha contact threshold:

\`\`\`bash
python protein_structure_analysis.py --structure example.pdb --chain A --cutoff 8.0 --out results
\`\`\`

The default output directory is \`structure_analysis_output\`.

## Workflow

1. **Structure parsing:** the first coordinate model is read from the PDB/mmCIF file.
2. **Chain selection:** all protein chains are analysed unless \`--chain\` is supplied.
3. **Residue processing:** standard amino-acid polymer residues are retained; residues without a C-alpha atom remain in the residue table but are excluded from C-alpha geometry.
4. **Distance calculation:** Euclidean distances between C-alpha coordinates are calculated in ångströms (Å).
5. **Contact definition:** a pair is counted as a contact when its C-alpha distance is at or below the selected cutoff. Each unordered pair is counted once; self-pairs are excluded.
6. **C-alpha radius of gyration:** calculated as the root mean square distance of C-alpha coordinates from their centroid.
7. **Output generation:** CSV files, FASTA sequences, PNG plots and a text summary are written to the output directory.

## Output files

| File | Description |
|---|---|
| \`structure_summary.csv\` | Chain-level residue counts, C-alpha Rg and contact summary |
| \`chain_sequences.fasta\` | Amino-acid sequence extracted from each analysed chain |
| \`chain_<ID>_residues.csv\` | Residue names, sequence indices and PDB residue identifiers |
| \`chain_<ID>_ca_coordinates.csv\` | C-alpha coordinates in Å |
| \`chain_<ID>_contacts.csv\` | Unique C-alpha residue pairs within the selected cutoff |
| \`chain_<ID>_distance_map.png\` | Pairwise C-alpha distance heatmap |
| \`chain_<ID>_contact_map.png\` | Binary C-alpha contact map |
| \`analysis_summary.txt\` | Human-readable analysis summary |

## Interpretation and limitations
- The radius of gyration here is **C-alpha-only**, not a full-atom radius of gyration. It is a coarse measure of spatial compactness for the selected chain.
- The contact map depends on the chosen distance threshold. Different thresholds can produce different contact counts.
- Missing residues, unresolved loops, alternate conformations, engineered mutations, tags, ligands and biological assembly choices can affect interpretation.
- The script analyses the first coordinate model only. It does not average NMR ensembles or compare biological assemblies.
- C-alpha proximity is not proof of a chemical interaction or functional interface.
- No secondary-structure assignment, solvent-accessible surface area, docking, molecular dynamics or binding-energy calculation is performed.
- The workflow does not validate the quality or biological relevance of the input structure.

## Suggested scientific reporting
State the structure identifier and source, chain, coordinate model, number of amino-acid residues, number of residues with C-alpha coordinates, contact cutoff, C-alpha Rg, and any missing or unresolved regions noted in the source record. Avoid interpreting geometric summaries as evidence of biological function.

## References and resources
1. Berman HM, et al. The Protein Data Bank. *Nucleic Acids Research*. 2000;28(1):235–242. https://doi.org/10.1093/nar/28.1.235
2. Burley SK, et al. RCSB Protein Data Bank: powerful new tools for exploring 3D structures of biological macromolecules. *Nucleic Acids Research*. 2019;47(D1):D464–D474. https://doi.org/10.1093/nar/gky1004
3. Cock PJA, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*. 2009;25(11):1422–1423. https://doi.org/10.1093/bioinformatics/btp163
4. Biopython documentation: https://biopython.org/wiki/Documentation

## Reproducibility note
This repository contains the analysis code and documentation. Results depend on the structure file supplied by the user. No biological result is claimed until the script is run on a clearly identified structure and the outputs are checked.
