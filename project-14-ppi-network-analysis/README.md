# Project 14 — Protein–Protein Interaction Network Analysis

## Project overview
This project analyses a protein–protein interaction (PPI) network exported from STRING. It uses Python, pandas and NetworkX to summarise network topology, identify highly connected nodes, calculate centrality measures, and generate a network visualisation.

The workflow is designed for a **user-supplied STRING network export**. It does not make live API calls and does not invent a biological network. The input file and STRING settings should be recorded for reproducibility.

## Objectives
1. Import a STRING protein network TSV file.
2. Standardise and validate protein identifiers and interaction scores.
3. Build an undirected weighted interaction graph.
4. Calculate degree, weighted degree, betweenness centrality and clustering coefficient.
5. Export node-level and edge-level tables.
6. Visualise the network and highlight the highest-degree nodes.

## Data source and provenance
Download a protein network from [STRING](https://string-db.org/) using a clearly defined organism and protein/gene query. Export the network as a tab-separated values (TSV) file. Record:
- organism name and taxonomy ID;
- query proteins or genes;
- STRING version and access date;
- minimum required interaction score;
- whether the network includes only query proteins or also additional interactors;
- evidence settings (for example, experiments, databases, co-expression or text mining).

STRING scores are confidence scores for predicted/known associations; they are not binding affinities or probabilities that two proteins physically bind.

## Requirements
- Python 3.9+
- pandas
- NetworkX
- Matplotlib

Install:

\`\`\`bash
python -m pip install -r requirements.txt
\`\`\`

## Input format
The script expects a TSV file containing at least these columns:
- \`preferredName_A\`
- \`preferredName_B\`
- \`score\`

This matches the standard STRING network TSV field names. If your downloaded file uses different column names, rename the relevant columns in the file or adapt the constants near the top of the script.

## Run

\`\`\`bash
python ppi_network_analysis.py --input string_interactions.tsv
\`\`\`

Optional parameters:

\`\`\`bash
python ppi_network_analysis.py --input string_interactions.tsv --score-min 0.700 --top 15 --out ppi_results
\`\`\`

The default minimum score is 0.400. STRING scores are commonly represented on a 0–1 scale in exported files; the script accepts either 0–1 or 0–1000 values and normalises them.

## Analysis workflow
1. Read the STRING TSV export.
2. Validate required columns and remove rows with missing identifiers or invalid scores.
3. Remove self-loops and duplicate undirected edges, retaining the highest score for each pair.
4. Filter interactions by the selected minimum confidence score.
5. Construct an undirected weighted graph.
6. Calculate degree, weighted degree, betweenness centrality and local clustering coefficient.
7. Export node metrics and filtered edges.
8. Create a network plot with node size scaled by degree and edge width scaled by interaction score.

## Outputs

| File | Description |
|---|---|
| \`network_summary.txt\` | Network size, density, connected components and settings |
| \`node_metrics.csv\` | Degree, weighted degree, betweenness and clustering coefficient |
| \`filtered_interactions.csv\` | Deduplicated, score-filtered network edges |
| \`top_degree_nodes.csv\` | Highest-degree nodes |
| \`ppi_network.png\` | Network visualisation |

## Interpretation
- **Degree:** number of interaction partners represented in the analysed network.
- **Weighted degree:** sum of interaction confidence scores connected to a node.
- **Betweenness centrality:** fraction of shortest paths passing through a node, based on the graph distance defined from confidence scores.
- **Clustering coefficient:** extent to which a node's neighbours are connected to one another.
- **Network density:** proportion of possible edges that are present.

Highly connected or central proteins may be useful candidates for further investigation, but they should not automatically be called disease drivers, essential proteins, biomarkers or drug targets. Results depend on query selection, organism, database coverage, score threshold and evidence channels.

## Limitations
- STRING edges represent functional associations and may not indicate direct physical binding.
- Network topology is sensitive to the input query and confidence threshold.
- Centrality is a mathematical property of the selected network, not proof of biological importance.
- The script does not perform enrichment analysis, causal inference, pathway validation or experimental validation.
- The force-directed layout is a visual aid; node positions do not represent molecular coordinates.
- A small or disconnected input network can yield limited or undefined biological interpretation.

## Optional Cytoscape extension
The exported \`filtered_interactions.csv\` can be imported into Cytoscape as an edge table. Map the two protein-name columns to source and target, then use node metrics as a separate node table if desired. Record the Cytoscape version, layout and any analysis apps used.

## References and resources
1. Szklarczyk D, et al. STRING v11: protein–protein association networks with increased coverage, supporting functional discovery in genome-wide experimental datasets. *Nucleic Acids Research*. 2019;47(D1):D607–D613. https://doi.org/10.1093/nar/gky1131
2. Szklarczyk D, et al. The STRING database in 2023: protein–protein association networks and functional enrichment analyses for any sequenced genome of interest. *Nucleic Acids Research*. 2023;51(D1):D638–D646. https://doi.org/10.1093/nar/gkac1000
3. Hagberg A, Schult D, Swart P. Exploring network structure, dynamics, and function using NetworkX. Proceedings of the 7th Python in Science Conference. 2008:11–15. https://doi.org/10.25080/TCWV9851

## Reproducibility statement
This repository contains code and documentation only. The user must supply and document the STRING TSV export. No biological result is claimed until a specific input network is analysed and its provenance and settings are reported.
