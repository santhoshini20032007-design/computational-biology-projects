#!/usr/bin/env python3
"""Analyse a user-supplied STRING protein interaction TSV export."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd

REQUIRED_COLUMNS = {"preferredName_A", "preferredName_B", "score"}


def normalise_scores(values: pd.Series) -> pd.Series:
    numeric = pd.to_numeric(values, errors="coerce")
    valid = numeric.dropna()
    if valid.empty:
        return numeric
    # STRING exports may encode confidence as 0-1 or 0-1000.
    if valid.max() > 1.0:
        numeric = numeric / 1000.0
    return numeric


def load_edges(path: Path, score_min: float) -> pd.DataFrame:
    frame = pd.read_csv(path, sep="\t", comment="#")
    missing = REQUIRED_COLUMNS - set(frame.columns)
    if missing:
        raise ValueError("Missing required TSV columns: " + ", ".join(sorted(missing)))

    edges = frame[["preferredName_A", "preferredName_B", "score"]].copy()
    edges.columns = ["protein_a", "protein_b", "score"]
    edges["protein_a"] = edges["protein_a"].astype("string").str.strip()
    edges["protein_b"] = edges["protein_b"].astype("string").str.strip()
    edges["score"] = normalise_scores(edges["score"])
    edges = edges.dropna(subset=["protein_a", "protein_b", "score"])
    edges = edges[(edges["protein_a"] != "") & (edges["protein_b"] != "")]
    edges = edges[(edges["score"] >= 0) & (edges["score"] <= 1)]
    edges = edges[edges["protein_a"] != edges["protein_b"]]

    # Undirected network: canonicalise each pair and retain its highest score.
    pairs = edges.apply(
        lambda row: sorted((str(row["protein_a"]), str(row["protein_b"]))), axis=1
    )
    edges["protein_a"] = [p[0] for p in pairs]
    edges["protein_b"] = [p[1] for p in pairs]
    edges = edges.groupby(["protein_a", "protein_b"], as_index=False)["score"].max()
    return edges[edges["score"] >= score_min].reset_index(drop=True)


def build_graph(edges: pd.DataFrame) -> nx.Graph:
    graph = nx.Graph()
    for row in edges.itertuples(index=False):
        graph.add_edge(row.protein_a, row.protein_b, score=float(row.score),
                       distance=max(1e-6, 1.0 - float(row.score)))
    return graph


def calculate_metrics(graph: nx.Graph) -> pd.DataFrame:
    if graph.number_of_nodes() == 0:
        return pd.DataFrame(columns=[
            "protein", "degree", "weighted_degree", "betweenness_centrality",
            "clustering_coefficient"
        ])
    betweenness = nx.betweenness_centrality(graph, weight="distance", normalized=True)
    clustering = nx.clustering(graph, weight="score")
    rows = []
    for node in graph.nodes:
        rows.append({
            "protein": node,
            "degree": graph.degree(node),
            "weighted_degree": sum(d["score"] for _, _, d in graph.edges(node, data=True)),
            "betweenness_centrality": betweenness[node],
            "clustering_coefficient": clustering[node],
        })
    return pd.DataFrame(rows).sort_values(
        ["degree", "weighted_degree"], ascending=[False, False]
    ).reset_index(drop=True)


def draw_network(graph: nx.Graph, metrics: pd.DataFrame, path: Path, top_n: int):
    if graph.number_of_nodes() == 0:
        raise ValueError("No nodes remain after filtering; cannot draw an empty network.")
    pos = nx.spring_layout(graph, seed=42, weight="score")
    degree_map = dict(zip(metrics["protein"], metrics["degree"]))
    max_degree = max(degree_map.values(), default=1)
    node_sizes = [180 + 900 * degree_map.get(n, 0) / max_degree for n in graph.nodes]
    edge_widths = [0.5 + 2.0 * graph[u][v]["score"] for u, v in graph.edges]
    top_nodes = set(metrics.head(top_n)["protein"])
    node_border = ["black" if n in top_nodes else "white" for n in graph.nodes]

    plt.figure(figsize=(10, 8))
    nx.draw_networkx_edges(graph, pos, width=edge_widths, alpha=0.45)
    nx.draw_networkx_nodes(
        graph, pos, node_size=node_sizes, node_color="skyblue",
        edgecolors=node_border, linewidths=1.2
    )
    labels = {n: n for n in top_nodes}
    nx.draw_networkx_labels(graph, pos, labels=labels, font_size=8)
    plt.title("STRING protein association network (top-degree nodes labelled)")
    plt.axis("off")
    plt.tight_layout()
    plt.savefig(path, dpi=220)
    plt.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="STRING network TSV export")
    parser.add_argument("--score-min", type=float, default=0.4,
                        help="Minimum confidence score, 0-1 (default 0.4)")
    parser.add_argument("--top", type=int, default=15,
                        help="Number of top-degree nodes to label (default 15)")
    parser.add_argument("--out", default="ppi_analysis_output", help="Output directory")
    args = parser.parse_args()

    source = Path(args.input)
    if not source.is_file():
        parser.error(f"Input file does not exist: {source}")
    if not 0 <= args.score_min <= 1:
        parser.error("--score-min must be between 0 and 1")
    if args.top < 0:
        parser.error("--top cannot be negative")

    output = Path(args.out)
    output.mkdir(parents=True, exist_ok=True)
    try:
        edges = load_edges(source, args.score_min)
        graph = build_graph(edges)
        if graph.number_of_nodes() == 0:
            raise ValueError("No interactions remain. Check the input and/or lower --score-min.")
        metrics = calculate_metrics(graph)
        components = sorted(nx.connected_components(graph), key=len, reverse=True)
        metrics.to_csv(output / "node_metrics.csv", index=False)
        edges.to_csv(output / "filtered_interactions.csv", index=False)
        metrics.head(args.top).to_csv(output / "top_degree_nodes.csv", index=False)
        draw_network(graph, metrics, output / "ppi_network.png", args.top)

        summary = [
            f"Input: {source}",
            f"Minimum confidence score: {args.score_min:.3f}",
            f"Nodes: {graph.number_of_nodes()}",
            f"Edges: {graph.number_of_edges()}",
            f"Network density: {nx.density(graph):.6f}",
            f"Connected components: {len(components)}",
            f"Largest component size: {len(components[0])}",
            "",
            "Interpretation: STRING associations do not necessarily represent direct",
            "physical binding. Centrality metrics are descriptive properties of this",
            "selected network and are not proof of causal or clinical importance.",
        ]
        (output / "network_summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
        print("\n".join(summary))
        print(f"\nOutputs saved to: {output.resolve()}")
    except Exception as exc:
        print(f"Analysis failed: {exc}", file=sys.stderr)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
