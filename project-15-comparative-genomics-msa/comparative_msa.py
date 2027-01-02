#!/usr/bin/env python3
"""Run MUSCLE MSA and calculate simple alignment conservation metrics."""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
import shutil
import subprocess
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import AlignIO, SeqIO

DNA_CHARS = set("ACGTUNRYKMSWBDHV-.")
PROTEIN_CHARS = set("ABCDEFGHIKLMNPQRSTVWXYZJUO*-.")


def sequence_composition(sequence: str, mode: str) -> dict:
    seq = sequence.upper()
    if mode == "nucleotide":
        valid = [c for c in seq if c in "ACGTU"]
        gc = (sum(c in "GC" for c in valid) / len(valid)) if valid else np.nan
        return {"valid_residues": len(valid), "GC_fraction": gc}
    valid = [c for c in seq if c.isalpha()]
    return {"valid_residues": len(valid), "GC_fraction": np.nan}


def validate_fasta(path: Path, mode: str):
    records = list(SeqIO.parse(str(path), "fasta"))
    if len(records) < 2:
        raise ValueError("At least two FASTA sequences are required for an MSA.")
    ids = [r.id for r in records]
    if len(ids) != len(set(ids)):
        raise ValueError("FASTA record identifiers must be unique.")
    allowed = DNA_CHARS if mode == "nucleotide" else PROTEIN_CHARS
    for record in records:
        seq = str(record.seq).upper()
        if not seq:
            raise ValueError(f"Sequence {record.id!r} is empty.")
        invalid = sorted(set(seq) - allowed)
        if invalid:
            raise ValueError(
                f"Sequence {record.id!r} contains characters invalid for {mode}: {invalid}"
            )
    return records


def run_muscle(input_path: Path, output_path: Path, executable: str):
    resolved = shutil.which(executable)
    if resolved is None:
        raise FileNotFoundError(
            f"Cannot find MUSCLE executable {executable!r}. Install MUSCLE and add it to PATH."
        )
    # MUSCLE v5 syntax. Output is written as aligned FASTA.
    command = [resolved, "-align", str(input_path), "-output", str(output_path)]
    completed = subprocess.run(command, capture_output=True, text=True)
    if completed.returncode != 0:
        raise RuntimeError(
            "MUSCLE failed.\n"
            f"Command: {' '.join(command)}\n"
            f"stderr: {completed.stderr.strip()}"
        )
    if not output_path.is_file() or output_path.stat().st_size == 0:
        raise RuntimeError("MUSCLE completed without producing a non-empty alignment file.")


def alignment_metrics(alignment):
    n_sequences = len(alignment)
    n_columns = alignment.get_alignment_length()
    rows = []
    for col_index in range(n_columns):
        column = [str(record.seq[col_index]).upper() for record in alignment]
        non_gap = [c for c in column if c not in {"-", "."}]
        gaps = n_sequences - len(non_gap)
        if non_gap:
            counts = Counter(non_gap)
            most_common_count = counts.most_common(1)[0][1]
            conservation = most_common_count / len(non_gap)
        else:
            conservation = np.nan
        rows.append({
            "alignment_position_1_based": col_index + 1,
            "gap_count": gaps,
            "gap_fraction": gaps / n_sequences,
            "non_gap_count": len(non_gap),
            "simple_conservation": conservation,
        })
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Input homologous FASTA sequences")
    parser.add_argument("--type", choices=["nucleotide", "protein"], default="nucleotide")
    parser.add_argument("--muscle", default="muscle", help="MUSCLE executable name/path")
    parser.add_argument("--out", default="msa_output", help="Output directory")
    args = parser.parse_args()

    source = Path(args.input)
    if not source.is_file():
        parser.error(f"Input FASTA file does not exist: {source}")
    output = Path(args.out)
    output.mkdir(parents=True, exist_ok=True)

    try:
        records = validate_fasta(source, args.type)
        summary_rows = []
        for record in records:
            seq = str(record.seq).upper()
            comp = sequence_composition(seq, args.type)
            summary_rows.append({
                "sequence_id": record.id,
                "description": record.description,
                "length": len(seq),
                **comp,
            })
        pd.DataFrame(summary_rows).to_csv(
            output / "input_sequence_summary.csv", index=False
        )

        aligned_path = output / "aligned_sequences.fasta"
        run_muscle(source, aligned_path, args.muscle)
        alignment = AlignIO.read(str(aligned_path), "fasta")
        if len(alignment) != len(records):
            raise ValueError("Aligned record count differs from input record count.")
        lengths = {len(record.seq) for record in alignment}
        if len(lengths) != 1:
            raise ValueError("MUSCLE output is not rectangular; alignment lengths differ.")

        metrics = alignment_metrics(alignment)
        metrics.to_csv(output / "alignment_column_metrics.csv", index=False)
        plt.figure(figsize=(10, 4.5))
        plt.plot(
            metrics["alignment_position_1_based"],
            metrics["simple_conservation"],
            linewidth=1.2,
        )
        plt.ylim(-0.02, 1.02)
        plt.xlabel("Alignment position")
        plt.ylabel("Simple conservation (0–1)")
        plt.title("Multiple sequence alignment conservation profile")
        plt.tight_layout()
        plt.savefig(output / "conservation_profile.png", dpi=220)
        plt.close()

        n_cols = alignment.get_alignment_length()
        mean_cons = metrics["simple_conservation"].mean()
        mean_gap = metrics["gap_fraction"].mean()
        summary = [
            f"Input FASTA: {source}",
            f"Sequence type: {args.type}",
            f"Sequences aligned: {len(alignment)}",
            f"Alignment columns: {n_cols}",
            f"Mean simple conservation: {mean_cons:.4f}" if pd.notna(mean_cons)
            else "Mean simple conservation: not available",
            f"Mean gap fraction: {mean_gap:.4f}",
            "",
            "Conservation is the most frequent non-gap character fraction per column.",
            "It is a descriptive identity measure, not an evolutionary model.",
            "Sequence similarity alone does not establish orthology or function.",
        ]
        (output / "alignment_summary.txt").write_text(
            "\n".join(summary) + "\n", encoding="utf-8"
        )
        print("\n".join(summary))
        print(f"\nOutputs saved to: {output.resolve()}")
    except Exception as exc:
        print(f"Analysis failed: {exc}", file=sys.stderr)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
