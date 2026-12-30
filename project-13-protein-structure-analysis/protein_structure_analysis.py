#!/usr/bin/env python3
"""Basic, reproducible protein structure analysis from a local PDB/mmCIF file.

Metrics are descriptive. The C-alpha radius of gyration and contact map are
coarse structural summaries, not structure-quality scores or functional claims.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from Bio.PDB import PDBParser, MMCIFParser, is_aa
from Bio.SeqUtils import seq1


def parse_structure(path: Path):
    suffix = path.suffix.lower()
    parser = MMCIFParser(QUIET=True) if suffix in {".cif", ".mmcif"} else PDBParser(QUIET=True)
    structure = parser.get_structure("input_structure", str(path))
    models = list(structure.get_models())
    if not models:
        raise ValueError("No coordinate model was found in the input file.")
    return models[0]


def residue_label(residue):
    hetflag, number, insertion = residue.id
    ins = insertion.strip()
    return f"{number}{ins}"


def analyse_chain(chain, cutoff: float, output_dir: Path):
    residues = [r for r in chain.get_residues() if is_aa(r, standard=False) and r.id[0] == " "]
    ca_residues = [r for r in residues if "CA" in r]
    if len(ca_residues) < 2:
        raise ValueError(f"Chain {chain.id!r} has fewer than two amino-acid C-alpha atoms.")

    sequence = "".join(seq1(r.resname, custom_map={"MSE": "M"}) for r in residues)
    coords = np.asarray([r["CA"].coord for r in ca_residues], dtype=float)
    centered = coords - coords.mean(axis=0)
    rg_ca = float(np.sqrt(np.mean(np.sum(centered ** 2, axis=1))))

    delta = coords[:, None, :] - coords[None, :, :]
    distances = np.sqrt(np.sum(delta ** 2, axis=2))
    contact_mask = (distances <= cutoff) & (np.triu(np.ones(distances.shape, dtype=bool), k=1))
    i_idx, j_idx = np.where(contact_mask)

    residue_rows = []
    for idx, residue in enumerate(residues, start=1):
        residue_rows.append({
            "sequence_index": idx,
            "residue_name": residue.resname,
            "residue_one_letter": seq1(residue.resname, custom_map={"MSE": "M"}),
            "pdb_residue_id": residue_label(residue),
            "has_CA_atom": "CA" in residue,
        })
    residue_df = pd.DataFrame(residue_rows)
    residue_df.to_csv(output_dir / f"chain_{chain.id}_residues.csv", index=False)

    ca_rows = []
    for idx, residue in enumerate(ca_residues):
        ca_rows.append({
            "ca_index": idx + 1,
            "residue_name": residue.resname,
            "pdb_residue_id": residue_label(residue),
            "x_angstrom": coords[idx, 0],
            "y_angstrom": coords[idx, 1],
            "z_angstrom": coords[idx, 2],
        })
    pd.DataFrame(ca_rows).to_csv(output_dir / f"chain_{chain.id}_ca_coordinates.csv", index=False)

    contacts = pd.DataFrame({
        "residue_i_ca_index": i_idx + 1,
        "residue_i_pdb_id": [residue_label(ca_residues[i]) for i in i_idx],
        "residue_j_ca_index": j_idx + 1,
        "residue_j_pdb_id": [residue_label(ca_residues[j]) for j in j_idx],
        "distance_angstrom": distances[i_idx, j_idx],
    })
    contacts.to_csv(output_dir / f"chain_{chain.id}_contacts.csv", index=False)

    plt.figure(figsize=(7, 6))
    plt.imshow(distances, origin="lower", interpolation="nearest", aspect="auto")
    plt.colorbar(label="C-alpha distance (Å)")
    plt.xlabel("C-alpha residue index")
    plt.ylabel("C-alpha residue index")
    plt.title(f"Chain {chain.id}: C-alpha distance map")
    plt.tight_layout()
    plt.savefig(output_dir / f"chain_{chain.id}_distance_map.png", dpi=200)
    plt.close()

    plt.figure(figsize=(7, 6))
    plt.imshow(contact_mask.astype(int), origin="lower", interpolation="nearest", aspect="auto", vmin=0, vmax=1)
    plt.colorbar(label=f"Contact (≤ {cutoff:g} Å)")
    plt.xlabel("C-alpha residue index")
    plt.ylabel("C-alpha residue index")
    plt.title(f"Chain {chain.id}: C-alpha contact map")
    plt.tight_layout()
    plt.savefig(output_dir / f"chain_{chain.id}_contact_map.png", dpi=200)
    plt.close()

    return {
        "chain_id": chain.id,
        "amino_acid_residues": len(residues),
        "residues_with_CA": len(ca_residues),
        "sequence": sequence,
        "ca_radius_of_gyration_angstrom": rg_ca,
        "contact_cutoff_angstrom": cutoff,
        "unique_CA_contacts": len(contacts),
        "mean_CA_pair_distance_angstrom": float(np.mean(distances[np.triu_indices_from(distances, k=1)])),
    }


def main():
    ap = argparse.ArgumentParser(description="Summarise a protein PDB or mmCIF structure.")
    ap.add_argument("--structure", required=True, help="Input .pdb, .ent, .cif or .mmcif file")
    ap.add_argument("--chain", default=None, help="Optional chain ID; default analyses all protein chains")
    ap.add_argument("--cutoff", type=float, default=8.0, help="C-alpha contact threshold in Å (default: 8.0)")
    ap.add_argument("--out", default="structure_analysis_output", help="Output directory")
    args = ap.parse_args()

    source = Path(args.structure)
    if not source.is_file():
        ap.error(f"Input structure file does not exist: {source}")
    if args.cutoff <= 0:
        ap.error("--cutoff must be greater than zero")

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        model = parse_structure(source)
        chains = [c for c in model.get_chains() if any(is_aa(r, standard=False) and r.id[0] == " " for r in c)]
        if args.chain is not None:
            chains = [c for c in chains if c.id == args.chain]
            if not chains:
                raise ValueError(f"Requested protein chain {args.chain!r} was not found.")
        summaries = [analyse_chain(c, args.cutoff, out) for c in chains]
        if not summaries:
            raise ValueError("No protein chains with standard polymer residues were found.")
        summary_df = pd.DataFrame([{k: v for k, v in s.items() if k != "sequence"} for s in summaries])
        summary_df.to_csv(out / "structure_summary.csv", index=False)
        with (out / "chain_sequences.fasta").open("w", encoding="utf-8") as handle:
            for s in summaries:
                handle.write(f">chain_{s['chain_id']}|source={source.name}\n{s['sequence']}\n")
        lines = [
            f"Input file: {source}",
            f"Model analysed: first coordinate model",
            f"Contact threshold: {args.cutoff:g} Å (C-alpha to C-alpha)",
            "",
            "Chain summaries:",
        ]
        for s in summaries:
            lines.extend([
                f"- Chain {s['chain_id']}: {s['amino_acid_residues']} amino-acid residues; "
                f"{s['residues_with_CA']} C-alpha atoms; C-alpha Rg = "
                f"{s['ca_radius_of_gyration_angstrom']:.3f} Å; "
                f"{s['unique_CA_contacts']} unique contacts.",
            ])
        lines.extend([
            "",
            "Interpretation note: C-alpha radius of gyration and contact maps are coarse",
            "descriptive metrics. They do not establish biological activity, stability,",
            "binding, or experimental structure quality.",
        ])
        (out / "analysis_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
        print(f"Analysis complete. Outputs saved in: {out.resolve()}")
        print(summary_df.to_string(index=False))
    except Exception as exc:
        print(f"Analysis failed: {exc}", file=sys.stderr)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
