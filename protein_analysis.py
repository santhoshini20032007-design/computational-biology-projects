from pathlib import Path
import csv

ROOT = Path(__file__).resolve().parents[1]
FASTA = ROOT / "data" / "sample_protein.fasta"
RESULTS = ROOT / "results"
REPORT = RESULTS / "protein_analysis_report.txt"
CSV_OUT = RESULTS / "amino_acid_composition.csv"

# Average residue masses in daltons (Da), commonly used for an approximate
# unmodified polypeptide mass calculation.
RESIDUE_MASS = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886,
    "C": 103.1388, "E": 129.1155, "Q": 128.1307, "G": 57.0519,
    "H": 137.1411, "I": 113.1594, "L": 113.1594, "K": 128.1741,
    "M": 131.1926, "F": 147.1766, "P": 97.1167, "S": 87.0782,
    "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326
}

def read_fasta(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    sequence = "".join(
        line.strip().upper()
        for line in lines
        if line.strip() and not line.startswith(">")
    )
    invalid = sorted(set(sequence) - set(RESIDUE_MASS))
    if invalid:
        raise ValueError(f"Unsupported amino-acid symbols: {invalid}")
    if not sequence:
        raise ValueError("No protein sequence found in FASTA file.")
    return sequence

def main():
    sequence = read_fasta(FASTA)
    length = len(sequence)
    counts = {aa: sequence.count(aa) for aa in RESIDUE_MASS}
    molecular_weight = sum(RESIDUE_MASS[aa] for aa in sequence) + 18.0153

    RESULTS.mkdir(exist_ok=True)
    with CSV_OUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Amino_acid", "Count", "Percentage"])
        for aa in sorted(RESIDUE_MASS):
            count = counts[aa]
            percentage = count / length * 100
            writer.writerow([aa, count, f"{percentage:.2f}"])

    lines = [
        "PROTEIN SEQUENCE ANALYSIS REPORT",
        "================================",
        f"Sequence length: {length} amino acids",
        f"Approximate molecular weight: {molecular_weight:.2f} Da",
        "",
        "Amino-acid counts:"
    ]
    for aa in sorted(RESIDUE_MASS):
        if counts[aa]:
            lines.append(f"{aa}: {counts[aa]} ({counts[aa] / length * 100:.2f}%)")
    lines += [
        "",
        "Note: Approximate mass assumes an unmodified, linear protein.",
        "Educational example sequence; not a validated protein record."
    ]
    REPORT.write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    print(f"\nReport saved to: {REPORT}")
    print(f"Composition CSV saved to: {CSV_OUT}")

if __name__ == "__main__":
    main()
