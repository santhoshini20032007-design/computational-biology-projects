from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FASTA = ROOT / "data" / "sample_sequence.fasta"
RESULTS = ROOT / "results"
REPORT = RESULTS / "dna_analysis_report.txt"

def read_fasta(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    sequence = "".join(
        line.strip().upper()
        for line in lines
        if line.strip() and not line.startswith(">")
    )
    invalid = sorted(set(sequence) - set("ATGC"))
    if invalid:
        raise ValueError(f"Invalid DNA characters: {invalid}")
    if not sequence:
        raise ValueError("No sequence found in FASTA file.")
    return sequence

def reverse_complement(sequence):
    table = str.maketrans("ATGC", "TACG")
    return sequence.translate(table)[::-1]

def main():
    sequence = read_fasta(FASTA)
    counts = {base: sequence.count(base) for base in "ATGC"}
    length = len(sequence)
    gc = (counts["G"] + counts["C"]) / length * 100
    rev_comp = reverse_complement(sequence)

    lines = [
        "DNA SEQUENCE ANALYSIS REPORT",
        "============================",
        f"Sequence length: {length} bp",
        f"A count: {counts['A']}",
        f"T count: {counts['T']}",
        f"G count: {counts['G']}",
        f"C count: {counts['C']}",
        f"GC content: {gc:.2f}%",
        "",
        f"Reverse complement: {rev_comp}",
        "",
        "Educational example sequence; not experimental or clinical data."
    ]
    RESULTS.mkdir(exist_ok=True)
    REPORT.write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    print(f"\nReport saved to: {REPORT}")

if __name__ == "__main__":
    main()
