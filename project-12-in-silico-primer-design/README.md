# In-silico PCR Primer Design and Evaluation

**Project 12 | Molecular biology + bioinformatics | Python, Biopython and Primer3**

## Aim

Design candidate PCR primer pairs computationally from a DNA template and evaluate basic primer properties before any laboratory planning. This project demonstrates how sequence analysis supports molecular biology assay design.

## Learning objectives

- Read and validate a DNA FASTA sequence.
- Generate candidate forward and reverse primer pairs with Primer3.
- Evaluate primer length, GC percentage, melting temperature (Tm), Tm difference and predicted amplicon size.
- Export primer sequences and a concise quality report.
- Understand why computational primer design is not equivalent to experimental validation.

## Dataset and transparency

If no FASTA file is supplied, the script generates a reproducible **synthetic DNA template** using a fixed random seed. It is not a real gene, organism, reference genome or clinical sequence.

You can optionally provide a DNA FASTA file that you are permitted to use. Confirm its organism, accession/version, strand and target region from the original source before interpreting results.

## Requirements

- Python 3.10+
- Biopython
- primer3-py
- pandas

Install dependencies:

```bash
python -m pip install biopython primer3-py pandas
```

## Run

Use the included synthetic template:

```bash
python primer_design.py
```

Or provide a FASTA file:

```bash
python primer_design.py --fasta path/to/your_template.fasta
```

Optional output directory:

```bash
python primer_design.py --fasta path/to/your_template.fasta --outdir results
```

## Workflow

1. Parse the FASTA record and validate nucleotide characters.
2. If no input is provided, generate and label a synthetic template.
3. Pass the template to Primer3 with documented primer length, Tm, GC and product-size constraints.
4. Retrieve the candidate primer pairs and Primer3 quality metrics.
5. Export a CSV table and FASTA file containing the candidates.
6. Write a run summary that records the input type and design settings.

## Outputs

The script creates:

- `template_used.fasta` — sequence used in the run (synthetic if no FASTA was supplied).
- `primer_candidates.csv` — candidate primer sequences and quality metrics.
- `primer_candidates.fasta` — forward and reverse primer records.
- `design_summary.txt` — input provenance, settings and interpretation notes.

## Interpretation guide

| Parameter | What it indicates | General screening consideration |
|---|---|---|
| Primer length | Number of nucleotides | Often screened around 18–25 nt |
| GC percentage | Fraction of G and C bases | Common initial range is about 40–60% |
| Melting temperature | Estimated primer-template duplex stability | Forward and reverse Tm should be reasonably close |
| Tm difference | Difference between pair members | Smaller differences are generally preferred |
| Amplicon size | Predicted PCR product length | Must suit the intended assay |
| Primer3 penalty | Composite design penalty | Lower values indicate a better score under the chosen settings, not guaranteed specificity |

These are starting design filters, not universal rules. Assay type, polymerase chemistry, target sequence and experimental conditions matter.

## Essential scientific limitations

- Primer3 evaluates design characteristics against the supplied template; this script does **not** perform genome-wide off-target screening.
- A primer pair matching a synthetic template is not evidence of specificity in a real organism.
- For real targets, independently check specificity against the correct reference genome/transcriptome using an appropriate tool such as NCBI Primer-BLAST.
- Check transcript isoforms, pseudogenes, known variants, repeats and sample-specific sequence differences where relevant.
- Hairpins and primer-dimers can be assessed with additional tools, but computational predictions remain estimates.
- No wet-lab PCR was performed as part of this computational project. Candidate primers require expert review and supervised laboratory validation before research use.

## Connection to the portfolio

- Projects 02–03: sequence-level DNA and protein analysis.
- Projects 06–11: gene-expression analysis, cross-cohort comparison, enrichment and RNA-seq.
- Project 12: translating a DNA target sequence into a computationally evaluated PCR primer design.

## References and software

1. Untergasser A, et al. Primer3—new capabilities and interfaces. *Nucleic Acids Research*. 2012;40(15):e115. https://doi.org/10.1093/nar/gks596
2. Koressaar T, Remm M. Enhancements and modifications of primer design program Primer3. *Bioinformatics*. 2007;23(10):1289–1291. https://doi.org/10.1093/bioinformatics/btm091
3. Biopython documentation: https://biopython.org/
4. Primer3 documentation: https://primer3.org/

---
Educational computational project. Do not describe synthetic sequences or unvalidated in-silico candidates as experimental findings.
