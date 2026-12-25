# DNA Sequence Analysis (EdVyro Bioinformatics Task 1)

This project analyses 12 DNA sequences from a FASTA file. It reports each sequence's length and GC content, finds the longest open reading frame (ORF) on both strands and saves the results to CSV.

## How it works
- **Reading:** Biopython reads the FASTA file.
- **GC content:** (G + C) / length × 100.
- **Reverse complement:** swap A/T and G/C, then reverse.
- **Translation:** read codons using the standard genetic code. `*` marks a stop.
- **Longest ORF:** search all six reading frames for ATG to the first in-frame stop.

## How to run
```bash
pip install -r requirements.txt
pytest -q
mkdir -p results
python seqtools.py data/bio-sequences-sample.fasta results/sequence_summary.csv
```

## Hand-checked examples
| DNA | Protein | Reverse complement |
|---|---|---|
| ATGGCCTAA | MA* | TTAGGCCAT |
| ATGAAATTTGGGTGA | MKFG* | TCACCCAAATTTCAT |

## Results
- Longest ORF: SYN_SEQ_09 (474 nt, 157 amino acids).
- Highest GC content: SYN_SEQ_02 (63.70%).
- Lowest GC content: SYN_SEQ_12 (35.24%).
- Longest ORFs: 9 on the forward strand, 3 on the reverse strand.

Full results are in `results/sequence_summary.csv`. An ORF is only a possible coding region and does not prove that a protein is made.
