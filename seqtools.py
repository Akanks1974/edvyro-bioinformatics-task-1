"""seqtools: basic DNA sequence tools (EdVyro Bioinformatics Task 1).

Run the tests:      pytest -q
Run the report:     python seqtools.py data/bio-sequences-sample.fasta results/sequence_summary.csv
"""
import csv
import sys

STOPS = {"TAA", "TAG", "TGA"}

# Standard genetic code, bases in order T, C, A, G for the 1st, 2nd and 3rd positions
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = dict(zip((a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"), AMINO))


def read_fasta(path):
    """Return a list of (id, sequence) with sequences in upper case."""
    from Bio import SeqIO
    return [(r.id, str(r.seq).upper()) for r in SeqIO.parse(path, "fasta")]


def gc_content(seq):
    """Percentage of G and C (0 to 100). Ignore case. Empty sequence -> 0.0."""
    seq = seq.upper()
    if not seq:
        return 0.0
    return (seq.count("G") + seq.count("C")) / len(seq) * 100


def reverse_complement(seq):
    """ATGC -> GCAT."""
    pairs = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}
    return "".join(pairs.get(base, "N") for base in reversed(seq.upper()))


def translate(seq, to_stop=False):
    """Translate codon by codon. '*' marks a stop. Incomplete final codon is ignored."""
    seq = seq.upper()
    protein = ""
    for i in range(0, len(seq) - 2, 3):
        amino = CODONS.get(seq[i:i + 3], "X")
        if amino == "*" and to_stop:
            break
        protein += amino
    return protein


def longest_orf(seq):
    """Longest ORF (ATG to first in-frame stop) on either strand, or None."""
    seq = seq.upper()
    best = None
    for strand, s in (("+", seq), ("-", reverse_complement(seq))):
        for frame in range(3):
            start = None
            for i in range(frame, len(s) - 2, 3):
                codon = s[i:i + 3]
                if start is None and codon == "ATG":
                    start = i
                elif start is not None and codon in STOPS:
                    end = i + 3
                    if best is None or end - start > best["length_nt"]:
                        if strand == "+":
                            first, last = start + 1, end
                        else:
                            first, last = len(s) - end + 1, len(s) - start
                        best = {"strand": strand, "start": first, "end": last,
                                "length_nt": end - start,
                                "protein": translate(s[start:end], to_stop=True)}
                    start = None
    return best


def main(fasta_path, out_csv):
    rows = []
    for seq_id, seq in read_fasta(fasta_path):
        orf = longest_orf(seq)
        rows.append({
            "id": seq_id, "length": len(seq), "gc_percent": round(gc_content(seq), 2),
            "orf_strand": orf["strand"] if orf else "", "orf_start": orf["start"] if orf else "",
            "orf_end": orf["end"] if orf else "", "orf_length_nt": orf["length_nt"] if orf else 0,
            "protein_length_aa": len(orf["protein"]) if orf else 0,
        })
    with open(out_csv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
        print(f"{'ID':<14}{'Length':>8}{'GC %':>8}")
    for r in rows:
        print(f"{r['id']:<14}{r['length']:>8}{r['gc_percent']:>8.2f}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])