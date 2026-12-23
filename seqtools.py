import csv
import sys
from Bio import SeqIO

STOPS = {"TAA", "TAG", "TGA"}

BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    b1 + b2 + b3: AMINO[i]
    for i, (b1, b2, b3) in enumerate(
        (b1, b2, b3) for b1 in BASES for b2 in BASES for b3 in BASES
    )
}


def read_fasta(path):
    """Return a list of (id, sequence) with sequences in upper case."""
    records = []
    for record in SeqIO.parse(path, "fasta"):
        records.append((record.id, str(record.seq).upper()))
    return records


def gc_content(seq):
    """Percentage of G and C (0 to 100). Ignore case. Empty sequence -> 0.0."""
    seq = seq.upper()
    if not seq:
        return 0.0
    gc = seq.count("G") + seq.count("C")
    return (gc / len(seq)) * 100.0


def reverse_complement(seq):
    """ATGC -> GCAT."""
    trans = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return seq.translate(trans)[::-1]


def translate(seq, to_stop=False):
    """Translate from the first base, codon by codon. '*' marks a stop.
    Ignore an incomplete codon at the end. If to_stop is True, stop before the first stop codon."""
    seq = seq.upper()
    aa = []
    for i in range(0, len(seq) - (len(seq) % 3), 3):
        codon = seq[i : i + 3]
        residue = CODON_TABLE.get(codon, "X")
        if to_stop and residue == "*":
            break
        aa.append(residue)
    return "".join(aa)


def longest_orf(seq):
    """Longest ORF on either strand: ATG ... first in-frame stop (stop included in the length).
    Return a dict: strand ('+' or '-'), start and end (1-based, on the FORWARD strand, start < end),
    length_nt, protein (without the stop). Return None if there is no ORF."""
    seq = seq.upper()
    n = len(seq)
    best = None

    for strand, s in [("+", seq), ("-", reverse_complement(seq))]:
        for frame in range(3):
            i = frame
            while i + 3 <= n:
                if s[i : i + 3] == "ATG":
                    j = i + 3
                    while j + 3 <= n:
                        codon = s[j : j + 3]
                        if codon in STOPS:
                            length_nt = (j + 3) - i
                            if best is None or length_nt > best["length_nt"]:
                                if strand == "+":
                                    start = i + 1
                                    end = j + 3
                                else:
                                    start = n - (j + 3) + 1
                                    end = n - i
                                best = {
                                    "strand": strand,
                                    "start": start,
                                    "end": end,
                                    "length_nt": length_nt,
                                    "protein": translate(s[i:j]),
                                }
                            break
                        j += 3
                    i = j + 3
                else:
                    i += 3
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
    for r in rows:
        print(r)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
