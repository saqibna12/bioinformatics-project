import csv
import os
from Bio import SeqIO
from Bio.Seq import Seq

STOP_CODONS = {"TAA", "TAG", "TGA"}


def read_fasta(filepath):
    """Read sequences from a FASTA file using Biopython."""
    return list(SeqIO.parse(filepath, "fasta"))


def gc_content(seq):
    """Calculate GC content as a percentage (0-100), rounded to 2 decimal places."""
    s = str(seq).upper()
    if not s:
        return 0.0
    gc = s.count("G") + s.count("C")
    return round((gc / len(s)) * 100, 2)


def reverse_complement(seq):
    """Return the reverse complement of a DNA sequence."""
    return str(Seq(str(seq).upper()).reverse_complement())


def translate_dna(seq, to_stop=True):
    """Translate a DNA sequence into a protein sequence."""
    return str(Seq(str(seq).upper()).translate(to_stop=to_stop))


def find_longest_orf(seq):
    """
    Find the longest open reading frame (ATG to in-frame TAA/TAG/TGA) across
    all 6 reading frames (forward and reverse strands).

    Coordinates are 1-based on the forward strand and include the 3-bp stop
    codon in orf_length_bp. Protein length excludes the stop codon.
    """
    s_fwd = str(seq).upper()
    n = len(s_fwd)
    s_rev = reverse_complement(s_fwd)

    best = {
        "strand": "+",
        "frame": 1,
        "start_1based": 0,
        "end_1based": 0,
        "orf_length_bp": 0,
        "protein_length_aa": 0,
        "protein_sequence": "",
    }

    for strand, s in [("+", s_fwd), ("-", s_rev)]:
        for frame in range(3):
            i = frame
            while i + 3 <= n:
                if s[i : i + 3] == "ATG":
                    j = i + 3
                    while j + 3 <= n:
                        if s[j : j + 3] in STOP_CODONS:
                            orf_len = (j + 3) - i
                            if orf_len > best["orf_length_bp"]:
                                if strand == "+":
                                    start_1 = i + 1
                                    end_1 = j + 3
                                else:
                                    start_1 = n - (j + 3) + 1
                                    end_1 = n - i
                                prot = translate_dna(s[i:j], to_stop=True)
                                best = {
                                    "strand": strand,
                                    "frame": frame + 1,
                                    "start_1based": start_1,
                                    "end_1based": end_1,
                                    "orf_length_bp": orf_len,
                                    "protein_length_aa": len(prot),
                                    "protein_sequence": prot,
                                }
                            break
                        j += 3
                i += 3

    return best


def analyze_fasta(fasta_path, output_csv="results/sequence_summary.csv"):
    """Analyze all sequences in a FASTA file, print a table, and save CSV."""
    records = read_fasta(fasta_path)
    rows = []

    print(
        f"{'ID':<12} {'Length':>6} {'GC%':>6} {'Strand':>6} {'Frame':>5} "
        f"{'Start':>6} {'End':>6} {'ORF_bp':>6} {'AA':>4}"
    )
    print("-" * 68)

    for rec in records:
        seq = str(rec.seq)
        length = len(seq)
        gc = gc_content(seq)
        orf = find_longest_orf(seq)

        print(
            f"{rec.id:<12} {length:>6} {gc:>6.2f} {orf['strand']:>6} {orf['frame']:>5} "
            f"{orf['start_1based']:>6} {orf['end_1based']:>6} {orf['orf_length_bp']:>6} {orf['protein_length_aa']:>4}"
        )

        rows.append({
            "seq_id": rec.id,
            "length_bp": length,
            "gc_percent": gc,
            "orf_strand": orf["strand"],
            "orf_frame": orf["frame"],
            "orf_start_1based": orf["start_1based"],
            "orf_end_1based": orf["end_1based"],
            "orf_length_bp": orf["orf_length_bp"],
            "protein_length_aa": orf["protein_length_aa"],
            "protein_sequence": orf["protein_sequence"],
        })

    if rows:
        os.makedirs(os.path.dirname(output_csv), exist_ok=True)
        with open(output_csv, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        print(f"\nSaved results to {output_csv}")


if __name__ == "__main__":
    analyze_fasta("data/bio-sequences-sample.fasta")
