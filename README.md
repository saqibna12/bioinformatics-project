# Bioinformatics Sequence Tools (`seqtools.py`)

A Python command-line tool built with Biopython to parse FASTA sequences, calculate GC content, translate DNA into protein sequences, and identify the longest Open Reading Frame (ORF) across both forward (`+`) and reverse (`-`) strands.

## Setup & Installation

Install the required dependencies (`biopython` and `pytest`):

```bash
pip install biopython pytest
```

## Running Tests

Run the test suite to verify all functions pass:

```bash
pytest -q
```
Output: `6 passed`

## Usage

Run `seqtools.py` on an input FASTA file and export the summary metrics to a CSV file:

```bash
python seqtools.py input.fasta results.csv
```

## NCBI ORFfinder Manual Verification

Two results from `results.csv` were verified manually against [NCBI ORFfinder](https://nih.gov) (parameters: `ATG only` start codon, minimum ORF length `30` nt):

1. **`SYN_SEQ_01`**
   * **Sequence Length:** 540 nt (GC content: 62.41%)
   * **Strand:** `+`
   * **Coordinates (1-based):** `72..368`
   * **ORF Length:** 297 nt (98 aa)
   * **Verification:** Confirmed matching strand, start/stop coordinates, and amino acid length in NCBI ORFfinder.

2. **`SYN_SEQ_02`**
   * **Sequence Length:** 540 nt (GC content: 63.70%)
   * **Strand:** `-`
   * **Coordinates (1-based):** `175..435`
   * **ORF Length:** 261 nt (86 aa)
   * **Verification:** Confirmed matching strand, start/stop coordinates, and amino acid length in NCBI ORFfinder.