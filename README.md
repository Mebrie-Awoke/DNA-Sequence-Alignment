# DNA Sequence Alignment

A simple Python implementation of **global DNA sequence alignment** using the
Needleman–Wunsch dynamic programming algorithm. The project uses the crop DNA
sequences supplied for the assignment and implements the alignment algorithm
from scratch.

## Project structure

```text
DNA-Sequence-Alignment/
├── Data/
│   └── crops_dna_sequence.fasta
├── src/
│   └── sequence_alignment.py
├── results/                  # Created when the program runs
├── main.py
└── README.md
```

## What the program does

1. Reads and validates DNA sequences from the FASTA file.
2. Aligns every unique pair of sequences using Needleman–Wunsch.
3. Calculates an alignment score and percentage identity for each pair.
4. Saves a summary as CSV and the complete alignments as a text file.

Dataset inspection found **8 sequences**, ranging from **66 to 156 bases**.
The program performs 8 × 7 / 2 = **28 pairwise alignments**. The two Teff
sequences `Teff_Kuncho` and `Teff_Magna` have the highest score in this run:
144, with 98.0% identity under the scoring scheme below. This is pairwise
alignment, not a single multiple-sequence alignment.

## Scoring

The initial scoring scheme is intentionally simple:

| Operation | Score |
|---|---:|
| Matching bases | +1 |
| Mismatching bases | -1 |
| Gap | -1 |

For each matrix cell, the algorithm chooses the maximum of diagonal
(match/mismatch), above (gap), and left (gap) scores. Traceback reconstructs
one optimal global alignment. If multiple alignments have the same score,
the implementation chooses diagonal first, then up, then left.

## Run

Requires Python 3.8 or later. No third-party packages are needed.

```bash
python main.py
```

The program creates:

- `results/alignment_summary.csv`: sequence pairs, scores, and percentage identity.
- `results/pairwise_alignments.txt`: the aligned sequence strings and their scores.

## Algorithm complexity

For sequences of lengths *m* and *n*, Needleman–Wunsch takes **O(m × n) time**
and **O(m × n) space** with the full scoring matrix used for traceback.

## Scope and limitations

The algorithm finds an optimal **global** alignment for the selected scoring
scheme; this does not automatically mean it is the biologically best
interpretation. The provided sequences may differ in length and biological
context, so results should be interpreted carefully. Percentage identity here
is the number of matching non-gap base pairs divided by the total alignment
length, including gap columns.

The core alignment is implemented directly in Python. No external sequence
alignment package is used.
