# DNA Sequence Alignment

A Python implementation of **global DNA sequence alignment** using the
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
├── tests/
│   └── test_alignment.py
├── results/                  # Generated when the program runs
├── main.py
└── README.md
```

## What the program does

1. Reads and validates DNA sequences from the FASTA file.
2. Aligns every unique pair of sequences using Needleman–Wunsch.
3. Calculates an alignment score and percentage identity for each pair.
4. Saves a summary as CSV and the complete alignments as a text file.

The dataset contains **8 sequences**, ranging from **66 to 156 bases**.
The program performs 8 × 7 / 2 = **28 unique pairwise alignments**. This is
pairwise alignment, not a single multiple-sequence alignment.

## Algorithm and scoring

The initial scoring scheme is intentionally simple:

| Operation | Score |
|---|---:|
| Matching bases | +1 |
| Mismatching bases | -1 |
| Gap | -1 |

For each cell in the dynamic programming matrix, the algorithm selects the
maximum of three possibilities:

- Diagonal: previous diagonal score plus the match or mismatch score.
- Up: previous row score plus the gap penalty.
- Left: previous column score plus the gap penalty.

The first row and first column are initialized with cumulative gap penalties.
Traceback starts at the bottom-right cell and reconstructs an optimal global
alignment. If multiple paths have the same score, this implementation chooses
diagonal first, then up, then left.

## Results and interpretation

The program completed all **28 pairwise comparisons** and generated the CSV
summary and text alignments.

| Sequence pair | Alignment score | Identity |
|---|---:|---:|
| Teff_Kuncho – Teff_Magna | 144 | 98.00% |
| Teff_Kuncho – Finger_Millet/Dagussa | 114 | 88.00% |
| Teff_Magna – Finger_Millet/Dagussa | 114 | 88.00% |
| Teff_Kuncho – Sorghum | 108 | 83.75% |
| Teff_Kuncho – Barley | 106 | 84.87% |

The highest identity was between **Teff_Kuncho and Teff_Magna (98.00%)**,
indicating that these two supplied sequences are highly similar under this
alignment and identity definition.

The lowest identity was between **Coffee and Teff_new_species (37.91%)**, with
an alignment score of -37. The next-lowest identities involved Teff_new_species
as well: Enset (39.60%) and Sorghum (41.03%). These results show lower sequence
similarity in the selected pairwise comparisons. They do not, by themselves,
establish evolutionary relationships or prove that two plants are biologically
unrelated. The shorter length of Teff_new_species (66 bases) is also important
when interpreting these comparisons.

**Percentage identity** is calculated as the number of matching positions
where both aligned characters are bases, divided by the total alignment length
including gap columns, then multiplied by 100. It is therefore a descriptive
measure for the alignment produced by this scoring scheme, not a complete
measure of biological relatedness. A negative alignment score means that
mismatch and gap penalties outweigh the match rewards under the chosen
parameters.

## Run the program

Requires Python 3.8 or later. No third-party packages are needed.

```bash
python main.py
```

The program creates:

- `results/alignment_summary.csv`: sequence pairs, scores, and percentage identity.
- `results/pairwise_alignments.txt`: aligned sequence strings and their scores.

## Run tests

Run the unit tests from the project root:

```bash
python -m unittest discover -s tests -v
```

The test suite contains 8 tests covering identical sequences, mismatches, gaps,
empty sequences, custom scoring, pairwise comparison counts, identity
calculation, and reading the supplied FASTA dataset. All 8 tests passed in the
local verification run.

## Algorithm complexity

For sequences of lengths *m* and *n*, Needleman–Wunsch takes **O(m × n) time**
and **O(m × n) space** with the full scoring matrix used for traceback.

## Scope and limitations

This implementation performs **global alignment**, which attempts to align the
entire length of both sequences. It does not implement local alignment or
multiple-sequence alignment. The scoring parameters are simple and are not
calibrated for a particular gene or biological question. The supplied sequences
may differ in length and biological context, so results should be interpreted
carefully.

The core alignment algorithm is implemented directly in Python. No external
sequence-alignment package is used.

## References

1. Needleman, S. B., & Wunsch, C. D. (1970). A general method applicable to the
   search for similarities in the amino acid sequence of two proteins.
   *Journal of Molecular Biology, 48*(3), 443–453.
   https://doi.org/10.1016/0022-2836(70)90057-4
2. National Center for Biotechnology Information. *Biological Sequence
   Analysis: Pairwise Alignment and Dynamic Programming.*
   https://www.ncbi.nlm.nih.gov/books/NBK550342/
3. European Bioinformatics Institute. *Pairwise sequence alignment.*
   https://www.ebi.ac.uk/training/online/courses/guide-to-sequence-analysis-tools/sequence-alignment/pairwise-sequence-alignment/
