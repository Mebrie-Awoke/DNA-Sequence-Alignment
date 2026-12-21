# DNA Sequence Alignment

A Python implementation of **global and local pairwise DNA sequence alignment** using dynamic programming. The project applies the Needleman–Wunsch and Smith–Waterman algorithms to the supplied crop DNA dataset. Both alignment algorithms are implemented from scratch without using a sequence-alignment library.

## Project objectives

- Read and validate DNA sequences from a FASTA file.
- Implement global alignment with Needleman–Wunsch.
- Implement local alignment with Smith–Waterman.
- Compare the two methods across every unique pair in the dataset.
- Save alignment results as CSV and readable text files.
- Visualize sequence identity and compare global and local alignment results.

## Dataset

The supplied file is `Data/crops_dna_sequence.fasta`. It contains **8 crop DNA sequences**, ranging from **66 to 156 bases** in length.

The program performs one alignment for each unique pair of sequences:

\[
\frac{8 \times 7}{2} = 28 \text{ pairwise comparisons}
\]

These are pairwise comparisons; the project does not perform multiple-sequence alignment.

## Algorithms

### Needleman–Wunsch: global alignment

Needleman–Wunsch aligns both complete sequences from beginning to end. It initializes the first row and column with cumulative gap penalties, fills a dynamic-programming score matrix, and traces back from the bottom-right cell to recover an optimal global alignment.

For each cell, it chooses the maximum of:

- **Diagonal:** previous diagonal score plus a match or mismatch score.
- **Up:** previous row score plus the gap penalty.
- **Left:** previous column score plus the gap penalty.

### Smith–Waterman: local alignment

Smith–Waterman finds the highest-scoring matching region within two sequences. Its recurrence includes zero as an option, allowing a low-scoring region to be abandoned. Traceback begins at the highest-scoring cell and stops when it reaches a zero-valued cell.

### Scoring scheme

Both algorithms use the same default scoring parameters:

| Operation | Score |
|---|---:|
| Matching bases | +1 |
| Mismatching bases | -1 |
| Gap | -1 |

The algorithms solve different alignment objectives. Their raw scores should therefore **not** be interpreted as directly comparable measurements: Needleman–Wunsch scores a complete global alignment, while Smith–Waterman scores the best local region.

## Results and interpretation

The program generates **28 global alignments** and **28 local alignments** from the eight supplied sequences.

Examples from the global results:

| Sequence pair | Needleman–Wunsch score | Global identity |
|---|---:|---:|
| Teff_Kuncho – Teff_Magna | 144 | 98.00% |
| Teff_Kuncho – Finger_Millet/Dagussa | 114 | 88.00% |
| Teff_Kuncho – Sorghum | 108 | 83.75% |
| Teff_Kuncho – Barley | 106 | 84.87% |

Teff_Kuncho and Teff_Magna have the highest global identity among the reported comparisons above. Coffee and Teff_new_species have the lowest global identity in the dataset comparison (**37.91%**, score **-37**).

**Percentage identity** is calculated as the number of matching aligned positions where both characters are bases, divided by the total alignment length including gap columns, then multiplied by 100. It describes the alignment returned under the selected scoring scheme; it is not, by itself, proof of evolutionary or biological relatedness.

For example, Teff_Kuncho and Teff_new_species have **44.00% global identity**. Their local alignment has **100% identity over 52 alignment columns**. This means the selected local region matches exactly; it does not mean the complete sequences are identical.

The file `results/algorithm_comparison.csv` contains both algorithms' scores, identity percentages, and alignment lengths for every sequence pair.

## Visualization

The visualization script creates `results/alignment_comparison_visualization.png` with three panels:

1. A heatmap of Needleman–Wunsch global identity for all sequence pairs.
2. A heatmap of Smith–Waterman local identity for all sequence pairs.
3. A scatter plot comparing global and local identity across the 28 pairs. Point color represents local alignment length divided by global alignment length.

The heatmaps show pairwise identity percentages. The scatter plot helps illustrate how the identity values and alignment lengths differ between global and local alignment.

## Project structure

```text
DNA-Sequence-Alignment/
├── Data/
│   └── crops_dna_sequence.fasta
├── src/
│   └── sequence_alignment.py
├── tests/
│   └── test_alignment.py
├── results/
│   ├── needleman_wunsch_summary.csv
│   ├── needleman_wunsch_alignments.txt
│   ├── smith_waterman_summary.csv
│   ├── smith_waterman_alignments.txt
│   ├── algorithm_comparison.csv
│   └── alignment_comparison_visualization.png
├── main.py
├── visualize_results.py
├── requirements.txt
└── README.md
```

## Setup and usage

Python 3.8 or later is recommended. The core alignment implementation uses the Python standard library. Matplotlib and NumPy are required for generating the visualization.

Create and activate a virtual environment, then install the visualization dependencies:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Run both alignment algorithms and generate the CSV and text results:

```bash
python main.py
```

Generate the visualization from the comparison CSV:

```bash
python visualize_results.py
```

## Generated files

Running `python main.py` creates:

- `results/needleman_wunsch_summary.csv`: global pairwise scores and identity percentages.
- `results/needleman_wunsch_alignments.txt`: complete global aligned sequence strings and scores.
- `results/smith_waterman_summary.csv`: local pairwise scores and identity percentages.
- `results/smith_waterman_alignments.txt`: local aligned sequence regions and scores.
- `results/algorithm_comparison.csv`: side-by-side metrics and alignment lengths for each pair.

Running `python visualize_results.py` creates:

- `results/alignment_comparison_visualization.png`: global and local identity heatmaps and a comparison scatter plot.

## Tests

Run the unit tests from the project root:

```bash
python -m unittest discover -s tests -v
```

The test suite contains **18 tests** covering FASTA reading, global and local alignment behavior, custom scoring, alignment integrity, pairwise comparison counts, and result generation.

## Algorithm complexity

For two sequences of lengths \(m\) and \(n\), both implementations fill a dynamic-programming matrix with \((m+1)(n+1)\) cells.

| Algorithm | Time complexity | Space complexity |
|---|---|---|
| Needleman–Wunsch | \(O(mn)\) | \(O(mn)\) |
| Smith–Waterman | \(O(mn)\) | \(O(mn)\) |

The full matrix is retained to support traceback and reconstruction of the aligned sequences.

## Scope and limitations

- The project performs pairwise global and local alignment, not multiple-sequence alignment.
- The default match, mismatch, and gap scores are simple demonstration parameters and are not calibrated for a specific gene or biological study.
- Identity percentages depend on the alignment method, scoring parameters, and alignment length.
- A high local identity may describe only a short region of two sequences.
- Alignment scores and identity percentages alone do not establish evolutionary relationships or biological function.

The core Needleman–Wunsch and Smith–Waterman algorithms are implemented directly in Python. No external package is used to perform the alignments.

## References

1. Needleman, S. B., & Wunsch, C. D. (1970). A general method applicable to the search for similarities in the amino acid sequence of two proteins. *Journal of Molecular Biology, 48*(3), 443–453. https://doi.org/10.1016/0022-2836(70)90057-4
2. Smith, T. F., & Waterman, M. S. (1981). Identification of common molecular subsequences. *Journal of Molecular Biology, 147*(1), 195–197. https://doi.org/10.1016/0022-2836(81)90087-5
3. National Center for Biotechnology Information. *Biological Sequence Analysis: Pairwise Alignment and Dynamic Programming.* https://www.ncbi.nlm.nih.gov/books/NBK550342/
4. European Bioinformatics Institute. *Pairwise sequence alignment.* https://www.ebi.ac.uk/training/online/courses/guide-to-sequence-analysis-tools/sequence-alignment/pairwise-sequence-alignment/
