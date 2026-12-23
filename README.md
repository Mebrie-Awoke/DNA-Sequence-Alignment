# DNA Sequence Alignment Using Dynamic Programming

## 1. Project overview

DNA sequence alignment is a fundamental bioinformatics task. It places two DNA sequences side by side to identify matching bases, substitutions, and insertions or deletions represented by gaps.

This project applies **dynamic programming (DP)** to a practical pairwise sequence-alignment problem using a supplied collection of crop DNA sequences. It implements two classic algorithms directly in Python:

- **Needleman–Wunsch** for global alignment: compares two sequences across their full lengths.
- **Smith–Waterman** for local alignment: identifies the highest-scoring matching region within two sequences.

The purpose is not simply to calculate similarity. It is to understand how dynamic programming solves overlapping subproblems, reconstructs an optimal alignment, and produces results that can be examined and compared.

> **Implementation note:** Both alignment algorithms are implemented from scratch. No external sequence-alignment package is used to calculate alignments. Python's standard library handles FASTA parsing, pair generation, and result files; NumPy and Matplotlib are used only for visualization.

## 2. Problem and objectives

Given a collection of DNA sequences, the program must compare every unique pair and produce an alignment for each pair.

The project objectives are to:

1. Read DNA sequences from a FASTA file and validate their contents.
2. Implement global alignment using the Needleman–Wunsch algorithm.
3. Implement local alignment using the Smith–Waterman algorithm as an extension.
4. Run both methods on every unique pair in the supplied dataset.
5. Calculate alignment scores, identity percentages, and alignment lengths.
6. Save results in CSV and human-readable text formats.
7. Visualize and interpret the differences between global and local alignment.
8. Test the implementation, including alignment integrity and result generation.

## 3. Dataset

The input dataset is provided at:

`Data/crops_dna_sequence.fasta`

It contains **8 crop DNA sequences**, with lengths ranging from **66 to 156 bases**. The collection includes Teff_Kuncho, Teff_Magna, Finger_Millet/Dagussa, Sorghum, Barley, Enset, Coffee, and Teff_new_species.

For \(n\) sequences, the number of unique pairwise comparisons is:

$$
\frac{n(n-1)}{2}
$$

For this dataset:

$$
\frac{8(8-1)}{2}=28
$$

Therefore, each algorithm performs **28 pairwise alignments**, giving 56 alignments across both methods. This is pairwise alignment, not multiple-sequence alignment.

### FASTA input format

FASTA stores each sequence under a header beginning with `>`, followed by one or more lines of sequence data. For example:

```text
>Teff_Kuncho
GAAATGTACAAGAAGGAGTATGCATCAATGTTGTCGTGTGGAACAAAAGCCAATGGATAC
GACTTACCAGCCTTGATCGTTACAATGGGTTAACAATTCGCTCAAGAGTCATGAAAGTCA
```

The FASTA reader:
- accepts sequence lines before the next header and joins them into one sequence;
- converts bases to uppercase;
- accepts the DNA symbols `A`, `C`, `G`, `T`, and `N` (unknown/ambiguous base);
- rejects missing headers, duplicate sequence names, invalid characters, and empty sequences.

The supplied dataset contains only `A`, `C`, `G`, and `T`. Although the reader accepts `N`, the current scoring functions treat it as an ordinary character: `N` aligned with `N` receives the match score, while `N` aligned with another symbol receives the mismatch score. The implementation does not apply ambiguity-aware nucleotide scoring.

## 4. Dynamic programming approach

### Why dynamic programming?

A direct search through every possible alignment would be computationally expensive because many alternative gap placements can be considered. Dynamic programming avoids repeatedly solving the same smaller alignment problems.

It divides the problem into subproblems. Each matrix cell stores the best score for aligning prefixes of the two sequences up to that position. Once the matrix is complete, traceback follows the choices that produced the optimal score and reconstructs the aligned sequences.

### Alignment scoring

The two algorithms use the same default scoring scheme:

| Alignment event | Score |
|---|---:|
| Matching bases | +1 |
| Mismatching bases | -1 |
| Gap | -1 |

These are simple educational scoring values. They can be changed through the algorithm function parameters.

### 4.1 Needleman–Wunsch: global alignment

**Purpose:** Align the two complete sequences from beginning to end.

The algorithm creates a score matrix $F$ with dimensions $(m+1)\times(n+1)$, where $m$ and $n$ are the lengths of the input sequences.

**Step 1 — Initialize the matrix.** The first row and first column represent aligning bases against gaps. They are initialized using cumulative gap penalties:

$$
F(i,0)=i\times gap,\qquad F(0,j)=j\times gap
$$

**Step 2 — Fill the matrix.** For each cell, calculate three possible scores:

- Diagonal: align the current two bases (match or mismatch).
- Up: align a base from the first sequence with a gap.
- Left: align a gap with a base from the second sequence.

Choose the highest score:

$$
F(i,j)=\max\begin{cases}
F(i-1,j-1)+s(a_i,b_j)\\
F(i-1,j)+gap\\
F(i,j-1)+gap
\end{cases}
$$

Here, $s(a_i,b_j)$ is the match score when the bases are equal and the mismatch score otherwise.

**Step 3 — Traceback.** Start at the bottom-right cell and move diagonally, up, or left according to the score that produced the current cell. These moves determine whether to align two bases or insert a gap. Continue until both sequences have been consumed.

The bottom-right cell contains the optimal global alignment score.

### 4.2 Smith–Waterman: local alignment

**Purpose:** Find the highest-scoring region shared by two sequences, rather than forcing the entire sequences to align.

Smith–Waterman uses a similar score matrix, but initializes its first row and column to zero and includes zero as an option in every recurrence:

$$
H(i,j)=\max\begin{cases}
0\\
H(i-1,j-1)+s(a_i,b_j)\\
H(i-1,j)+gap\\
H(i,j-1)+gap
\end{cases}
$$

The zero option is important: it prevents a negative-scoring region from reducing the score of a promising local match.

**Traceback differs from global alignment:**

1. Find the highest-scoring cell anywhere in the matrix.
2. Start traceback from that cell.
3. Follow the scoring decisions in reverse.
4. Stop when a cell with score zero is reached.

The resulting alignment represents the best local region. Bases outside that region are not included.

### Global versus local: the key distinction

| Property | Needleman–Wunsch | Smith–Waterman |
|---|---|---|
| Alignment type | Global | Local |
| Main question | How well do the complete sequences align? | What is the best matching region? |
| Matrix initialization | Cumulative gap penalties | Zeros |
| Recurrence includes zero | No | Yes |
| Traceback begins | Bottom-right cell | Highest-scoring cell |
| Traceback ends | Both sequences are consumed | A zero-score cell is reached |
| Typical result | Full-length alignment | Best-scoring subsequences |

### Algorithm workflow

The following diagram summarizes the complete processing pipeline:

```mermaid
flowchart TD
    A["FASTA dataset"] --> B["Read and validate sequences"]
    B --> C["Generate all unique sequence pairs"]
    C --> D["Needleman–Wunsch<br/>Global alignment"]
    C --> E["Smith–Waterman<br/>Local alignment"]
    D --> F["Calculate scores, identity and lengths"]
    E --> F
    F --> G["Save CSV and alignment text files"]
    G --> H["Compare and visualize results"]
```

## 5. Implementation details

The implementation is organized into three main Python files.

### `src/sequence_alignment.py`

Contains the core sequence-processing and alignment functions:

| Function | Responsibility |
|---|---|
| `read_fasta(file_path)` | Reads and validates the FASTA dataset. |
| `needleman_wunsch(seq1, seq2, match, mismatch, gap)` | Calculates an optimal global alignment. |
| `pairwise_alignments(sequences)` | Runs Needleman–Wunsch on every unique pair. |
| `smith_waterman(seq1, seq2, match, mismatch, gap)` | Calculates the best local alignment. |
| `pairwise_local_alignments(sequences)` | Runs Smith–Waterman on every unique pair. |

Each alignment function returns a score and two aligned strings of equal length. A hyphen (`-`) represents a gap.

### `main.py`

This is the main execution script. It:

1. Loads the supplied FASTA dataset.
2. Runs both alignment algorithms.
3. Calculates and stores pairwise results.
4. Writes individual CSV summaries and detailed alignment text files.
5. Creates a combined CSV containing both algorithms' metrics.

### `visualize_results.py`

Reads `results/algorithm_comparison.csv` and creates the comparison figure. It does not perform sequence alignment; it visualizes the results already generated by `main.py`.

## 6. Understanding the output metrics

The project reports three main measurements.

**Alignment score** is the total score produced by the selected scoring scheme. Matches add points; mismatches and gaps subtract points. A higher score indicates a better result under that algorithm's objective and scoring parameters.

**Percentage identity** measures the proportion of alignment columns containing the same base in both sequences:

$$
Identity(\%)=
\frac{\text{number of matching base-to-base columns}}
{\text{total number of alignment columns}}
\times100
$$

The denominator includes gap columns. Columns containing a gap do not count as matches.

**Alignment length** is the number of columns in the returned alignment, including columns containing gaps.

> **Important:** Global and local scores optimize different objectives. Their raw scores should not be treated as directly comparable. Identity percentages also need their alignment lengths and context: a high local identity may describe only a short region, not the complete sequences.

## 7. Results and interpretation

The program processes the 8 supplied sequences and produces 28 global and 28 local pairwise alignments.


### Overall experimental summary

| Measure | Result |
|---|---:|
| DNA sequences processed | 8 |
| Unique sequence pairs | 28 |
| Needleman–Wunsch global alignments | 28 |
| Smith–Waterman local alignments | 28 |
| Total pairwise alignments | 56 |
| Average global identity | 65.67% |
| Average local identity | 78.27% |
| Unit tests passed | 18/18 |

The identity averages summarize the alignments produced by each method on this dataset. They describe different alignment objectives: global identity considers the complete pairwise alignment, while local identity describes only the selected high-scoring regions. The averages should therefore not be interpreted as evidence that one algorithm is universally more accurate or better.

### Example: Teff_Kuncho and Teff_Magna

| Metric | Needleman–Wunsch | Smith–Waterman |
|---|---:|---:|
| Alignment score | 144 | 144 |
| Identity | 98.00% | 98.65% |
| Alignment length | 150 | 148 |

Both methods identify a very similar pair. The small identity difference comes from their different alignment objectives and the resulting alignment columns.

### Example: Teff_Kuncho and Teff_new_species

| Metric | Needleman–Wunsch | Smith–Waterman |
|---|---:|---:|
| Alignment score | -18 | 52 |
| Identity | 44.00% | 100.00% |
| Alignment length | 150 | 52 |

The global method must account for the complete sequences, resulting in a lower identity. The local method identifies a 52-base region that matches exactly.

This is a useful example of why **100% local identity does not mean that two complete DNA sequences are identical**. It means only that the selected local region is identical under the chosen scoring scheme.

The combined measurements for all 28 pairs are available in `results/algorithm_comparison.csv`.

## 8. Visualization

The project includes a generated figure that summarizes the pairwise results.

![Global and local DNA sequence alignment comparison](results/alignment_comparison_visualization.png)

**Figure 1. Global and local alignment comparison across the supplied crop DNA sequences.**

The figure contains three panels:

1. **Needleman–Wunsch heatmap:** pairwise global identity percentages.
2. **Smith–Waterman heatmap:** pairwise local identity percentages.
3. **Identity scatter plot:** global identity on the horizontal axis and local identity on the vertical axis. Point color represents the local alignment length divided by the global alignment length.

The heatmaps use the same 0–100% identity scale. The scatter plot makes it easier to see where local alignment identifies a more similar region than the full-length global alignment.

The highlighted Teff pair illustrates a 100% local identity over 52 bases. It should be interpreted as an exact matching region, not as complete sequence identity.

To regenerate the figure, run:

```bash
python visualize_results.py
```

## 9. Project structure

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
│   ├── alignment_comparison_visualization.png
│   ├── execution-result.png
│   └── unit_test.png
├── main.py
├── visualize_results.py
├── requirements.txt
└── README.md
```

## 10. Installation and execution

### Requirements

- Python 3.9 or later.
- Matplotlib and NumPy for visualization.
- No third-party alignment library is required.

### Step 1 — Clone the repository

```bash
git clone https://github.com/Mebrie-Awoke/DNA-Sequence-Alignment.git
cd DNA-Sequence-Alignment
```

### Step 2 — Create and activate a virtual environment

Linux/macOS:

```bash
python3 -m venv .venv
source .venv/bin/activate
```

Windows PowerShell:

```powershell
py -m venv .venv
.venv\Scripts\Activate.ps1
```

### Step 3 — Install visualization dependencies

```bash
python -m pip install -r requirements.txt
```

The alignment algorithms themselves use Python's standard library. These dependencies are needed for the visualization script.

### Step 4 — Run the alignment program

```bash
python main.py
```

This reads the FASTA dataset, runs both algorithms, and generates the CSV and text result files in the `results/` directory.

### Step 5 — Generate the visualization

```bash
python visualize_results.py
```

This creates `results/alignment_comparison_visualization.png`.

### Step 6 — Run the tests

```bash
python -m unittest discover -s tests -v
```

The current test suite contains **18 unit tests** covering FASTA reading, global alignment, local alignment, custom scoring, alignment integrity, pairwise comparison counts, and result generation.

## 11. Generated files

| File | Description |
|---|---|
| `needleman_wunsch_summary.csv` | Global score and identity for each pair. |
| `needleman_wunsch_alignments.txt` | Full global aligned sequences, scores, and identities. |
| `smith_waterman_summary.csv` | Local score and identity for each pair. |
| `smith_waterman_alignments.txt` | Best local aligned regions, scores, and identities. |
| `algorithm_comparison.csv` | Side-by-side scores, identities, and alignment lengths for all pairs. |
| `alignment_comparison_visualization.png` | Heatmaps and scatter plot comparing the two methods. |

## 12. Complexity analysis

Let \(m\) and \(n\) be the lengths of the two input sequences. Both algorithms fill a matrix containing \((m+1)(n+1)\) cells. Each cell requires a constant number of score calculations.

| Algorithm | Time complexity | Space complexity |
|---|---|---|
| Needleman–Wunsch | \(O(mn)\) | \(O(mn)\) |
| Smith–Waterman | \(O(mn)\) | \(O(mn)\) |

The full score matrix is retained because traceback needs it to reconstruct the alignment. The implementation prioritizes clarity and correctness over memory optimization.

For \(k\) input sequences, there are \(k(k-1)/2\) unique pairs. The program runs each algorithm once per pair. The total work therefore depends on the lengths of all sequence pairs, not only on the number of sequences.

## 13. Scope and limitations

- The project performs pairwise alignment only; it does not perform multiple-sequence alignment.
- The default scoring scheme is a simple educational model, not a biologically calibrated scoring matrix.
- Ambiguous base `N` is accepted by the FASTA reader but is not given special ambiguity-aware treatment by the scoring functions. This does not affect the supplied dataset, which contains only `A`, `C`, `G`, and `T`.
- The implementation uses a linear gap penalty. It does not model separate gap-opening and gap-extension costs.
- Identity percentages depend on the scoring parameters and the alignment returned.
- A local alignment may cover only a small part of the input sequences.
- Alignment scores and identity percentages alone cannot establish evolutionary relationships, gene function, or biological significance.
- The full dynamic-programming matrix requires \(O(mn)\) memory for each pair.

## 14. References

1. Needleman, S. B., & Wunsch, C. D. (1970). A general method applicable to the search for similarities in the amino acid sequence of two proteins. *Journal of Molecular Biology, 48*(3), 443–453. https://doi.org/10.1016/0022-2836(70)90057-4
2. Smith, T. F., & Waterman, M. S. (1981). Identification of common molecular subsequences. *Journal of Molecular Biology, 147*(1), 195–197. https://doi.org/10.1016/0022-2836(81)90087-5
3. National Center for Biotechnology Information. *Biological Sequence Analysis: Pairwise Alignment and Dynamic Programming.* https://www.ncbi.nlm.nih.gov/books/NBK550342/
4. European Bioinformatics Institute. *Pairwise sequence alignment.* https://www.ebi.ac.uk/training/online/courses/guide-to-sequence-analysis-tools/sequence-alignment/pairwise-sequence-alignment/

## 15. Execution Evidence

The following screenshots provide evidence that the program runs successfully and that the automated tests pass.

### Successful execution

This screenshot shows the program loading the DNA dataset, running both alignment algorithms, and generating the result files.

![Successful project execution](results/execution-result.png)

### Unit test results

This screenshot shows the unit test suite completing successfully, with all 18 tests passing.

![Unit test results](results/unit_test.png)
