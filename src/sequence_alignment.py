"""FASTA parsing and global DNA alignment using Needleman-Wunsch."""

from itertools import combinations


VALID_BASES = set("ACGTN")


def read_fasta(file_path):
    """Read a FASTA file and return {sequence_name: DNA_sequence}."""
    sequences = {}
    name = None
    parts = []

    with open(file_path, "r", encoding="utf-8") as fasta:
        for line_number, line in enumerate(fasta, start=1):
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if name is not None:
                    sequences[name] = "".join(parts)

                name = line[1:].strip().split()[0] if line[1:].strip() else ""
                if not name:
                    raise ValueError(f"Missing FASTA header at line {line_number}.")
                if name in sequences:
                    raise ValueError(f"Duplicate sequence name: {name}")
                parts = []
            else:
                if name is None:
                    raise ValueError("FASTA sequence data found before the first header.")
                sequence_part = line.upper()
                invalid = set(sequence_part) - VALID_BASES
                if invalid:
                    raise ValueError(
                        f"Invalid DNA character(s) {sorted(invalid)} at line {line_number}."
                    )
                parts.append(sequence_part)

    if name is not None:
        sequences[name] = "".join(parts)

    if not sequences:
        raise ValueError("No DNA sequences were found in the FASTA file.")

    empty = [name for name, sequence in sequences.items() if not sequence]
    if empty:
        raise ValueError(f"Empty DNA sequence(s): {', '.join(empty)}")

    return sequences


def needleman_wunsch(seq1, seq2, match=1, mismatch=-1, gap=-1):
    """Return the optimal global alignment score and aligned sequences."""
    rows, cols = len(seq1) + 1, len(seq2) + 1
    scores = [[0] * cols for _ in range(rows)]

    for i in range(1, rows):
        scores[i][0] = i * gap
    for j in range(1, cols):
        scores[0][j] = j * gap

    for i in range(1, rows):
        for j in range(1, cols):
            substitution = match if seq1[i - 1] == seq2[j - 1] else mismatch
            scores[i][j] = max(
                scores[i - 1][j - 1] + substitution,
                scores[i - 1][j] + gap,
                scores[i][j - 1] + gap,
            )

    aligned1, aligned2 = [], []
    i, j = len(seq1), len(seq2)

    while i > 0 or j > 0:
        substitution = (
            match if i > 0 and j > 0 and seq1[i - 1] == seq2[j - 1]
            else mismatch
        )

        if (
            i > 0 and j > 0
            and scores[i][j] == scores[i - 1][j - 1] + substitution
        ):
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and scores[i][j] == scores[i - 1][j] + gap:
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        else:
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

    return scores[-1][-1], "".join(reversed(aligned1)), "".join(reversed(aligned2))


def pairwise_alignments(sequences, match=1, mismatch=-1, gap=-1):
    """Align every unique pair and return a list of result dictionaries."""
    results = []

    for (name1, seq1), (name2, seq2) in combinations(sequences.items(), 2):
        score, aligned1, aligned2 = needleman_wunsch(
            seq1, seq2, match=match, mismatch=mismatch, gap=gap
        )
        matches = sum(
            a == b for a, b in zip(aligned1, aligned2) if a != "-" and b != "-"
        )
        identity = 100 * matches / len(aligned1) if aligned1 else 0.0

        results.append({
            "sequence_1": name1,
            "sequence_2": name2,
            "score": score,
            "identity_percent": round(identity, 2),
            "aligned_1": aligned1,
            "aligned_2": aligned2,
        })

    return results



def smith_waterman(seq1, seq2, match=1, mismatch=-1, gap=-1):
    """Return the best local alignment score and aligned sequence regions."""
    rows, cols = len(seq1) + 1, len(seq2) + 1
    scores = [[0] * cols for _ in range(rows)]
    best_score = 0
    best_position = (0, 0)

    for i in range(1, rows):
        for j in range(1, cols):
            substitution = match if seq1[i - 1] == seq2[j - 1] else mismatch
            scores[i][j] = max(
                0,
                scores[i - 1][j - 1] + substitution,
                scores[i - 1][j] + gap,
                scores[i][j - 1] + gap,
            )
            if scores[i][j] > best_score:
                best_score = scores[i][j]
                best_position = (i, j)

    aligned1, aligned2 = [], []
    i, j = best_position

    while i > 0 and j > 0 and scores[i][j] > 0:
        substitution = match if seq1[i - 1] == seq2[j - 1] else mismatch

        if scores[i][j] == scores[i - 1][j - 1] + substitution:
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif scores[i][j] == scores[i - 1][j] + gap:
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        else:
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

    return best_score, "".join(reversed(aligned1)), "".join(reversed(aligned2))


def pairwise_local_alignments(sequences, match=1, mismatch=-1, gap=-1):
    """Run Smith-Waterman on every unique sequence pair."""
    results = []

    for (name1, seq1), (name2, seq2) in combinations(sequences.items(), 2):
        score, aligned1, aligned2 = smith_waterman(
            seq1, seq2, match=match, mismatch=mismatch, gap=gap
        )
        matches = sum(
            a == b for a, b in zip(aligned1, aligned2) if a != "-" and b != "-"
        )
        identity = 100 * matches / len(aligned1) if aligned1 else 0.0

        results.append({
            "sequence_1": name1,
            "sequence_2": name2,
            "score": score,
            "identity_percent": round(identity, 2),
            "aligned_1": aligned1,
            "aligned_2": aligned2,
        })

    return results
