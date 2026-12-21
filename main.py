"""Run global and local pairwise alignment for the supplied crop DNA sequences."""

import csv
from pathlib import Path

from src.sequence_alignment import (
    pairwise_alignments,
    pairwise_local_alignments,
    read_fasta,
)


ROOT = Path(__file__).resolve().parent
FASTA_FILE = ROOT / "Data" / "crops_dna_sequence.fasta"
RESULTS_DIR = ROOT / "results"
SUMMARY_FIELDS = ["sequence_1", "sequence_2", "score", "identity_percent"]


def save_results(results, prefix, alignment_filename=None):
    """Save a CSV summary and readable detailed alignments."""
    summary_file = RESULTS_DIR / f"{prefix}_summary.csv"
    with summary_file.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=SUMMARY_FIELDS)
        writer.writeheader()
        writer.writerows(
            {key: result[key] for key in SUMMARY_FIELDS} for result in results
        )

    filename = alignment_filename or f"{prefix}_alignments.txt"
    alignment_file = RESULTS_DIR / filename

    with alignment_file.open("w", encoding="utf-8") as output:
        for result in results:
            output.write(
                f"{result['sequence_1']} vs {result['sequence_2']}\n"
                f"Score: {result['score']} | "
                f"Identity: {result['identity_percent']}%\n"
                f"{result['aligned_1']}\n"
                f"{result['aligned_2']}\n"
                f"{'-' * 60}\n"
            )

    return summary_file, alignment_file


def main():
    sequences = read_fasta(FASTA_FILE)
    RESULTS_DIR.mkdir(exist_ok=True)

    global_results = pairwise_alignments(sequences)
    local_results = pairwise_local_alignments(sequences)

    global_files = save_results(
        global_results, "alignment", "pairwise_alignments.txt"
    )
    local_files = save_results(local_results, "smith_waterman")

    print(f"Sequences loaded: {len(sequences)}")
    print(f"Pairwise comparisons per algorithm: {len(global_results)}")
    print(f"Needleman-Wunsch summary: {global_files[0].relative_to(ROOT)}")
    print(f"Needleman-Wunsch alignments: {global_files[1].relative_to(ROOT)}")
    print(f"Smith-Waterman summary: {local_files[0].relative_to(ROOT)}")
    print(f"Smith-Waterman alignments: {local_files[1].relative_to(ROOT)}")


if __name__ == "__main__":
    main()
