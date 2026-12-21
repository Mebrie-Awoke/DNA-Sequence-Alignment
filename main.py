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
COMPARISON_FIELDS = [
    "sequence_1",
    "sequence_2",
    "needleman_wunsch_score",
    "smith_waterman_score",
    "needleman_wunsch_identity_percent",
    "smith_waterman_identity_percent",
    "needleman_wunsch_alignment_length",
    "smith_waterman_alignment_length",
    "score_difference_nw_minus_sw",
    "identity_difference_nw_minus_sw",
]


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


def save_comparison(global_results, local_results):
    """Save side-by-side metrics for each sequence pair."""
    if len(global_results) != len(local_results):
        raise ValueError("The algorithms returned different numbers of pairwise results.")

    comparison_rows = []
    for global_result, local_result in zip(global_results, local_results):
        pair_global = (global_result["sequence_1"], global_result["sequence_2"])
        pair_local = (local_result["sequence_1"], local_result["sequence_2"])
        if pair_global != pair_local:
            raise ValueError("The algorithms returned results in different pair orders.")

        global_score = global_result["score"]
        local_score = local_result["score"]
        global_identity = global_result["identity_percent"]
        local_identity = local_result["identity_percent"]

        comparison_rows.append({
            "sequence_1": pair_global[0],
            "sequence_2": pair_global[1],
            "needleman_wunsch_score": global_score,
            "smith_waterman_score": local_score,
            "needleman_wunsch_identity_percent": global_identity,
            "smith_waterman_identity_percent": local_identity,
            "needleman_wunsch_alignment_length": len(global_result["aligned_1"]),
            "smith_waterman_alignment_length": len(local_result["aligned_1"]),
            "score_difference_nw_minus_sw": global_score - local_score,
            "identity_difference_nw_minus_sw": round(
                global_identity - local_identity, 2
            ),
        })

    comparison_file = RESULTS_DIR / "algorithm_comparison.csv"
    with comparison_file.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=COMPARISON_FIELDS)
        writer.writeheader()
        writer.writerows(comparison_rows)

    return comparison_file


def main():
    sequences = read_fasta(FASTA_FILE)
    RESULTS_DIR.mkdir(exist_ok=True)

    global_results = pairwise_alignments(sequences)
    local_results = pairwise_local_alignments(sequences)

    global_files = save_results(
        global_results, "alignment", alignment_filename="pairwise_alignments.txt"
    )
    local_files = save_results(local_results, "smith_waterman")
    comparison_file = save_comparison(global_results, local_results)

    print(f"Sequences loaded: {len(sequences)}")
    print(f"Pairwise comparisons per algorithm: {len(global_results)}")
    print(f"Needleman-Wunsch summary: {global_files[0].relative_to(ROOT)}")
    print(f"Needleman-Wunsch alignments: {global_files[1].relative_to(ROOT)}")
    print(f"Smith-Waterman summary: {local_files[0].relative_to(ROOT)}")
    print(f"Smith-Waterman alignments: {local_files[1].relative_to(ROOT)}")
    print(f"Algorithm comparison: {comparison_file.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
