"""Run pairwise global alignment for the supplied crop DNA sequences."""

import csv
from pathlib import Path

from src.sequence_alignment import pairwise_alignments, read_fasta


ROOT = Path(__file__).resolve().parent
FASTA_FILE = ROOT / "Data" / "crops_dna_sequence.fasta"
RESULTS_DIR = ROOT / "results"


def main():
    sequences = read_fasta(FASTA_FILE)
    results = pairwise_alignments(sequences)
    RESULTS_DIR.mkdir(exist_ok=True)

    summary_file = RESULTS_DIR / "alignment_summary.csv"
    with summary_file.open("w", newline="", encoding="utf-8") as output:
        fields = ["sequence_1", "sequence_2", "score", "identity_percent"]
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        writer.writerows({key: result[key] for key in fields} for result in results)

    alignment_file = RESULTS_DIR / "pairwise_alignments.txt"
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

    print(f"Sequences loaded: {len(sequences)}")
    print("Sequence lengths:")
    for name, sequence in sequences.items():
        print(f"  {name}: {len(sequence)} bases")

    print(f"Pairwise comparisons: {len(results)}")
    print(f"Summary saved to: {summary_file.relative_to(ROOT)}")
    print(f"Alignments saved to: {alignment_file.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
