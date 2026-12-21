import unittest
from pathlib import Path

from src.sequence_alignment import (
    needleman_wunsch,
    pairwise_alignments,
    read_fasta,
)


class TestNeedlemanWunsch(unittest.TestCase):
    def test_identical_sequences(self):
        score, aligned1, aligned2 = needleman_wunsch("ATGC", "ATGC")

        self.assertEqual(score, 4)
        self.assertEqual(aligned1, "ATGC")
        self.assertEqual(aligned2, "ATGC")

    def test_single_mismatch(self):
        score, aligned1, aligned2 = needleman_wunsch("ATGC", "ATCC")

        self.assertEqual(score, 2)
        self.assertEqual(len(aligned1), len(aligned2))

    def test_gap_handling(self):
        score, aligned1, aligned2 = needleman_wunsch("ATGC", "ATGGC")

        self.assertEqual(score, 3)
        self.assertEqual(len(aligned1), len(aligned2))
        self.assertIn("-", aligned1 + aligned2)

    def test_empty_sequence(self):
        score, aligned1, aligned2 = needleman_wunsch("", "ATG")

        self.assertEqual(score, -3)
        self.assertEqual(aligned1, "---")
        self.assertEqual(aligned2, "ATG")

    def test_custom_scoring(self):
        score, _, _ = needleman_wunsch(
            "AT", "AG", match=2, mismatch=-2, gap=-1
        )

        self.assertEqual(score, 0)


class TestPairwiseAlignments(unittest.TestCase):
    def test_number_of_comparisons(self):
        sequences = {
            "A": "ATGC",
            "B": "ATCC",
            "C": "ATGG",
        }

        results = pairwise_alignments(sequences)

        self.assertEqual(len(results), 3)

    def test_identical_sequence_identity(self):
        sequences = {
            "A": "ATGC",
            "B": "ATGC",
        }

        results = pairwise_alignments(sequences)

        self.assertEqual(len(results), 1)
        self.assertEqual(results[0]["identity_percent"], 100.0)

    def test_alignment_integrity_for_supplied_dataset(self):
        fasta_path = (
            Path(__file__).resolve().parents[1]
            / "Data"
            / "crops_dna_sequence.fasta"
        )

        sequences = read_fasta(fasta_path)
        results = pairwise_alignments(sequences)

        for result in results:
            aligned1 = result["aligned_1"]
            aligned2 = result["aligned_2"]

            self.assertEqual(len(aligned1), len(aligned2))

            self.assertEqual(
                aligned1.replace("-", ""),
                sequences[result["sequence_1"]],
            )
            self.assertEqual(
                aligned2.replace("-", ""),
                sequences[result["sequence_2"]],
            )

            calculated_score = sum(
                -1 if "-" in (a, b)
                else 1 if a == b
                else -1
                for a, b in zip(aligned1, aligned2)
            )

            self.assertEqual(calculated_score, result["score"])

class TestFastaReader(unittest.TestCase):
    def test_read_supplied_dataset(self):
        fasta_path = (
            Path(__file__).resolve().parents[1]
            / "Data"
            / "crops_dna_sequence.fasta"
        )

        sequences = read_fasta(fasta_path)

        self.assertEqual(len(sequences), 8)
        self.assertIn("Teff_Kuncho", sequences)
        self.assertIn("Teff_Magna", sequences)


if __name__ == "__main__":
    unittest.main()
