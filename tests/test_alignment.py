import csv
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from main import save_comparison, save_results

from src.sequence_alignment import (
    needleman_wunsch,
    pairwise_alignments,
    pairwise_local_alignments,
    read_fasta,
    smith_waterman,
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




class TestSmithWaterman(unittest.TestCase):
    def test_finds_matching_local_region(self):
        score, aligned1, aligned2 = smith_waterman("GGGATGCCTT", "CCATGCCAA")

        self.assertEqual(score, 5)
        self.assertEqual(aligned1, "ATGCC")
        self.assertEqual(aligned2, "ATGCC")

    def test_no_positive_match_returns_empty_alignment(self):
        score, aligned1, aligned2 = smith_waterman("AAAA", "TTTT")

        self.assertEqual(score, 0)
        self.assertEqual(aligned1, "")
        self.assertEqual(aligned2, "")

    def test_local_alignment_preserves_order_and_equal_lengths(self):
        score, aligned1, aligned2 = smith_waterman("GGATGCC", "TTATGCA")

        self.assertGreater(score, 0)
        self.assertEqual(len(aligned1), len(aligned2))
        self.assertIn(aligned1.replace("-", ""), "GGATGCC")
        self.assertIn(aligned2.replace("-", ""), "TTATGCA")

    def test_pairwise_local_comparison_count(self):
        sequences = {"A": "ATGC", "B": "ATCC", "C": "TTGC"}
        self.assertEqual(len(pairwise_local_alignments(sequences)), 3)

    def test_supplied_dataset_local_alignment_integrity(self):
        fasta_path = (
            Path(__file__).resolve().parents[1]
            / "Data"
            / "crops_dna_sequence.fasta"
        )
        sequences = read_fasta(fasta_path)

        for result in pairwise_local_alignments(sequences):
            aligned1 = result["aligned_1"]
            aligned2 = result["aligned_2"]
            self.assertEqual(len(aligned1), len(aligned2))
            self.assertIn(aligned1.replace("-", ""), sequences[result["sequence_1"]])
            self.assertIn(aligned2.replace("-", ""), sequences[result["sequence_2"]])


if __name__ == "__main__":
    unittest.main()

class TestResultGeneration(unittest.TestCase):
    def test_comparison_csv_contains_metrics_and_alignment_lengths(self):
        global_results = [{
            "sequence_1": "A", "sequence_2": "B", "score": 3,
            "identity_percent": 75.0, "aligned_1": "AT-G", "aligned_2": "ATCG",
        }]
        local_results = [{
            "sequence_1": "A", "sequence_2": "B", "score": 2,
            "identity_percent": 100.0, "aligned_1": "AT", "aligned_2": "AT",
        }]
        with tempfile.TemporaryDirectory() as directory:
            with patch("main.RESULTS_DIR", Path(directory)):
                output_path = save_comparison(global_results, local_results)
                with output_path.open(newline="", encoding="utf-8") as source:
                    rows = list(csv.DictReader(source))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["needleman_wunsch_alignment_length"], "4")
        self.assertEqual(rows[0]["smith_waterman_alignment_length"], "2")
        self.assertEqual(rows[0]["needleman_wunsch_score"], "3")
        self.assertEqual(rows[0]["smith_waterman_score"], "2")
        self.assertNotIn("score_difference_nw_minus_sw", rows[0])
        self.assertNotIn("identity_difference_nw_minus_sw", rows[0])

    def test_comparison_rejects_different_result_counts(self):
        with self.assertRaises(ValueError):
            save_comparison([{}], [])

    def test_comparison_rejects_mismatched_pair_order(self):
        global_results = [{
            "sequence_1": "A", "sequence_2": "B", "score": 1,
            "identity_percent": 50.0, "aligned_1": "A", "aligned_2": "B",
        }]
        local_results = [{
            "sequence_1": "B", "sequence_2": "A", "score": 1,
            "identity_percent": 50.0, "aligned_1": "B", "aligned_2": "A",
        }]
        with tempfile.TemporaryDirectory() as directory:
            with patch("main.RESULTS_DIR", Path(directory)):
                with self.assertRaises(ValueError):
                    save_comparison(global_results, local_results)

    def test_save_results_writes_summary_and_alignment(self):
        results = [{
            "sequence_1": "A", "sequence_2": "B", "score": 2,
            "identity_percent": 100.0, "aligned_1": "AT", "aligned_2": "AT",
        }]
        with tempfile.TemporaryDirectory() as directory:
            with patch("main.RESULTS_DIR", Path(directory)):
                summary_path, alignment_path = save_results(results, "test")
                with summary_path.open(newline="", encoding="utf-8") as source:
                    rows = list(csv.DictReader(source))
                alignment_text = alignment_path.read_text(encoding="utf-8")
        self.assertEqual(len(rows), 1)
        self.assertIn("A vs B", alignment_text)
        self.assertIn("AT", alignment_text)


if __name__ == "__main__":
    unittest.main()

