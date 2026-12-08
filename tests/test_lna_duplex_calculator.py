"""Focused tests for the LNA duplex thermodynamic models."""

import unittest

from lna_duplex_calculator import analyze_mismatch, calculate_sbt_tm, parse_sequence


EXAMPLE_SEQUENCE = "AACGTACG+C+T+CATTT"


class SequenceTests(unittest.TestCase):
    def test_parser_keeps_lna_bases_as_single_tokens(self):
        self.assertEqual(
            parse_sequence(" ac+g t "),
            ["A", "C", "+G", "T"],
        )


class SbtModelTests(unittest.TestCase):
    def test_default_conditions_match_the_existing_calculator(self):
        result = calculate_sbt_tm(EXAMPLE_SEQUENCE, 0.25, 50, 0, 0)

        self.assertAlmostEqual(result["tm_c"], 50.9824524681, places=8)
        self.assertEqual(result["complement"], "AAATGAGCGTACGTT")

    def test_lna_lna_mode_modifies_the_complementary_strand(self):
        result = calculate_sbt_tm(
            EXAMPLE_SEQUENCE, 0.25, 50, 0, 0, duplex_type="lna-lna"
        )

        self.assertEqual(result["complement"], "AAAT+G+A+GCGTACGTT")
        self.assertNotEqual(
            result["tm_c"],
            calculate_sbt_tm(EXAMPLE_SEQUENCE, 0.25, 50, 0, 0)["tm_c"],
        )

    def test_zero_ionic_concentration_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "greater than zero"):
            calculate_sbt_tm(EXAMPLE_SEQUENCE, 0.25, 0, 0, 0)


class MismatchModelTests(unittest.TestCase):
    def test_generates_perfect_complement_and_reports_fallback_stacks(self):
        result = analyze_mismatch(
            EXAMPLE_SEQUENCE,
            "",
            "AAATGCGCGTACGTT",
            200,
            50,
            3,
            0.8,
        )

        self.assertEqual(result["perfect_complement"], "AAATGAGCGTACGTT")
        self.assertAlmostEqual(result["delta_tm_c"], 11.9393175265, places=8)
        self.assertEqual(
            result["fallback_stacks"],
            ["+C+T/GC", "+T+C/CG"],
        )

    def test_negative_concentrations_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "cannot be negative"):
            analyze_mismatch(
                EXAMPLE_SEQUENCE,
                "",
                "AAATGCGCGTACGTT",
                200,
                50,
                -1,
                0.8,
            )


if __name__ == "__main__":
    unittest.main()
