"""Focused tests for the LNA duplex thermodynamic models."""

import json
import unittest

from lna_duplex_calculator import (
    analyze_mismatch,
    calculate_browser_request,
    calculate_sbt_tm,
    parse_sequence,
)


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

    def test_short_complement_returns_a_length_warning(self):
        result = analyze_mismatch(
            EXAMPLE_SEQUENCE,
            "",
            "AAATG",
            200,
            50,
            3,
            0.8,
        )

        self.assertIn(
            "Mismatch complement length differs from the oligonucleotide length.",
            result["warnings"],
        )
        self.assertTrue(result["fallback_stacks"])

    def test_browser_request_returns_json_for_each_calculator(self):
        mismatch_request = {
            "model": "mismatch",
            "sequence": EXAMPLE_SEQUENCE,
            "perfect_complement": "",
            "mismatch_complement": "AAATGCGCGTACGTT",
            "concentration_nm": "200",
            "sodium_mm": "50",
            "magnesium_mm": "3",
            "dntp_mm": "0.8",
        }
        mismatch_response = json.loads(
            calculate_browser_request(json.dumps(mismatch_request))
        )
        self.assertAlmostEqual(
            mismatch_response["mismatch"]["delta_tm_c"],
            11.9393175265,
            places=8,
        )

        duplex_request = {
            **mismatch_request,
            "model": "duplex",
            "sbt_concentration_um": "0.25",
            "duplex_type": "lna-lna",
        }
        duplex_response = json.loads(
            calculate_browser_request(json.dumps(duplex_request))
        )
        self.assertGreater(
            duplex_response["sbt"]["hyperstabilization_kcal"],
            0,
        )
        self.assertIn("mismatch", duplex_response)

    def test_browser_request_returns_validation_errors_explicitly(self):
        response = json.loads(
            calculate_browser_request(
                json.dumps(
                    {
                        "model": "mismatch",
                        "sequence": "ACGZ",
                        "mismatch_complement": "TGC",
                        "concentration_nm": "200",
                        "sodium_mm": "50",
                        "magnesium_mm": "3",
                        "dntp_mm": "0.8",
                    }
                )
            )
        )

        self.assertEqual(response, {"error": "Invalid sequence character: Z"})

    def test_browser_duplex_request_keeps_results_when_one_model_fails(self):
        response = json.loads(
            calculate_browser_request(
                json.dumps(
                    {
                        "model": "duplex",
                        "sequence": EXAMPLE_SEQUENCE,
                        "perfect_complement": "",
                        "mismatch_complement": "",
                        "concentration_nm": "200",
                        "sodium_mm": "50",
                        "magnesium_mm": "0",
                        "dntp_mm": "0",
                        "sbt_concentration_um": "0.25",
                        "duplex_type": "lna-dna",
                    }
                )
            )
        )

        self.assertIn("sbt", response)
        self.assertEqual(
            response["mismatch_error"],
            "Enter a mismatch complement sequence.",
        )


if __name__ == "__main__":
    unittest.main()
