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
    # LNA-marked bases must stay one token even when input has spaces.
    def test_parser_keeps_lna_bases_as_single_tokens(self):
        self.assertEqual(
            parse_sequence(" ac+g t "),
            ["A", "C", "+G", "T"],
        )


class SbtModelTests(unittest.TestCase):
    # Protect the existing LNA-DNA example's perfect-duplex SBT result.
    def test_default_conditions_match_the_existing_calculator(self):
        result = calculate_sbt_tm(EXAMPLE_SEQUENCE, 0.25, 50, 0, 0)

        self.assertAlmostEqual(result["tm_c"], 50.9824524681, places=8)
        self.assertEqual(result["complement"], "AAATGAGCGTACGTT")
        self.assertEqual(result["length"], 15)
        self.assertEqual(len(parse_sequence(result["complement"])), 15)
        self.assertIsNone(result["estimated_idt_tm_c"])

    # Match the IDT-style qPCR buffer: 50 mM Na, 3 mM Mg, 0.8 mM dNTP.
    def test_qpcr_conditions_put_sbt_near_the_reported_idt_temperature(self):
        result = calculate_sbt_tm(EXAMPLE_SEQUENCE, 0.20, 50, 3, 0.8)

        self.assertAlmostEqual(result["tm_c"], 59.01, places=2)
        self.assertAlmostEqual(result["estimated_idt_tm_c"], 61.01, places=2)
        self.assertAlmostEqual(result["free_magnesium_mm"], 2.212, places=3)

    # Check that the observed SBT-to-IDT offset holds on the other two probes.
    def test_estimated_idt_tm_tracks_the_reported_calibration_probes(self):
        examples = (
            ("AGG TG+C +T+AG GAC", 59.5, 57.74),
            ("CCT GA+T +C+CA GTC", 57.9, 55.86),
        )
        for sequence, idt_tm, reported_sbt_tm in examples:
            with self.subTest(sequence=sequence):
                result = calculate_sbt_tm(sequence, 0.20, 50, 3, 0.8)
                self.assertAlmostEqual(result["tm_c"], reported_sbt_tm, places=2)
                self.assertLessEqual(
                    abs(result["estimated_idt_tm_c"] - idt_tm),
                    0.25,
                )

    # Do not present an LNA calibration as an IDT estimate for plain DNA.
    def test_estimated_idt_tm_is_unavailable_without_three_lna_bases(self):
        result = calculate_sbt_tm("AACGTACGCTCATTT", 0.20, 50, 3, 0.8)

        self.assertEqual(result["lna_count"], 0)
        self.assertIsNone(result["estimated_idt_tm_c"])

    # The extended LNA:LNA mode marks the generated complementary strand too.
    def test_lna_lna_mode_modifies_the_complementary_strand(self):
        result = calculate_sbt_tm(
            EXAMPLE_SEQUENCE, 0.20, 50, 3, 0.8, duplex_type="lna-lna"
        )

        self.assertEqual(result["complement"], "AAAT+G+A+GCGTACGTT")
        self.assertIsNone(result["estimated_idt_tm_c"])
        self.assertNotEqual(
            result["tm_c"],
            calculate_sbt_tm(EXAMPLE_SEQUENCE, 0.20, 50, 3, 0.8)["tm_c"],
        )

    # Salt corrections require at least one supported positive ion input.
    def test_zero_ionic_concentration_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "greater than zero"):
            calculate_sbt_tm(EXAMPLE_SEQUENCE, 0.25, 0, 0, 0)


class MismatchModelTests(unittest.TestCase):
    # Preserve the deltaTmFinder complement generation and fallback disclosure.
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

    # Invalid buffer values must be rejected before thermodynamic calculations.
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

    # Unequal strands remain calculable but must produce a visible warning.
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

    # Both single-model mismatch requests and duplex requests return JSON.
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

    # Invalid input is returned as an explicit bridge error.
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

    # One model's invalid input must not erase the other model's successful result.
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

    # The near-equal example temperatures are distinct results from distinct models.
    def test_browser_duplex_request_keeps_model_temperatures_separate(self):
        response = json.loads(
            calculate_browser_request(
                json.dumps(
                    {
                        "model": "duplex",
                        "sequence": EXAMPLE_SEQUENCE,
                        "perfect_complement": "",
                        "mismatch_complement": "AAATGCGCGTACGTT",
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

        self.assertAlmostEqual(response["sbt"]["tm_c"], 50.9824524681, places=8)
        self.assertAlmostEqual(
            response["mismatch"]["tm_mismatch_c"], 50.86516, places=4
        )
        self.assertEqual(response["sbt"]["duplex_type"], "lna-dna")
        self.assertEqual(response["sbt"]["oligo_concentration_um"], 0.25)
        self.assertEqual(response["mismatch"]["concentration_nm"], 200)


if __name__ == "__main__":
    unittest.main()
