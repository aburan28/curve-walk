import json
import unittest
from pathlib import Path
from walk import (
    ORIG_A,
    ORIG_B,
    ORIG_C,
    S0,
    audit_family_results,
    decompose_poly,
    evaluate_requirements,
    number,
    phi9_remainder,
    sqrt_mod_p,
    walk,
    walk_requirements,
)


class ProjectionTests(unittest.TestCase):
    def test_k1_round_trip(self):
        data = json.loads(Path(__file__).with_name("k1.json").read_text())
        for name, curve in data["curves"].items():
            with self.subTest(curve=name):
                params = {k: number(v) for k, v in curve.items()}
                S = number(data["S"])
                half = walk(**params, S=S, limit=1)
                self.assertEqual(half["step"], -1)
                self.assertEqual(number(half["x"]), S % params["p"])
                start = dict(params, gx=number(half["x"]), gy=number(half["y"]))
                doubled = walk(**start, S=params["gx"], direction="mul", limit=1)
                self.assertEqual(doubled["step"], 1)
                self.assertEqual(number(doubled["y"]), params["gy"])

    def test_small_curve(self):
        params = dict(p=17, a=2, b=2, gx=5, gy=1, n=19)
        self.assertEqual(walk(**params, S=22)["step"], 0)
        self.assertEqual(walk(**params, S=3, direction="mul")["step"], 2)
        self.assertEqual(walk(**params, S=3, limit=1)["status"], "limit reached")
        self.assertEqual(walk(**params, S=1)["status"], "no point at target x")
        with self.assertRaises(ValueError):
            walk(**params, S=3, factor=19)

    def test_k1_polynomial_and_family_audit(self):
        data = json.loads(Path(__file__).with_name("k1.json").read_text())
        S = number(data["S"])
        results = {}
        primes = {}
        expected_phi9 = {
            "secp160k1": "0x21",
            "secp192k1": "0x1b",
            "secp224k1": "0x0",
            "secp256k1": "0x0",
        }
        for name, curve in data["curves"].items():
            params = {k: number(v) for k, v in curve.items()}
            primes[name] = params["p"]
            res = walk_requirements(
                **params,
                direction="div",
                step_mode="divisor",
                criterion="shared_b",
                limit=4,
            )
            results[name] = res
            self.assertEqual(res["status"], "satisfied")
            self.assertEqual(res["step"], -1)
            self.assertEqual(res["divisor"], 2)
            self.assertTrue(res["curve_valid"])
            self.assertTrue(res["group_valid"])
            self.assertTrue(res["exact_division_match"])
            self.assertEqual(res["phi9_remainder"], expected_phi9[name])
            self.assertTrue(res["polynomial"]["matches_shared_b"])

        audit = audit_family_results(results, primes)
        self.assertTrue(audit["shared_152bit_B_across_family"])
        self.assertTrue(audit["common_construction_evidence"])
        self.assertFalse(audit["crt_distinction"]["pure_crt_preserves_orig_b"])
        self.assertTrue(audit["crt_distinction"]["pinned_16e42_preserves_s0_low168"])
        self.assertEqual(number(audit["crt_distinction"]["pinned_16e42_crt_S"]), S)

    def test_s_new_preserves_k1_and_lifts_on_all_r1(self):
        k1_data = json.loads(Path(__file__).with_name("k1.json").read_text())
        r1_data = json.loads(Path(__file__).with_name("r1.json").read_text())
        S_old = number(k1_data["S"])
        S_new = number(r1_data["S_new"])

        m_k1 = 1
        for curve in k1_data["curves"].values():
            p = number(curve["p"])
            m_k1 *= p
            self.assertEqual(S_new % p, S_old % p)
        self.assertEqual(S_new - S_old, 2 * m_k1)

        # S_new breaks the fixed P(16) low-168-bit layout of S0 while lifting on all 6 r1 curves
        poly_new = decompose_poly(S_new)
        self.assertEqual(poly_new["A"], 0x857)
        self.assertEqual(poly_new["C"], 0x1)
        for name, curve in r1_data["curves"].items():
            with self.subTest(curve=name):
                p = number(curve["p"])
                a = number(curve["a"])
                b = number(curve["b"])
                x = S_new % p
                self.assertIsNotNone(sqrt_mod_p(pow(x, 3, p) + a * x + b, p))

    def test_r1_division_requirements_and_claim_separation(self):
        data = json.loads(Path(__file__).with_name("r1.json").read_text())
        S_old = number(data["S"])
        curves = {
            name: {k: number(v) for k, v in c.items()}
            for name, c in data["curves"].items()
        }

        # secp160r1 cannot fit 12-bit A = 0x3b7 in canonical [0, p)
        r160 = walk_requirements(**curves["secp160r1"], criterion="framing", limit=100)
        self.assertEqual(r160["status"], "impossible on field width")

        # secp224r1: S_old % p is a quadratic non-residue
        r224_from_s = walk_requirements(
            **curves["secp224r1"], S=S_old, start="S", criterion="framing", limit=10
        )
        self.assertEqual(r224_from_s["status"], "observed S is not a valid curve point")
        self.assertFalse(r224_from_s["claims"]["valid_point"])

        # Sequential integer division G -> G/2 -> G/3 ... on secp224r1 hits (A=0x3b7, C=0x3) at G/42453
        r224_seq = walk_requirements(
            **curves["secp224r1"],
            direction="div",
            step_mode="divisor",
            criterion="framing",
            limit=43000,
        )
        self.assertEqual(r224_seq["status"], "satisfied")
        self.assertEqual(r224_seq["divisor"], 42453)
        self.assertEqual(r224_seq["step"], -42452)
        self.assertTrue(r224_seq["claims"]["valid_point"])
        self.assertTrue(r224_seq["claims"]["valid_division_point"])
        self.assertTrue(r224_seq["claims"]["valid_framing_layout"])
        self.assertFalse(r224_seq["claims"]["valid_original_polynomial"])

        # Power-of-two division on secp256r1 (P-256) hits framing at step -9851 (G / 2^9851)
        p256_hit = walk_requirements(
            **curves["secp256r1"],
            direction="div",
            step_mode="power",
            criterion="framing",
            limit=10000,
        )
        self.assertEqual(p256_hit["status"], "satisfied")
        self.assertEqual(p256_hit["step"], -9851)
        poly = decompose_poly(number(p256_hit["x"]))
        self.assertEqual(poly["A"], ORIG_A)
        self.assertEqual(poly["C"], ORIG_C)
        self.assertNotEqual(poly["B"], ORIG_B)
        self.assertEqual(phi9_remainder(S0), 0)

        # Wrong y-sign must fail exact division check [n]H == G
        H_neg = (number(p256_hit["x"]), (-number(p256_hit["y"])) % curves["secp256r1"]["p"])
        neg_eval = evaluate_requirements(
            **curves["secp256r1"],
            H=H_neg,
            divisor=pow(2, 9851, curves["secp256r1"]["n"]),
        )
        self.assertTrue(neg_eval["claims"]["valid_point"])
        self.assertFalse(neg_eval["claims"]["valid_division_point"])


if __name__ == "__main__":
    unittest.main()
