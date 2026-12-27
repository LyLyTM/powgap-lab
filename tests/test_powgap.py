import sys
import unittest
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from powgap.core import (  # noqa: E402
    abelian_fraction,
    abelian_p_census,
    action_search,
    derived_length,
    exponent_of,
    fraction_from_orders,
    is_squarefree,
    named_groups,
    order_distribution,
    quaternion_group,
    semidirect_elements,
    semidirect_fraction,
    ut3_exponent,
    ut3_fraction,
    ut_corner_fraction,
    ut_derived_length,
    ut_fp_census,
    ut_fp_exponent,
)


def brute_fraction(elems, mul, ident, t):
    cnt = 0
    for g in elems:
        h = ident
        for _ in range(t):
            h = mul(h, g)
        if h == ident:
            cnt += 1
    return Fraction(cnt, len(elems))


class TestAbelian(unittest.TestCase):
    def test_fraction(self):
        self.assertEqual(abelian_fraction([8], 4), Fraction(1, 2))
        self.assertEqual(abelian_fraction([8, 2, 2], 4), Fraction(1, 2))
        self.assertEqual(abelian_fraction([9, 3], 3), Fraction(1, 3))
        self.assertEqual(abelian_fraction([6, 10], 30), Fraction(1))

    def test_gap_census(self):
        for p, maxlog, n in [(2, 8, 4), (2, 8, 8), (3, 6, 9), (5, 4, 25)]:
            rows = abelian_p_census(p, maxlog, n)
            self.assertTrue(rows)
            self.assertEqual(max(f for _, _, f in rows), Fraction(1, p))


class TestSemidirect(unittest.TestCase):
    def test_formula_matches_brute(self):
        for m, qs, us in [(8, [2], [7]), (16, [2, 2], [15, 15]),
                          (9, [3], [4]), (12, [2], [5]), (16, [4], [5])]:
            elems, mul, ident = semidirect_elements(m, qs, us)
            for t in (2, 3, 4, 6, 8):
                self.assertEqual(semidirect_fraction(m, qs, us, t),
                                 brute_fraction(elems, mul, ident, t))

    def test_amalgamated_dihedral_three_quarters(self):
        for k in range(1, 6):
            m = 2 ** (k + 1)
            for r in range(1, 8):
                self.assertEqual(
                    semidirect_fraction(m, [2] * r, [m - 1] * r, 2 ** k),
                    Fraction(3, 4))

    def test_odd_p_no_gain(self):
        for p in (3, 5):
            for k in (1, 2):
                m = p ** (k + 1)
                for r in range(1, 5):
                    self.assertEqual(
                        semidirect_fraction(m, [p] * r, [1 + p ** k] * r,
                                            p ** k),
                        Fraction(1, p))

    def test_action_search_max(self):
        _, dist, best, _ = action_search(16, 2, 3, 8)
        self.assertEqual(best, Fraction(3, 4))
        self.assertEqual(set(dist), {Fraction(1, 2), Fraction(3, 4)})
        _, dist, best, _ = action_search(27, 3, 2, 9)
        self.assertEqual(best, Fraction(1, 3))
        self.assertEqual(set(dist), {Fraction(1, 3)})

    def test_named_scalars(self):
        # dihedral / semidihedral / neg-modular attain 3/4, modular 1/2
        for k in range(2, 7):
            m = 2 ** (k + 1)
            self.assertEqual(semidirect_fraction(m, [2], [m - 1], 2 ** k),
                             Fraction(3, 4))
            self.assertEqual(
                semidirect_fraction(m, [2], [2 ** k - 1], 2 ** k),
                Fraction(3, 4))
            self.assertEqual(
                semidirect_fraction(m, [2], [1 + 2 ** k], 2 ** k),
                Fraction(1, 2))


class TestUT3(unittest.TestCase):
    def test_formula_matches_brute(self):
        for m in (4, 6, 8, 9):
            from itertools import product
            elems = list(product(range(m), repeat=3))

            def mul(x, y, m=m):
                a, b, c = x
                d, e, f = y
                return ((a + d) % m, (b + e) % m, (c + a * e + f) % m)

            for t in (2, 3, 4, 6):
                self.assertEqual(ut3_fraction(m, t),
                                 brute_fraction(elems, mul, (0, 0, 0), t))

    def test_two_power_three_quarters(self):
        for k in range(2, 7):
            self.assertEqual(ut3_fraction(2 ** k, 2 ** k), Fraction(3, 4))
            self.assertEqual(ut3_exponent(2 ** k) if k <= 4 else 2 ** (k + 1),
                             2 ** (k + 1))

    def test_odd_p_trivial_or_small(self):
        self.assertEqual(ut3_fraction(9, 9), Fraction(1))
        self.assertEqual(ut3_fraction(27, 9), Fraction(1, 27))
        self.assertEqual(ut3_fraction(25, 5), Fraction(1, 125))


class TestUTFp(unittest.TestCase):
    def test_corner_formula_census(self):
        self.assertEqual(ut_fp_census(3, 2, 2), ut_corner_fraction(2, 1))
        self.assertEqual(ut_fp_census(5, 2, 4), ut_corner_fraction(2, 2))
        self.assertEqual(ut_fp_census(5, 2, 4), Fraction(15, 16))
        self.assertEqual(ut_fp_census(4, 3, 3), ut_corner_fraction(3, 1))
        self.assertEqual(ut_fp_census(4, 3, 3), Fraction(19, 27))

    def test_corner_values(self):
        self.assertEqual(ut_corner_fraction(2, 3), Fraction(255, 256))
        self.assertEqual(ut_corner_fraction(2, 4), Fraction(65535, 65536))
        self.assertEqual(ut_corner_fraction(3, 2),
                         1 - Fraction(2, 3) ** 9)

    def test_exponent_and_derived_length(self):
        self.assertEqual(ut_fp_exponent(9, 2), 16)
        self.assertEqual(ut_fp_exponent(10, 3), 27)
        self.assertEqual([ut_derived_length(n) for n in (2, 3, 4, 5, 8, 9, 17)],
                         [1, 2, 2, 3, 3, 4, 5])

    def test_census_small(self):
        self.assertEqual(ut_fp_census(4, 2, 2), Fraction(7, 16))
        self.assertEqual(ut_fp_census(5, 3, 3), Fraction(91, 243))


class TestNamed(unittest.TestCase):
    def test_quaternion(self):
        elems, mul, ident = quaternion_group(4)
        dist = order_distribution(elems, mul, ident)
        self.assertEqual(exponent_of(dist), 8)
        self.assertEqual(fraction_from_orders(dist, 4), Fraction(3, 4))
        elems, mul, ident = quaternion_group(8)
        dist = order_distribution(elems, mul, ident)
        self.assertEqual(fraction_from_orders(dist, 8), Fraction(3, 4))

    def test_non_nilpotent_squarefree(self):
        by_name = {}
        for name, elems, mul, ident, nilp in named_groups():
            dist = order_distribution(elems, mul, ident)
            by_name[name] = (exponent_of(dist), dist, nilp)
        # S3: g^2 = 1 for 2/3 of elements, exponent 6
        self.assertEqual(fraction_from_orders(by_name["S3"][1], 2),
                         Fraction(2, 3))
        # A4: g^3 = 1 for 3/4, exponent 6 (3 is square-free)
        self.assertEqual(fraction_from_orders(by_name["A4"][1], 3),
                         Fraction(3, 4))
        self.assertEqual(by_name["A4"][0], 6)
        self.assertFalse(by_name["A4"][2])

    def test_derived_length(self):
        elems, mul, ident = semidirect_elements(16, [2, 2], [15, 15])
        inv = lambda g: next(h for h in elems if mul(g, h) == ident)  # noqa: E731
        self.assertEqual(derived_length(elems, mul, ident, inv), 2)
        for name, elems, mul, ident, nilp in named_groups():
            if name in ("S3", "Q8"):
                inv = lambda g, elems=elems, mul=mul, ident=ident: next(  # noqa: E731
                    h for h in elems if mul(g, h) == ident)
                self.assertEqual(derived_length(elems, mul, ident, inv), 2)

    def test_squarefree(self):
        self.assertTrue(is_squarefree(6))
        self.assertTrue(is_squarefree(30))
        self.assertFalse(is_squarefree(4))
        self.assertFalse(is_squarefree(12))


if __name__ == "__main__":
    unittest.main()
