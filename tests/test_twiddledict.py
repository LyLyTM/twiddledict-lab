import unittest
from fractions import Fraction

from twiddledict.core import (
    all_stage_union_size,
    centered_shift,
    column_dictionary_sizes,
    covers_short_roots,
    decomposition_identity_holds,
    dictionary,
    dictionary_size,
    geometric_dictionary_size,
    geometric_is_index_lift,
    inverse_union_size,
    min_over_shifts,
    multiplicity_stats,
    order_mod,
    row_lower_bound,
    short_stage_roots,
    split_table,
)


class TestDecomposition(unittest.TestCase):
    def test_cyclic_identity(self):
        for N, N1 in [(16, 4), (64, 8), (64, 4), (256, 16)]:
            self.assertTrue(decomposition_identity_holds(N, N1))

    def test_negacyclic_identity(self):
        for N, N1 in [(16, 4), (64, 8), (64, 4), (256, 16)]:
            self.assertTrue(decomposition_identity_holds(N, N1, nega=True))


class TestDictionarySizes(unittest.TestCase):
    def test_square_256(self):
        self.assertEqual(dictionary_size(256, 16), 78)
        u, v = centered_shift(256, 16)
        self.assertEqual(dictionary_size(256, 16, u, v), 60)
        self.assertEqual(dictionary_size(256, 16, nega=True), 155)
        self.assertEqual(dictionary_size(256, 16, u, v, nega=True), 105)

    def test_sign_quotient_shrinks(self):
        # base shift: free negation saves entries
        self.assertGreater(
            dictionary_size(256, 16, sign=False),
            dictionary_size(256, 16, sign=True),
        )
        # centred cyclic square: products lie in [-N/4, N/4], so the
        # sign quotient identifies nothing new -- zero saving
        u, v = centered_shift(256, 16)
        self.assertEqual(
            dictionary_size(256, 16, u, v, sign=False),
            dictionary_size(256, 16, u, v, sign=True),
        )

    def test_extreme_split(self):
        # N1 = 2: dictionary is exactly N/2 up to sign, any shift centred.
        u, v = centered_shift(256, 2)
        self.assertEqual(dictionary_size(256, 2, u, v), 128)

    def test_centered_is_additive_minimum_cyclic(self):
        for N, N1 in [(64, 8), (64, 4), (256, 16), (256, 8)]:
            best, argmin = min_over_shifts(N, N1)
            u, v = centered_shift(N, N1)
            self.assertEqual(best, dictionary_size(N, N1, u, v))
            # minimisers are intervals centred at multiples of N/2
            self.assertTrue(argmin)

    def test_centered_is_additive_minimum_negacyclic_small(self):
        best, _ = min_over_shifts(64, 8, nega=True)
        u, v = centered_shift(64, 8)
        self.assertEqual(best, dictionary_size(64, 8, u, v, nega=True))
        self.assertEqual(best, 31)


class TestCoverage(unittest.TestCase):
    def test_cyclic_every_shift_covers_short_roots(self):
        for N, N1 in [(64, 8), (64, 4), (256, 16)]:
            for u in range(N):
                for v in range(0, N, 7):
                    self.assertTrue(covers_short_roots(N, N1, u, v))

    def test_negacyclic_no_shift_covers_short_roots(self):
        for N, N1 in [(64, 8), (64, 4)]:
            for u in range(N):
                for v in range(2 * N):
                    self.assertFalse(covers_short_roots(N, N1, u, v, nega=True))

    def test_short_root_counts(self):
        self.assertEqual(len(short_stage_roots(256, 16)), 8)
        self.assertEqual(len(short_stage_roots(256, 16, nega=True)), 16)


class TestSplits(unittest.TestCase):
    def test_cyclic_square_split_optimal_centered(self):
        for N in (256, 1024, 4096):
            rows = split_table(N)
            best = min(rows, key=lambda r: r[2])
            self.assertEqual(best[0] * best[0], N)

    def test_negacyclic_half_square_split_optimal_centered(self):
        for N in (256, 1024, 4096):
            rows = split_table(N, nega=True)
            best = min(rows, key=lambda r: r[2])
            self.assertEqual(4 * best[0] * best[0], N)

    def test_centered_beats_base(self):
        for nega in (False, True):
            cent = dict((r[0], r[2]) for r in split_table(1024, nega, "centered"))
            base = dict((r[0], r[2]) for r in split_table(1024, nega, "base"))
            for N1 in cent:
                self.assertLessEqual(cent[N1], base[N1])


class TestStructure(unittest.TestCase):
    def test_centered_closed_under_inverse(self):
        u, v = centered_shift(256, 16)
        self.assertEqual(inverse_union_size(256, 16, u, v),
                         dictionary_size(256, 16, u, v))
        self.assertEqual(inverse_union_size(256, 16, u, v, nega=True),
                         dictionary_size(256, 16, u, v, nega=True))
        self.assertGreater(inverse_union_size(256, 16),
                           dictionary_size(256, 16))

    def test_all_stage_union_cyclic_equals_central(self):
        # coverage: short roots already inside the central dictionary
        u, v = centered_shift(256, 16)
        self.assertEqual(all_stage_union_size(256, 16, u, v),
                         dictionary_size(256, 16, u, v))

    def test_multiplicity(self):
        u, v = centered_shift(256, 16)
        st = multiplicity_stats(256, 16, u, v)
        self.assertEqual(st["distinct"], 60)
        self.assertEqual(st["max_multiplicity"], 31)
        self.assertEqual(st["mean_multiplicity"], Fraction(256, 60))

    def test_row_lower_bound_valid(self):
        for nega in (False, True):
            u, v = centered_shift(256, 16)
            self.assertLessEqual(row_lower_bound(256, 16, u, v, nega),
                                 dictionary_size(256, 16, u, v, nega))

    def test_column_sizes(self):
        u, v = centered_shift(256, 16)
        cols = column_dictionary_sizes(256, 16, u, v)
        self.assertEqual(len(cols), 16)
        self.assertLessEqual(max(cols), dictionary_size(256, 16, u, v))


class TestGeometric(unittest.TestCase):
    def test_geometric_size_is_sum_minus_one(self):
        self.assertEqual(geometric_dictionary_size(65536, 256), 511)
        self.assertEqual(geometric_dictionary_size(4096, 64), 127)
        # non-square: i+j range 0..38, sign classes collapse to 32
        self.assertEqual(geometric_dictionary_size(256, 8), 32)

    def test_geometric_not_index_lift(self):
        for N, N1 in [(256, 16), (4096, 64), (65536, 256)]:
            self.assertFalse(geometric_is_index_lift(N, N1))

    def test_order_of_five(self):
        self.assertEqual(order_mod(5, 256), 64)
        self.assertEqual(order_mod(5, 65536), 16384)


if __name__ == "__main__":
    unittest.main()
