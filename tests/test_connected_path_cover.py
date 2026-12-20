import itertools
import math
import unittest

from connected_path_cover import maximum_coverage, minimum_holes


def _phase_masks(modulus, period):
    """Enumerate (quota, literal coverage mask), regardless of fiber structure."""
    choices = [(0, 0)]
    for residue in range(modulus):
        mask = sum(1 << x for x in range(residue, period, modulus))
        choices += [(quota + 1, used | mask) for quota, used in choices]
    return choices


def _brute_maxima(moduli):
    period = math.lcm(*moduli)
    maxima = {}
    for (a, x), (b, y), (c, z) in itertools.product(
        *(_phase_masks(modulus, period) for modulus in moduli)
    ):
        key = (a, b, c)
        value = (x | y | z).bit_count()
        maxima[key] = max(value, maxima.get(key, 0))
    return maxima


class ConnectedPathTests(unittest.TestCase):
    def test_every_quota_against_literal_masks(self):
        shapes = [
            (1, 1, 3, 5, 7),
            (2, 1, 3, 1, 5),
            (1, 2, 3, 5, 1),
            (2, 3, 1, 1, 1),
            (2, 3, 5, 1, 1),
        ]
        for l, r, A, B, C in shapes:
            shape = l, r, A, B, C
            moduli = l * A, l * r * B, r * C
            period = math.lcm(*moduli)
            with self.subTest(shape=shape):
                maxima = _brute_maxima(moduli)
                self.assertEqual(len(maxima), math.prod(m + 1 for m in moduli))
                for quotas, covered in maxima.items():
                    self.assertEqual(maximum_coverage(*shape, *quotas), covered, quotas)
                    self.assertEqual(minimum_holes(*shape, *quotas), period - covered, quotas)

    def test_exact_partial_middle_quotas_and_repetition(self):
        shape = (2, 3, 1, 5, 1)
        self.assertEqual(minimum_holes(*shape, 1, 0, 2), 5)
        self.assertEqual(minimum_holes(*shape, 1, 4, 2), 1)
        self.assertEqual(minimum_holes(*shape, 1, 5, 2), 0)
        self.assertEqual(minimum_holes(*shape, 1, 4, 2, periods=3), 3)
        self.assertEqual(maximum_coverage(*shape, 1, 4, 2, periods=3), 87)

    def test_boundaries(self):
        shape = (2, 3, 1, 5, 1)
        self.assertEqual(minimum_holes(*shape, 0, 0, 0), 30)
        self.assertEqual(minimum_holes(*shape, 2, 0, 0), 0)
        self.assertEqual(minimum_holes(*shape, 0, 30, 0), 0)
        self.assertEqual(minimum_holes(*shape, 0, 0, 3), 0)
        self.assertEqual(maximum_coverage(*shape, 2, 30, 3), 30)
        self.assertEqual(maximum_coverage(*shape, 2, 30, 3, periods=0), 0)
        self.assertEqual(minimum_holes(*shape, 0, 0, 0, periods=0), 0)
        self.assertEqual(minimum_holes(1, 1, 1, 1, 1, 0, 0, 0), 1)
        self.assertEqual(minimum_holes(1, 1, 1, 1, 1, 1, 1, 1), 0)

    def test_very_large_integers_with_four_weights(self):
        l, r, A, B, C = (p ** 1024 for p in (2, 3, 5, 7, 11))
        shape = l, r, A, B, C
        a, b, c = 1, 1, 1
        # Removing one side phase reduces each side's total deficit by
        # one. With one middle choice, a wholly empty cell is best.
        independent = B * (l * A - 1) * (r * C - 1) - A * C
        self.assertGreater(independent.bit_length(), 4096)
        self.assertEqual(minimum_holes(*shape, a, b, c), independent)
        self.assertEqual(maximum_coverage(*shape, a, b, c), l * r * A * B * C - independent)

    def test_very_large_integers_one_live_cell(self):
        l, r, A, B, C = (p ** 1024 for p in (2, 3, 5, 7, 11))
        a, b, c = l * A - 2, B - 5, r * C - 3
        # All but one row and one column are fully covered; the final
        # cell leaves 2, 5, and 3 local choices uncovered.
        self.assertEqual(minimum_holes(l, r, A, B, C, a, b, c, periods=13), 390)

    def test_invalid_structures_and_quotas(self):
        for shape in ((0, 3, 1, 5, 1), (2, -3, 1, 5, 1),
                      (2, 4, 1, 5, 1), (1, 1, 3, 9, 5), (2, 3, 1, 5, 2)):
            with self.subTest(shape=shape), self.assertRaises(ValueError):
                minimum_holes(*shape, 0, 0, 0)
        for quotas in ((-1, 0, 0), (3, 0, 0), (0, 31, 0), (0, 0, 4)):
            with self.subTest(quotas=quotas), self.assertRaises(ValueError):
                minimum_holes(2, 3, 1, 5, 1, *quotas)
        with self.assertRaises(ValueError):
            maximum_coverage(2, 3, 1, 5, 1, 1, 0, 1, periods=-1)
        with self.assertRaises(TypeError):
            minimum_holes(2, 3, 1, 5, 1, 1.0, 0, 1)
        with self.assertRaises(TypeError):
            minimum_holes(2, 3, True, 5, 1, 1, 0, 1)
        with self.assertRaises(TypeError):
            minimum_holes(2, 3, 1, 5, 1, 1, 0, 1, periods=False)


if __name__ == "__main__":
    unittest.main()
