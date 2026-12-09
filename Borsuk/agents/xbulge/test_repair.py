"""Boundary regressions for the exact checker."""
import unittest
from fractions import Fraction

from borrow import covers
from repair import (
    Point,
    arc_mask,
    check_colouring,
    deep_bulge,
    ge,
    quarter,
    rot,
    sqdist,
)


class Boundary(unittest.TestCase):
    def test_includes_threshold_equality(self) -> None:
        origin = Point(1, ((0, 0),) * 4)
        edge = Point(20, ((19, 0), (0, 0), (0, 0), (0, 0)))
        sq, den = sqdist(origin, edge)
        self.assertTrue(ge(sq, den, Fraction(19, 20) ** 2))
        self.assertFalse(ge(sq, den, Fraction(951, 1000) ** 2))

    def test_half_open_phases(self) -> None:
        self.assertEqual(arc_mask(1, 3, 4), 0b1100)
        self.assertEqual(arc_mask(3, 1, 4), 0b0011)
        self.assertEqual(quarter(((0, 0), (1, 0))), 1)
        self.assertEqual(quarter(((1, 0), (0, 0))), 0)

    def test_open_pair_arcs_must_cover_event_points_separately(self) -> None:
        axes = [rot(((1, 0), (0, 0)), k) for k in range(4)]
        diagonal = [rot(((1, 0), (1, 0)), k) for k in range(4)]
        with self.assertRaisesRegex(ValueError, 'boundary escaped'):
            covers([(d, d) for d in axes])
        self.assertEqual(covers([(d, d) for d in axes + diagonal]), 8)

    def test_deep_cutoff(self) -> None:
        self.assertFalse(deep_bulge(((1, 0), 1), ((1, 0), 1), ((1, 0), 1)))
        self.assertTrue(deep_bulge(((0, 1), 1), ((1, 0), 1), ((1, 0), 1)))

    def test_rejects_far_pair_and_changed_frozen_colour(self) -> None:
        check_colouring([1, 2], [(0, 1)], {0: 1})
        with self.assertRaises(ValueError):
            check_colouring([1, 1], [(0, 1)], {0: 1})
        with self.assertRaises(ValueError):
            check_colouring([2, 1], [(0, 1)], {0: 1})


if __name__ == "__main__":
    unittest.main()
