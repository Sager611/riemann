"""Boundary and end-to-end smoke tests for the exact replay."""

import unittest
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

from exact import HERE, far_edges, replay


class Geometry(unittest.TestCase):
    """Check exact edge equality, rejection paths, and seven-colour claims."""

    def test_both_sides_of_diameter(self) -> None:
        """A unit chord is an edge; a slightly longer one is inadmissible."""
        unit = [(0, 0, 50, 0, 0, 0), (0, 0, -50, 0, 0, 0)]
        self.assertIn((3, 4), far_edges(unit, 100, Fraction(1)))
        self.assertNotIn((3, 4), far_edges([(0, 0, 49, 0, 0, 0), unit[1]], 100, Fraction(1)))
        with self.assertRaisesRegex(ValueError, "pair 3,4"):
            far_edges([(0, 0, 51, 0, 0, 0), unit[1]], 100, Fraction(1))

    def test_ball_and_contacts(self) -> None:
        """A bad circumball or a too-distant implicit contact both fail closed."""
        with self.assertRaisesRegex(ValueError, "outside enclosing ball"):
            far_edges([(0, 0, 60, 0, 0, 0)], 100, Fraction(1))
        with self.assertRaisesRegex(ValueError, "pair 0,3"):
            far_edges([(0, -50, 0, 0, 0, 0)], 100, Fraction(1))
        with self.assertRaisesRegex(ValueError, "pair 1,3"):
            far_edges([(53, 20, 0, 0, 0, 0)], 100, Fraction(1))

    def test_colour_threshold(self) -> None:
        """Exact K₈ at T²=0.48; the same eight points are seven-colourable at 0.50."""
        with TemporaryDirectory(dir=HERE) as scratch:
            path = Path(scratch) / "test.txt"
            path.write_text("6 100\n0 0 49 0 0 0\n0 0 -49 0 0 0\n0 0 0 49 0 0\n"
                            "0 0 0 0 49 0\n0 0 0 0 0 49\n")
            replay(path, Fraction(12, 25), 10)
            with self.assertRaisesRegex(ValueError, "no UNSAT proof"):
                replay(path, Fraction(1, 2), 10)


if __name__ == "__main__":
    unittest.main()
