#!/usr/bin/env python3
"""Unit tests for the effective self-overlap budget.

The budget is the smaller of the percentage of the net's own area and
the absolute mm^2 cap - a pure percentage let huge nets hide thousands
of mm^2 of uncuttable double coverage (teardrop-hollow: 2275 mm^2
because 1 % of its 0.75 m^2 net is ~7500 mm^2).
"""
import sys
import unittest
from pathlib import Path

from shapely.geometry import Polygon

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import unfold


def net_with_area(area_mm2: float) -> unfold.Net:
    """One-facet net whose polygon has the requested area (mm^2)."""
    side = area_mm2 ** 0.5
    net = unfold.Net()
    net.polys[0] = Polygon([(0.0, 0.0), (side, 0.0),
                            (side, side), (0.0, side)])
    return net


class OverlapBudgetTest(unittest.TestCase):
    def test_percentage_wins_for_small_nets(self):
        # 1 % of 1000 mm^2 = 10 mm^2, well below the 100 mm^2 cap
        net = net_with_area(1000.0)
        self.assertAlmostEqual(
            unfold._overlap_budget(net, 0.01, 100.0), 10.0, places=6)

    def test_absolute_cap_wins_for_huge_nets(self):
        # 1 % of 750000 mm^2 = 7500 mm^2 - the 100 mm^2 cap must win
        net = net_with_area(750000.0)
        self.assertAlmostEqual(
            unfold._overlap_budget(net, 0.01, 100.0), 100.0, places=6)

    def test_cap_of_zero_tolerates_no_overlap(self):
        # a 0 mm^2 cap means every overlap pair justifies a cut
        # (only max_overlap = 0 as a PERCENTAGE disables the cuts)
        net = net_with_area(1000.0)
        self.assertEqual(unfold._overlap_budget(net, 0.05, 0.0), 0.0)

    def test_budget_never_negative(self):
        net = net_with_area(1000.0)
        self.assertEqual(unfold._overlap_budget(net, 0.0, 100.0), 0.0)


if __name__ == "__main__":
    unittest.main()
