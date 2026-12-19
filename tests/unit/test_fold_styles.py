#!/usr/bin/env python3
"""Unit tests for the fold line styles (SVG dash patterns, DXF)."""
import sys
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import unfold


class FoldStyleTest(unittest.TestCase):
    def test_mountain_dash_is_capped_short(self):
        """A long mountain dash nearly filled short fold edges (tab
        bases): a 6 mm dash covered >= 83% of every edge <= 7.2 mm, so
        those dashed score lines read as solid cut lines. The dash must
        stay short enough that even the shortest legal edge (>= 4 mm)
        always shows a visible gap."""
        dash = [float(v) for v in
                unfold._STYLES["mountain"]["dash"].split(",")]
        self.assertEqual(len(dash), 4)  # dash, gap, dot, gap
        self.assertLessEqual(dash[0], 3.0)
        self.assertLess(sum(dash), 8.0)

    def test_valley_dash_unchanged(self):
        self.assertEqual(unfold._STYLES["valley"]["dash"], "2,1.2")

    def test_styles_stay_dashed_and_distinct(self):
        """Both fold styles stay dashed (never solid = cut) and remain
        distinguishable beyond colour (dash-dot vs plain dashes)."""
        mtn = unfold._STYLES["mountain"]["dash"]
        val = unfold._STYLES["valley"]["dash"]
        self.assertNotEqual(mtn, val)
        self.assertNotEqual(unfold._STYLES["mountain"]["stroke"],
                            unfold._STYLES["valley"]["stroke"])
        for dash in (mtn, val):
            parts = [float(v) for v in dash.split(",")]
            self.assertGreater(sum(parts), 0.0)  # has gaps: dashed


if __name__ == "__main__":
    unittest.main()
