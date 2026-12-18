#!/usr/bin/env python3
"""Unit tests for the assembly guide sheet (unfold.export_guide)."""
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from shapely.geometry import Polygon

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import unfold

NS = "{http://www.w3.org/2000/svg}"


def make_net(name: str, boxes: list[tuple[float, float, float, float]],
             facet_offset: int = 0) -> unfold.Net:
    """Build a named Net from axis-aligned rectangles (x0, y0, x1, y1)."""
    net = unfold.Net()
    net.name = name
    for i, (x0, y0, x1, y1) in enumerate(boxes):
        net.facets.append(facet_offset + i)
        net.polys[facet_offset + i] = Polygon(
            [(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
    return net


def write_guide(nets, cuts) -> tuple[Path, ET.Element]:
    """Export a guide to a temp file and return (path, parsed root)."""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "unfold-guide.svg"
        unfold.export_guide(path, nets, cuts)
        root = ET.parse(path).getroot()
        # re-read after the temp dir is gone is not possible, so parse
        # the text once more for string-level assertions
        text = path.read_text(encoding="utf-8")
    return path, (root, text)


class GuideStructureTest(unittest.TestCase):
    def test_valid_xml_with_a4_width(self):
        nets = [make_net("NET 01", [(0, 0, 40, 40)])]
        root, _text = write_guide(nets, [(0, 0, 0, 1)])[1]
        self.assertEqual(root.tag, NS + "svg")
        self.assertEqual(root.get("width"), "210mm")

    def test_height_grows_with_more_nets(self):
        few = [make_net(f"NET {i + 1:02d}", [(0, 0, 20, 20)])
               for i in range(4)]
        many = [make_net(f"NET {i + 1:02d}", [(0, 0, 20, 20)])
                for i in range(12)]
        h_few = float(write_guide(few, [(0, 0, 0, 1)])[1][0]
                      .get("height").removesuffix("mm"))
        h_many = float(write_guide(many, [(0, 0, 0, 1)])[1][0]
                       .get("height").removesuffix("mm"))
        self.assertGreater(h_many, h_few)

    def test_header_texts_present(self):
        nets = [make_net("NET 01", [(0, 0, 40, 40)])]
        _root, text = write_guide(nets, [(0, 0, 0, 1)])[1]
        self.assertIn("Assembly guide", text)
        self.assertIn("Glue edge pairs", text)


class GuideContentTest(unittest.TestCase):
    def test_all_net_names_appear(self):
        nets = [make_net("NET 01", [(0, 0, 40, 40)]),
                make_net("NET 02", [(0, 0, 30, 30)], facet_offset=1),
                make_net("NET 03", [(0, 0, 20, 20)], facet_offset=2)]
        cuts = [(0, 2, 0, 1), (1, 2, 1, 2)]
        _root, text = write_guide(nets, cuts)[1]
        for name in ("NET 01", "NET 02", "NET 03"):
            self.assertIn(name, text)

    def test_all_pair_numbers_and_net_names_in_list(self):
        nets = [make_net("NET 01", [(0, 0, 40, 40)]),
                make_net("NET 02", [(0, 0, 30, 30)], facet_offset=1)]
        cuts = [(0, 1, 0, 1), (1, 1, 2, 3)]
        _root, text = write_guide(nets, cuts)[1]
        # pair 1 joins NET 01 and NET 02, pair 2 joins NET 02 with itself
        self.assertIn("1 · NET 01 ↔ NET 02", text)
        self.assertIn("2 · NET 02 ↔ NET 02", text)

    def test_pair_count_matches_cuts(self):
        nets = [make_net("NET 01", [(0, 0, 40, 40)]),
                make_net("NET 02", [(0, 0, 30, 30)], facet_offset=1)]
        cuts = [(0, 1, 0, 1) if i % 2 == 0 else (1, 1, 2, 3)
                for i in range(7)]
        _root, text = write_guide(nets, cuts)[1]
        for k in range(1, 8):
            self.assertIn(f"{k} · ", text)
        self.assertNotIn("8 · ", text)

    def test_net_name_is_escaped(self):
        nets = [make_net('A&B<C>', [(0, 0, 40, 40)])]
        _root, text = write_guide(nets, [(0, 0, 0, 1)])[1]
        self.assertIn("A&amp;B&lt;C&gt;", text)
        # the escaped form must stay parseable XML
        self.assertNotIn("A&B<C>", text)


class GuideGeometryTest(unittest.TestCase):
    def test_thumbnails_stay_on_the_page(self):
        nets = [make_net("NET 01", [(0, 0, 100, 80)]),
                make_net("NET 02", [(-50, -30, 10, 10)], facet_offset=1),
                make_net("NET 03", [(5, 5, 15, 15)], facet_offset=2)]
        root, _text = write_guide(nets, [(0, 1, 0, 1), (1, 2, 1, 2)])[1]
        page_h = float(root.get("height").removesuffix("mm"))
        page_w = 210.0
        polylines = root.iter(NS + "polyline")
        count = 0
        for pl in polylines:
            count += 1
            for pair in pl.get("points").split():
                x_s, y_s = pair.split(",")
                x, y = float(x_s), float(y_s)
                self.assertGreaterEqual(x, -1e-6, f"x={x} off page")
                self.assertLessEqual(x, page_w + 1e-6, f"x={x} off page")
                self.assertGreaterEqual(y, -1e-6, f"y={y} off page")
                self.assertLessEqual(y, page_h + 1e-6, f"y={y} off page")
        # one outline polyline per net (rectangles have no interior rings)
        self.assertEqual(count, 3)

    def test_large_pair_list_uses_two_columns(self):
        nets = [make_net("NET 01", [(0, 0, 40, 40)]),
                make_net("NET 02", [(0, 0, 30, 30)], facet_offset=1)]
        cuts = [(0, 1, 0, 1)] * 50
        root, text = write_guide(nets, cuts)[1]
        xs = [float(el.get("x")) for el in root.iter(NS + "text")
              if el.get("font-size") == "3.2"]
        self.assertEqual(len(xs), 50)
        self.assertGreater(len({round(x, 1) for x in xs}), 1)


if __name__ == "__main__":
    unittest.main()
