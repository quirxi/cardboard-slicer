#!/usr/bin/env python3
"""Unit tests for the German translation catalog (i18n completeness).

Every user-facing string that the modules pass through gettext must be
present in the German catalog and must not be empty (identity strings
such as metavar names are allowed and whitelisted).
"""
import ast
import gettext
import sys
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

# the modules that carry user-facing strings
MODULES = ("slicer.py", "layer.py", "interlock.py", "unfold.py",
           "reduce.py")


def source_strings():
    """All string literals passed to _() in the listed modules."""
    strings = set()
    for name in MODULES:
        tree = ast.parse((REPO / name).read_text())

        class Visitor(ast.NodeVisitor):
            def visit_Call(self, node):
                if (isinstance(node.func, ast.Name) and node.func.id == "_"
                        and node.args
                        and isinstance(node.args[0], ast.Constant)
                        and isinstance(node.args[0].value, str)):
                    strings.add(node.args[0].value)
                self.generic_visit(node)

        Visitor().visit(tree)
    return strings


class I18nCatalogTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalog = gettext.translation(
            "cardboard_slicer",
            localedir=REPO / "locale",
            languages=["de"])._catalog

    def test_no_missing_entries(self):
        missing = sorted(s for s in source_strings()
                         if self.catalog.get(s) is None)
        self.assertEqual(missing, [],
                         "strings missing from the German catalog")

    def test_no_empty_translations(self):
        empty = sorted(s for s in source_strings()
                       if self.catalog.get(s) == "")
        self.assertEqual(empty, [], "empty German translations")

    def test_placeholders_survive_translation(self):
        import re
        for s in source_strings():
            translated = self.catalog.get(s)
            if not translated:
                continue
            # translations may reorder the placeholders (word order)
            self.assertEqual(sorted(re.findall(r"{[^}]*}", s)),
                             sorted(re.findall(r"{[^}]*}", translated)),
                             f"placeholder mismatch for {s!r}")


if __name__ == "__main__":
    unittest.main()
