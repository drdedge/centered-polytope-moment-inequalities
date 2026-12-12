"""Run with python -m unittest discover -s publication from the repository root."""

import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import yaml

import generate as g


class PacketTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.out = Path(self.temp.name) / "assets"
        self.tag = "v" + yaml.safe_load((g.ROOT / "CITATION.cff").read_text())["version"]
        self.pdf = g.ROOT / g.PDF
        self.sha = g.git("rev-parse", "HEAD")

    def generate(self):
        # Pull requests have no release tag yet. Only this test substitutes its commit.
        def checkout(*args):
            if args[0] == "rev-parse":
                return self.sha
            return ""

        with patch.object(g, "git", side_effect=checkout):
            g.generate(self.tag, self.pdf, self.out)

    def test_reproducible_transcripts_and_proof_links(self):
        self.generate()
        assets = {p.name: p.read_bytes() for p in self.out.iterdir()}
        self.assertEqual(set(assets), {"publication.json", "manuscript.html", "manuscript.md"})
        self.generate()
        self.assertEqual(assets, {p.name: p.read_bytes() for p in self.out.iterdir()})
        packet = json.loads(assets["publication.json"])
        files = {"paper.pdf": self.pdf.read_bytes(), "paper.tex": (g.ROOT / g.TEX).read_bytes(),
                 "references.bib": (g.ROOT / "references.bib").read_bytes(),
                 "LICENSE.txt": (g.ROOT / "LICENSE").read_bytes(),
                 **{k: v for k, v in assets.items() if k.startswith("manuscript.")}}
        self.assertEqual(packet["sha256"], {k: g.digest(v) for k, v in files.items()})
        record = packet["record"]
        self.assertEqual(record["commit"], self.sha)
        self.assertEqual(record["version"], self.tag)
        self.assertNotIn("doi", record)
        self.assertNotIn("POLYFORMULA", assets["manuscript.md"].decode())
        source = files["paper.tex"].decode().splitlines()
        for result in record["results"]:
            url, lines = result["source"].split("#L")
            self.assertEqual(url, f"https://github.com/{g.REPO}/blob/{self.sha}/{g.TEX}")
            start, end = map(int, lines.split("-L"))
            self.assertTrue(source[start - 1].startswith(r"\begin{"))
            self.assertEqual(source[end - 1], r"\end{proof}")

    def test_wrong_pdf_fails_before_writing(self):
        self.pdf = g.ROOT / g.TEX
        with self.assertRaisesRegex(ValueError, "Checksum mismatch"):
            self.generate()
        self.assertFalse(self.out.exists())

    def test_unreviewed_formula_rejected(self):
        with self.assertRaises(KeyError):
            g.section_text("## Abstract {#abstract}\nA $u$ test\n## Introduction", "Abstract", {})

    def test_wrong_commit_rejected(self):
        with patch.object(g, "git", side_effect=[self.sha, "f" * 40]):
            with self.assertRaisesRegex(ValueError, "Tag does not match"):
                g.generate(self.tag, self.pdf, self.out)
        self.assertFalse(self.out.exists())
