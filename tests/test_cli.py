from __future__ import annotations

import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from busco_alg_painter import __version__
from busco_alg_painter.cli import build_parser, run_all
from busco_alg_painter.profiles import load_profile


class CliTests(unittest.TestCase):
    def test_run_records_the_prepared_plot_for_genome_notes(self) -> None:
        with TemporaryDirectory() as directory:
            output = Path(directory) / "ilExample1"
            output.mkdir()
            args = build_parser().parse_args([
                "run", "--query-table", "full_table.tsv", "--profile", "merian",
                "--accession", "GCA_123456789.1", "--prefix", str(output) + "/",
            ])
            painted = SimpleNamespace(
                profile=load_profile("merian"), busco_dataset="lepidoptera_odb12",
                all_locations=output / "all_location.tsv", wrote_lengths=False,
                wrote_sequence_layout=False, wrote_summary=False,
            )
            with patch("busco_alg_painter.cli.paint_buscos", return_value=painted), \
                    patch("busco_alg_painter.cli.plot_locations"):
                run_all(args)
            metadata = json.loads((output / "metadata.json").read_text())
        self.assertEqual(metadata["accession"], "GCA_123456789.1")
        self.assertEqual(metadata["profile"], "merian")
        self.assertEqual(metadata["busco_dataset"], "lepidoptera_odb12")
        self.assertEqual(metadata["image"], "ilExample1.png")
        self.assertEqual(metadata["locations"], "all_location.tsv")
        self.assertEqual(metadata["citation_key"], "wrightChromLep2024")
        self.assertEqual(metadata["labels_text"], "MZ and M1–M31")
        self.assertEqual(metadata["painter_version"], __version__)

    def test_bar_alg_labels_boolean_option(self) -> None:
        parser = build_parser()

        default_args = parser.parse_args(["plot", "--file", "locations.tsv"])
        shown_args = parser.parse_args(
            ["plot", "--file", "locations.tsv", "--bar-alg-labels"]
        )
        hidden_args = parser.parse_args(
            ["plot", "--file", "locations.tsv", "--no-bar-alg-labels"]
        )

        self.assertIsNone(default_args.bar_alg_labels)
        self.assertTrue(shown_args.bar_alg_labels)
        self.assertFalse(hidden_args.bar_alg_labels)

    def test_estimated_lengths_require_explicit_opt_in(self) -> None:
        parser = build_parser()

        default_args = parser.parse_args(["plot", "--file", "locations.tsv"])
        estimated_args = parser.parse_args(
            [
                "plot",
                "--file",
                "locations.tsv",
                "--allow-estimated-lengths",
            ]
        )

        self.assertFalse(default_args.allow_estimated_lengths)
        self.assertTrue(estimated_args.allow_estimated_lengths)


if __name__ == "__main__":
    unittest.main()
