import unittest
from awgds.cli import parser, validation_parser
from awgds.plotting import parser as plot_parser


class ConsoleTests(unittest.TestCase):
    def test_hidden_options_still_parse(self):
        p = parser()
        help_text = p.format_help()
        self.assertNotIn("--min-protein-aa", help_text)
        self.assertNotIn("Ancient Whole-Genome", help_text)
        self.assertNotIn("Examples", help_text)
        self.assertTrue(help_text.startswith("usage: awgds "))
        self.assertIn("-c TSV", help_text)
        opts = p.parse_args(["gff", "of", "-o", "out", "--min-protein-aa", "42",
                             "--no-require-diamond", "--no-wgd-validation"])
        self.assertEqual(opts.min_protein_aa, 42)
        self.assertFalse(opts.require_diamond)
        self.assertFalse(opts.wgd_validation)

    def test_subcommands(self):
        self.assertNotIn("-c TSV", validation_parser().format_help())
        self.assertNotIn("Examples", plot_parser().format_help())
        self.assertNotIn("--keep-work", plot_parser().format_help())
