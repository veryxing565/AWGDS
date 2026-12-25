"""Check that the plots retain branch identities and use saved chromosome tests."""

from collections import defaultdict
from csv import DictWriter
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from awgds.io import open_text, read_table
from awgds.plotting import (PhaseMatch, choose_trio, chromosome_links, classify_independent_matches,
                            prepare_chromosomes, write_chromosome_panel)
from awgds.report import RunPaths
from awgds.wgd import LINK_FIELDS, TEST_FIELDS, SHARED_FIELDS
from fixture import write


class PlottingTests(unittest.TestCase):
    def test_trio_prioritizes_evidence_recorded_for_that_trio(self):
        targets = {"Outgroup": {"left": {"Left1": 50, "Left2": 10}, "right": {"Right": 30}}}
        significant = {("Outgroup", "Left1"): {"a", "b", "c"}, ("Outgroup", "Left2"): {"a"},
                       ("Outgroup", "Right"): {"a", "b", "c"}}
        shared = {("Outgroup", "Left2", "Right"): {"a": [PhaseMatch(frozenset(("a1", "a2")),
                                                                   frozenset(("b1", "b2")), 3)]}}
        self.assertEqual(choose_trio(targets, significant, shared, False), ("Outgroup", "Left2", "Right"))
        self.assertEqual(choose_trio(targets, significant, {}, False), ("Outgroup", "Left1", "Right"))

    def test_chromosome_uses_highest_eligible_category(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "links.tsv"
            shared = PhaseMatch(frozenset(("A1", "A2")), frozenset(("B1", "B2")), 3, False)
            independent = PhaseMatch(frozenset(("A1", "A3")), frozenset(("B1", "B3")), 3, True)
            trio = ("R", "A", "B")
            pairs = {"R1": [shared, independent]}
            rows = [("A", "left", "R1", "A1", "A2", "1"), ("A", "left", "R1", "A1", "A3", "1"),
                    ("B", "right", "R1", "B1", "B2", "1"), ("B", "right", "R1", "B1", "B3", "1"),
                    ("A", "left", "R2", "A2", "A4", "1"), ("B", "right", "R3", "B4", "B5", "0")]
            with open_text(path, "w") as stream:
                writer = DictWriter(stream, LINK_FIELDS, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                for target, side, ref, first, second, significant in rows:
                    writer.writerow(dict(node="N2", reference="R", target=target, daughter_side=side,
                                         reference_chromosome=ref, target_chromosome_1=first,
                                         target_chromosome_2=second, significant=significant))
            for parents, expected in ((("N1",), "3"), ((), "2")):
                phased = {"N2": {trio: {"R1": list(pairs["R1"])}}}
                classify_independent_matches(phased, {"N2": parents}, {"N1": {}})
                links = chromosome_links(path, {"N2": (trio, phased["N2"][trio])})["N2"]
                out = Path(tmp) / ("with_ancestor" if parents else "without_ancestor")
                write_chromosome_panel(out, "N2", trio, phased["N2"][trio], links,
                                       {"R": "R", "A": "A", "B": "B"}, {"B": {"B4"}})
                levels = {(r["row"], r["chromosome"]): r["level"] for r in
                          read_table(out / "chromosomes.tsv", ("row", "chromosome", "level"))}
                self.assertEqual(levels["reference", "R1"], expected)
                self.assertEqual(levels["left", "A1"], expected)
                self.assertEqual(levels["left", "A2"], "2")
                self.assertEqual(levels["left", "A4"], "1")
                self.assertEqual(levels["right", "B4"], "0")
                self.assertNotIn(("right", "B5"), levels)

    def test_chromosome_panels_use_each_wgd_branch_separately(self):
        with TemporaryDirectory() as tmp:
            paths = RunPaths(Path(tmp))
            statuses = {"N1": "shared_macrosynteny", "N2": "shared_macrosynteny",
                        "N3": "ancestral_macrosynteny"}
            scores = {node: {"left_species": "A", "right_species": "B", "recommended": "yes", "adi_raw": str(rank), "wgd_status": status}
                      for rank, (node, status) in enumerate(statuses.items(), 1)}
            tests, links = [], []
            for node in scores:
                for side, target in (("left", "A"), ("right", "B")):
                    record = dict(node=node, reference="R", target=target, daughter_side=side)
                    tests.append(dict(record, status="tested", anchored_families=20))
                    links.append(dict(record, significant=1, reference_chromosome=node,
                                      target_chromosome_1="1", target_chromosome_2="2"))
            write(paths.evidence / "chromosomes.tsv", "species\tchromosome\n")
            for name, fields, rows in (("tests", TEST_FIELDS, tests), ("links", LINK_FIELDS, links)):
                with open_text(paths.chromosome_table(name), "w") as stream:
                    writer = DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                    writer.writerows(rows)
            write(paths.chromosome_table("shared"), "\t".join(SHARED_FIELDS) + "\n")
            panels = prepare_chromosomes(paths.root, paths, scores)
            self.assertEqual(set(panels), {"chromosome_correspondence_N1", "chromosome_correspondence_N2"})
            for node in ("N1", "N2"):
                table = paths.root / f"chromosome_correspondence_{node}" / "links.tsv"
                self.assertEqual({row["ref"] for row in read_table(table, ("ref",))}, {node})
