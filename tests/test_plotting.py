"""Check that the plots retain branch identities and use saved chromosome tests."""

from collections import defaultdict
from csv import DictWriter
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from awgds.io import open_text, read_table
from awgds.phylogeny import SpeciesTree
from awgds.plotting import (PhaseMatch, archived_trees, choose_trio, chromosome_links, classify_independent_matches,
                            genome_labels, prepare_chromosomes, prepare_tree, write_chromosome_panel)
from awgds.report import RunPaths
from awgds.wgd import LINK_FIELDS, TEST_FIELDS
from fixture import LABELLED, SPECIES, write


class PlottingTests(unittest.TestCase):
    def test_imported_clock_and_rerooted_branch_labels(self):
        with TemporaryDirectory() as tmp:
            paths = RunPaths(Path(tmp))
            now = paths.trees / "independent.nwk"
            other = paths.trees / "other.nwk"
            write(paths.species_tree, LABELLED)
            supersets = f"({LABELLED[:-1]}:5,Extra:25);"
            write(now, supersets)
            write(other, LABELLED.replace(":5", ":15").replace(":10", ":20"))
            report = {
                "clocks": [{"name": name, "length_unit": "Myr"} for name in ("autocorrelated", "ir")],
                "preserved_clock_inputs": {
                    name: {"tree_or_report": str(path.relative_to(paths.root)), "input_unit": "Myr"}
                    for name, path in (("ir", now), ("autocorrelated", other))
                },
            }
            scores = {
                "N2": {"parent": "N1", "recommended": "yes", "adi_raw": "0.7",
                       "wgd_status": "shared_macrosynteny"},
                "N3": {"parent": "N1", "recommended": "yes", "adi_raw": "0.6",
                       "wgd_status": "ancestral_macrosynteny"},
                "N4": {"parent": "N0", "recommended": "yes", "adi_raw": "0.5",
                       "wgd_status": "no_broad_linkage_detected"},
                "N5": {"parent": "N4", "recommended": "yes", "adi_raw": "0.4",
                       "wgd_status": "unresolved_nested_signal"},
            }
            opts = SimpleNamespace(source_run=None, clock=None, rooting="outgroup", outgroup=SPECIES[:2])
            panels = prepare_tree(paths.root, paths, report, scores, opts)
            self.assertTrue(panels["time_tree"].startswith("Time tree: ir ("))
            tree = SpeciesTree(paths.species_tree, SPECIES).tree
            info, = read_table(paths.root / "tree_info.tsv", ("axis", "span"))
            self.assertEqual(info["axis"], "distance")
            edges = list(read_table(paths.root / "tree.tsv", ("node", "parent", "tip", "length", "age", "kind", "label")))
            self.assertCountEqual([row["label"] for row in edges if row["label"]],
                                  ["N2  ADI 0.7", "N4  ADI 0.5"])
            highlighted = [row for row in edges if row["kind"] == "wgd"]
            self.assertEqual(len(highlighted), 2)
            self.assertAlmostEqual(sum(float(row["length"]) for row in highlighted), 5.0)
            self.assertEqual([row["age"] for row in highlighted if row["age"]], ["5-10 Ma"])
            graph = defaultdict(dict)
            for edge in edges:
                node, parent = edge["node"], edge["parent"]
                if parent:
                    graph[node][parent] = graph[parent][node] = float(edge["length"])

            def distances(start):
                seen, pending = {}, [(start, 0.0)]
                while pending:
                    node, distance = pending.pop()
                    if node not in seen:
                        seen[node] = distance
                        pending.extend((child, distance + length) for child, length in graph[node].items())
                return seen

            for first, second in combinations(SPECIES, 2):
                self.assertAlmostEqual(distances(first)[second], tree.distance(first, second))

    def test_automatic_tree_uses_the_accepted_attempt(self):
        with TemporaryDirectory() as tmp:
            paths = RunPaths(Path(tmp))
            work = paths.trees / "mcmctree"
            write(work / "sampling_attempts.tsv", "clock\tstatus\tchain_1\tchain_2\n"
                  "independent\tretry\tbad1\tbad2\nindependent\tpassed\tgood1\tgood2\n")
            for chain in ("bad1", "bad2", "good1", "good2"):
                write(work / chain / "FigTree.tre", LABELLED)
            files, unit = archived_trees(paths, {}, {"name": "independent"})
            self.assertEqual([p.parent.name for p in files], ["good1", "good2"])
            self.assertEqual(unit, "100Myr")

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

    def test_genome_labels_remove_fasta_suffixes(self):
        with TemporaryDirectory() as tmp:
            paths = RunPaths(Path(tmp))
            write(paths.input_files, "species\tgenome\n"
                  "A\tC:\\genomes\\A.FNA.GZ\nR\t/data/R.GCF_012345.2.fasta\n")
            override = paths.root / "genome_labels.tsv"
            write(override, "species\tgenome_id\nB\tGCF_054321.1\n")
            self.assertEqual(genome_labels(paths, ("A", "R", "B"), override),
                             {"A": "A", "R": "R.GCF_012345.2", "B": "GCF_054321.1"})

    def test_chromosome_panels_use_each_wgd_branch_separately(self):
        with TemporaryDirectory() as tmp:
            paths = RunPaths(Path(tmp))
            statuses = {"N1": "shared_macrosynteny", "N2": "shared_macrosynteny",
                        "N3": "ancestral_macrosynteny"}
            scores = {node: {"recommended": "yes", "adi_raw": str(rank), "wgd_status": status}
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
            opts = SimpleNamespace(node=None, all_chromosomes=False, genome_labels=None)
            panels = prepare_chromosomes(paths.root, paths, {}, scores, opts)
            self.assertEqual(set(panels), {"chromosome_correspondence_N1", "chromosome_correspondence_N2"})
            for node in ("N1", "N2"):
                table = paths.root / f"chromosome_correspondence_{node}" / "links.tsv"
                self.assertEqual({row["ref"] for row in read_table(table, ("ref",))}, {node})
            opts.node = "N3"
            explicit = prepare_chromosomes(paths.root, paths, {}, scores, opts)
            self.assertEqual(set(explicit), {"chromosome_correspondence_N3"})
            legacy = RunPaths.from_manifest(paths.root, {"output_layout": 2})
            legacy.evidence.mkdir(parents=True)
            for key in ("chromosomes", "tests", "links"):
                paths.chromosome_table(key).rename(legacy.chromosome_table(key))
            stage = paths.root / "legacy_plot"
            stage.mkdir()
            opts.node = None
            self.assertEqual(set(prepare_chromosomes(stage, legacy, {}, scores, opts)), set(panels))
