"""Regression checks that do not need external executables."""

import csv
import gzip
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest


from awgds.phylogeny import SpeciesTree
from awgds.statistics import percent_value
from fixture import CLADES, LABELLED, SPECIES, fixture, write


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.results = fixture(self.root)

    def cli(self, outdir, *args):
        return subprocess.run([sys.executable, "-B", "-m", "awgds", "--keep-work",
                               str(self.root / "gff"), "-o", str(self.root / outdir),
                               "--orthofinder-results", str(self.results), "--bootstrap", "1200", *args],
                              text=True, capture_output=True)

    def test_failed_compact_run_leaves_no_work_or_partial_output(self):
        run = subprocess.run([sys.executable, "-B", "-m", "awgds", self.root / "gff", self.results,
                              "-o", self.root / "out"], text=True, capture_output=True)
        self.assertEqual(run.returncode, 1)
        self.assertIn("WorkingDirectory", run.stderr)
        self.assertFalse((self.root / "out").exists())
        self.assertFalse(list(self.root.glob(".awgds-*")))

    def test_copy_counts_alone_cannot_supply_anchors(self):
        (self.results / "Orthogroups/Orthogroups.tsv").unlink()
        run = self.cli("missing_members", "--no-require-diamond")
        self.assertEqual(run.returncode, 1)
        self.assertIn("Missing orthogroup memberships", run.stderr)

    def test_existing_results_are_preserved(self):
        marker = self.root / "out/summary.tsv"
        write(marker, "existing results")
        run = subprocess.run([sys.executable, "-B", "-m", "awgds", self.root / "gff", self.results,
                              "-o", self.root / "out"], text=True, capture_output=True)
        self.assertEqual(run.returncode, 1)
        self.assertIn("new or empty", run.stderr)
        self.assertEqual(marker.read_text(), "existing results")

    def test_zero_missing_and_inconsistent_lengths_fail(self):
        path = self.results / "Species_Tree/SpeciesTree_rooted_node_labels.txt"
        for replacement in ("N1", "N1:0", "N1:-0.5"):
            with self.subTest(replacement=replacement):
                write(path, LABELLED.replace("N1:10", replacement))
                with self.assertRaisesRegex(ValueError, "non-positive"):
                    SpeciesTree(path, SPECIES).substitution_lengths()
        switched = LABELLED.replace("Taxon_A", "TEMP").replace("Taxon_C", "Taxon_A").replace("TEMP", "Taxon_C")
        write(path.with_name("SpeciesTree_rooted.txt"), switched)
        with self.assertRaisesRegex(ValueError, "topology"):
            SpeciesTree(path, SPECIES).substitution_lengths()

    def test_adi_is_invariant_to_common_length_rescaling(self):
        self.assertEqual(self.cli("before", "--no-require-diamond").returncode, 0)
        path = self.results / "Species_Tree/SpeciesTree_rooted_node_labels.txt"
        write(path, LABELLED.replace(":10", ":1").replace(":5", ":0.5"))
        self.assertEqual(self.cli("after", "--no-require-diamond").returncode, 0)
        def values(folder):
            with (self.root / folder / "summary.tsv").open() as f:
                return [(r["node"], r["adi_raw"], r["recommended"]) for r in csv.DictReader(f, delimiter="\t")]
        self.assertEqual(values("before"), values("after"))

    def test_equal_internal_lengths_are_rejected_even_with_variable_tips(self):
        path = self.results / "Species_Tree/SpeciesTree_rooted_node_labels.txt"
        equal = LABELLED.replace(":10", ":5").replace("Taxon_A:5", "Taxon_A:2")
        write(path, equal)
        write(path.with_name("SpeciesTree_rooted.txt"), equal)
        run = self.cli("equal", "--no-require-diamond")
        self.assertEqual(run.returncode, 1)
        self.assertIn("internal branch lengths are equal", run.stderr)
        self.assertFalse((self.root / "equal/summary.tsv").exists())

    def test_unlabelled_fallback_maps_lengths_by_clade(self):
        path = self.results / "Species_Tree/SpeciesTree_rooted_node_labels.txt"
        write(path, LABELLED.replace(":10", ":5"))
        alternate = LABELLED.replace("Taxon_A:5,Taxon_B:5", "Taxon_B:5,Taxon_A:5")
        for node in range(7):
            alternate = alternate.replace(f"N{node}", "")
        write(path.with_name("SpeciesTree_rooted.txt"), alternate)
        run = self.cli("alternate", "--no-require-diamond")
        self.assertEqual(run.returncode, 0, run.stderr)
        saved = SpeciesTree(self.root / "alternate/work/trees/species_tree.nwk", SPECIES)
        self.assertEqual(saved.clades["N1"].branch_length, 10.)
        self.assertEqual(saved.clades["N2"].branch_length, 5.)

    def test_auto_chromosomes_require_evidence(self):
        path = self.root / "gff/Taxon_B.longest.gff3"
        content = path.read_text().replace("chr1", "NC_000001.1")
        write(path, content)
        run = self.cli("ambiguous", "--no-require-diamond")
        self.assertEqual(run.returncode, 1)
        self.assertIn("--chromosome-info", run.stderr)
        region = "NC_000001.1\ttest\tregion\t1\t999999\t.\t+\t.\tgenome=chromosome;chromosome=1\n"
        write(path, region + content)
        run = self.cli("region", "--no-require-diamond")
        self.assertEqual(run.returncode, 0, run.stderr)
        mapping = self.root / "region/work/inputs/inferred_chromosomes.tsv"
        self.assertIn("Taxon_B\tNC_000001.1\t1", mapping.read_text())

    def test_end_to_end_pairs_and_filters(self):
        for out, flags in (("default_coords", ()), ("all_coords", ("--no-cross-replicon",))):
            r = self.cli(out, "--no-require-diamond", *flags)
            self.assertEqual(r.returncode, 0, r.stderr)
            target = self.root / out
            with open(target / "work/branches/branch_counts.tsv", newline="") as f:
                counts = {x["node"]: x for x in csv.DictReader(f, delimiter="\t")}
            n = 14 if not flags else 15
            self.assertEqual(int(counts["N1"]["family_species_pairs"]), n * 4)
            self.assertEqual(float(counts["N1"]["mean_families_per_pair"]), n)
            with gzip.open(target / "work/branches/pairs/N1.pairs.tsv.gz", "rt") as f:
                pairs = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(pairs), n * 4)
            self.assertEqual({p["species"] for p in pairs}, set(CLADES["N1"]))
            self.assertEqual({p["used_in_adi"] for p in pairs}, {"1"})
            with open(target / "summary.tsv", newline="") as f:
                summary = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(summary), 6)
            self.assertEqual(max(float(s["adi_percent"]) for s in summary), 100.)
            self.assertEqual(min(float(s["adi_percent"]) for s in summary), 0.)
            fence = json.loads((target / "run.json").read_text())["adi"]
            self.assertAlmostEqual(fence["upper_fence"], fence["q3"] + 1.5*fence["iqr"])
            for s in summary:
                self.assertEqual(s["recommended"] == "yes", float(s["adi_raw"]) > fence["upper_fence"])

    def test_reused_results_names_are_strict(self):
        tree = self.results / "Species_Tree/SpeciesTree_rooted_node_labels.txt"
        write(tree, LABELLED.replace("Taxon_A", "Taxon_Z"))
        r = self.cli("bad", "--no-require-diamond")
        self.assertEqual(r.returncode, 1, r.stderr)
        self.assertIn("Species names differ", r.stderr)
        self.assertEqual(json.loads((self.root / "bad/run.json").read_text())["status"], "failed")

    def test_branch_length_normalizes_density(self):
        baseline = self.cli("base", "--no-require-diamond")
        self.assertEqual(baseline.returncode, 0, baseline.stderr)
        write(self.results / "Species_Tree/SpeciesTree_rooted_node_labels.txt", LABELLED.replace("N1:10", "N1:20"))
        changed = self.cli("longer", "--no-require-diamond")
        self.assertEqual(changed.returncode, 0, changed.stderr)

        def densities(folder):
            with (self.root / folder / "summary.tsv").open() as stream:
                return {row["node"]: float(row["density_median"])
                        for row in csv.DictReader(stream, delimiter="\t")}

        before, after = densities("base"), densities("longer")
        self.assertGreater(before["N1"], 0)
        self.assertAlmostEqual(before["N1"], 2 * after["N1"])
        self.assertEqual(before["N2"], after["N2"])

    def test_chromosome_list_can_join_scaffolds(self):
        mapping = self.root / "chromosomes.tsv"
        write(mapping, "species\tseqid\tchromosome\n" + "".join(
            f"{species}\tchr{i}\tone\n" for species in SPECIES for i in (1, 2)))
        run = self.cli("map", "--no-require-diamond", "-c", str(mapping))
        self.assertEqual(run.returncode, 0, run.stderr)
        with gzip.open(self.root / "map/work/branches/pairs/N1.pairs.tsv.gz", "rt") as stream:
            self.assertEqual(list(csv.DictReader(stream, delimiter="\t")), [])

    def test_constant_percentage_and_above_scale_fence(self):
        self.assertEqual(percent_value(0.75, 0.75, 0.75), 0.)
        self.assertEqual(percent_value(2., 0., 1.), 200.)


if __name__ == "__main__":
    unittest.main()
