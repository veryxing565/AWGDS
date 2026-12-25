"""Chromosome pairing, consistent phasing and reporting tests."""
import csv
from io import StringIO
from itertools import combinations, permutations
from pathlib import Path
import random
from tempfile import TemporaryDirectory
import unittest

from awgds.multiplicity import SharedPatterns, largest_group
from awgds.plotting import phase_support, chromosome_links
from awgds.wgd import SHARED_FIELDS, LINK_FIELDS


def pair(a, b, c, d, chrom="X", left="L", ref="O", swap=0, count=5):
    return ("N", ref, chrom, left, a, b, "R", c, d, count, count, swap, "ids", 1, 0)


def complete(n, **kwargs):
    return [pair(f"a{i}", f"a{j}", f"b{i}", f"b{j}", **kwargs)
            for i, j in combinations(range(n), 2)]


def run(rows, detected=True):
    collector = SharedPatterns()
    for row in rows:
        collector.add(row)
    stream = StringIO()
    writer = csv.writer(stream, delimiter="\t")
    writer.writerow(SHARED_FIELDS)
    summary = collector.publish(writer, detected)
    return summary, stream.getvalue()


class PatternTests(unittest.TestCase):
    def test_complete_groups(self):
        for n in range(2, 7):
            rows = complete(n)
            summary, data = run(rows + rows)
            self.assertEqual(summary, dict(shared_multiplicity=f"1:{n}", multiplicity_support=1))
            self.assertEqual(len(data.splitlines()), 1 + len(rows))

    def test_swapped_alignment(self):
        rows = complete(3)
        rows[0] = pair("a0", "a1", "b1", "b0", swap=1)
        self.assertEqual(run(rows)[0]["shared_multiplicity"], "1:3")

    def test_conflicts(self):
        for replacement in [[], [pair("a0","a1","b0","b1",swap=1)],
                            complete(3, left="other")[:1], complete(3, chrom="Y")[:1],
                            complete(3, ref="O2")[:1]]:
            self.assertEqual(run(complete(3)[1:] + replacement)[0]["shared_multiplicity"], "1:2")

    def test_no_repeated_target(self):
        rows = [pair("a","b","x","y"),pair("a","c","x","y"),pair("b","c","y","y")]
        self.assertEqual(run(rows)[0]["shared_multiplicity"], "1:2")

    def test_support_in_one_trio(self):
        rows = complete(3) + complete(3, chrom="Y") + complete(2, chrom="Z") + complete(3, ref="other")
        self.assertEqual(run(rows)[0], dict(shared_multiplicity="1:3", multiplicity_support=2))
        self.assertEqual(run(rows)[0], run(reversed(rows))[0])
        self.assertEqual(run(rows, False)[0], {})
        self.assertEqual(run([])[0], {})

    def test_plot_expands_all_three_without_unrelated_fourth(self):
        with TemporaryDirectory() as folder:
            shared = Path(folder) / "shared"
            links = Path(folder) / "links"
            shared.write_text(run(complete(3))[1])
            selected = phase_support(shared, {"N"}, 3)["N"]
            with links.open("w") as f:
                writer = csv.DictWriter(f, LINK_FIELDS, delimiter="\t")
                writer.writeheader()
                for side, target, prefix in [("left","L","a"),("right","R","b")]:
                    for a, b in combinations(range(4), 2):
                        writer.writerow(dict(node="N", reference="O", reference_chromosome="X",
                            target=target, daughter_side=side, significant=1,
                            target_chromosome_1=prefix+str(a), target_chromosome_2=prefix+str(b)))
            drawn = chromosome_links(links, {"N": next(iter(selected.items()))})["N"]
            self.assertEqual(sum(v == 2 for v in drawn.values()), 6)
            self.assertEqual(sum(v == 1 for v in drawn.values()), 2)

    def test_legacy(self):
        with TemporaryDirectory() as folder:
            p = Path(folder) / "shared"
            with p.open("w") as f:
                csv.writer(f, delimiter="\t").writerows([SHARED_FIELDS[:-1], *complete(2)])
            self.assertEqual(phase_support(p, {"N"}, 3)["N"]["O","L","R"]["X"][0].size, 0)

    def test_brute_force(self):
        rng = random.Random(24)
        vertices = [(i,j) for i in range(4) for j in range(4)]
        for _ in range(100):
            edges = { (u,v): pair(*u,*v) for u,v in combinations(vertices,2)
                     if u[0]!=v[0] and u[1]!=v[1] and rng.random()<0.35 }
            expected = 0
            for n in range(2,5):
                if any(all(e in edges for e in combinations(zip(left,right),2))
                       for left in combinations(range(4),n) for right in permutations(range(4),n)):
                    expected = n
            self.assertEqual(largest_group(edges)[0], expected)
