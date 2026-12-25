"""Describe shared chromosome sets without changing branch decisions."""
from collections import defaultdict
from itertools import combinations


def largest_group(edges):
    """Vertices are oriented (left chromosome, right chromosome) matches.

    Every edge carries one previously supported chromosome pair on each
    side. A clique requires a consistent bijection across all pairs.
    """
    neighbors = defaultdict(set)
    for a, b in edges:
        if a[0] != b[0] and a[1] != b[1]:
            neighbors[a].add(b)
            neighbors[b].add(a)
    best, score = (), (0, 0, 0)

    def extend(group, available):
        nonlocal best, score
        if len(group) + len(available) < score[0]:
            return
        if not available and len(group) >= 2:
            rows = tuple(edges[pair] for pair in combinations(group, 2))
            counts = [row[10] for row in rows]
            key = (len(group), min(counts), sum(counts))
            if key > score:
                best, score = rows, key
        for i, v in enumerate(available):
            if len(group) + len(available) - i < score[0]:
                break
            extend(group + (v,), [w for w in available[i+1:] if w in neighbors[v]])

    extend((), sorted(neighbors))
    return score[0], best


class SharedPatterns:
    """Collect passing comparisons before the old best-pair reduction."""
    def __init__(self):
        self.groups = defaultdict(lambda: defaultdict(dict))
        self.original = []

    def add(self, row):
        _, ref, chrom, left, a, b, right, c, d, _, _, swap, *_ = row
        if swap:
            c, d = d, c
        if a == b or c == d:
            return
        edge = tuple(sorted(((a, c), (b, d))))
        self.groups[ref, left, right][chrom][edge] = row

    def publish(self, writer, detected):
        # Keep the old evidence rows, marking only the selected set for
        # plotting. No joining across trios or across reference chromosomes.
        chosen, key = {}, (0, 0, 0, 0)
        for trio in sorted(self.groups) if detected else ():
            groups = [largest_group(edges) for edges in self.groups[trio].values()]
            size = max(n for n, _ in groups)
            support = sum(n == size for n, _ in groups)
            rank = (size, support, len(groups), sum(min(r[10] for r in rows) for _, rows in groups))
            if rank > key:
                key = rank
                chosen = {r: n for n, rows in groups for r in rows}
        for row in self.original:
            writer.writerow((*row, chosen.pop(row, 0)))
        for row, size in chosen.items():
            writer.writerow((*row, size))
        if not key[0]:
            return {}
        return dict(shared_multiplicity=f"1:{key[0]}", multiplicity_support=key[1])
