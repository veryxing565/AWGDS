"""Read rooted species trees and map branch lengths by clade."""

from dataclasses import dataclass
from io import StringIO
import math
import re

import numpy as np
from Bio import Phylo

from .io import InputError, LOG, SPECIES_NAME, open_text, same_names

@dataclass(frozen=True)
class Branch:
    name: str
    parent: str
    left: tuple
    right: tuple


@dataclass
class BranchLengths:
    name: str
    values: np.ndarray
    unit: str
    source: str


def read_newick(raw):
    try:
        return Phylo.read(StringIO(raw), "newick")
    except (ValueError, TypeError, IndexError) as exc:
        raise InputError(f"Invalid Newick tree: {exc}") from exc


def match_text(path):
    with open_text(path) as f:
        return f.read()


def parse_tree_file(path):
    raw = match_text(path).strip()
    if raw.upper().startswith("#NEXUS"):
        if re.search(r"\bTRANSLATE\b", raw, flags=re.I):
            try:
                return Phylo.read(StringIO(raw), "nexus")
            except (ValueError, TypeError, IndexError) as exc:
                raise InputError(f"{path}: cannot parse the NEXUS tree: {exc}") from exc
        lines = re.findall(r"^\s*(?:UTREE|TREE)\s+[^=\n]+\s*=\s*(.*?;)", raw,
                           re.MULTILINE | re.IGNORECASE | re.DOTALL)
        if len(lines) != 1:
            raise InputError(f"{path}: expected one NEXUS tree. Provide one species tree.")
        raw = lines[0]
    else:
        raw = re.sub(r"^\s*\d+\s+\d+\s*(?:\r?\n)", "", raw, count=1)
    return read_newick(raw)


def node_name(clade):
    if clade.name is not None:
        return str(clade.name).strip("'\"")
    if clade.confidence is not None and float(clade.confidence).is_integer():
        return str(int(clade.confidence))
    return ""


def childsets(tree, taxa=None):
    selected = None if taxa is None else set(taxa)
    sets = {}
    for c in tree.find_clades(order="postorder"):
        if c.is_terminal():
            sets[c] = frozenset([c.name]) if selected is None or c.name in selected else frozenset()
        else:
            sets[c] = frozenset().union(*(sets[x] for x in c.clades))
    return sets


def tip_names(tree):
    names = [c.name for c in tree.get_terminals()]
    if any(not name for name in names) or len(names) != len(set(names)):
        raise InputError("The tree contains unnamed or duplicate tip labels.")
    return set(names)


class SpeciesTree:
    def __init__(self, filename, species):
        self.tree = parse_tree_file(filename)
        self.path = filename
        self.species = tip_names(self.tree)
        if species is not None:
            same_names(species, self.species, "GFF keys", "OrthoFinder tree tips")
        desc = childsets(self.tree)
        self.names = {c: node_name(c) for c in desc}
        if len(set(self.names.values())) != len(self.names):
            raise InputError(f"{filename}: tree nodes must all have unique labels.")
        for c in self.tree.get_nonterminals():
            if len(c.clades) != 2:
                raise InputError(f"{filename}: {node_name(c) or 'root'} is not bifurcating.")
            if not SPECIES_NAME.fullmatch(self.names[c]):
                raise InputError(f"{filename}: missing or unsafe internal node label {self.names[c]!r}. "
                                 "Use OrthoFinder's SpeciesTree_rooted_node_labels.txt.")
        self.root = self.names[self.tree.root]
        self.parent = {self.names[c]: self.names[p] for p in desc for c in p.clades}
        self.clades = {self.names[c]: c for c in desc}
        self.descendants = {self.names[c]: tips for c, tips in desc.items()}
        self.branches = {
            self.names[c]: Branch(self.names[c], self.parent.get(self.names[c], ""),
                                  tuple(sorted(desc[c.clades[0]])), tuple(sorted(desc[c.clades[1]])))
            for c in self.tree.get_nonterminals()
        }
        self.scored = sorted((b for b in self.branches if b != self.root), key=natural)
        if len(self.scored) < 2:
            raise InputError("At least two non-root internal branches are required.")

    def neighbor_sets(self):
        direct = {b: set() for b in self.scored}
        endpoints = {}
        for b in self.scored:
            endpoints.setdefault(self.parent[b], []).append(b)
            endpoints.setdefault(b, []).append(b)
        for connected in endpoints.values():
            for b in connected:
                direct[b].update(x for x in connected if x != b)
        two = {b: (n | set().union(*(direct[i] for i in n))) - {b} for b, n in direct.items()}
        return direct, two

    def substitution_lengths(self):
        """Validate the OrthoFinder tree, retaining branch names from the labelled file."""
        source = self.path
        try:
            positive_lengths(self.scored, [self.clades[b].branch_length for b in self.scored])
        except InputError as exc:
            source = self.path.with_name("SpeciesTree_rooted.txt")
            if not source.is_file():
                raise
            LOG.info("Checking the second OrthoFinder tree: %s", exc)
            supplied = parse_tree_file(source)
            same_names(self.species, tip_names(supplied), "OrthoFinder tree", str(source))
            if any(len(c.clades) != 2 for c in supplied.get_nonterminals()):
                raise InputError(f"{source}: expected a rooted bifurcating branch tree.")
            projection = project_tree(self, supplied)
            positive_lengths(self.scored, [projection[b].branch_length for b in self.scored])
            for node in self.parent:
                self.clades[node].branch_length = projection[node].branch_length
            LOG.info("Mapped branch lengths by rooted clade from %s", source)
        lengths = [self.clades[b].branch_length for b in self.scored]
        return BranchLengths("orthofinder", np.asarray(lengths, dtype=float),
                             "orthofinder_branch_length", str(source))

    def save(self, destination):
        Phylo.write(self.tree, str(destination), "newick", format_branch_length="%1.17g")


def natural(name):
    return tuple((1, int(part)) if part.isdigit() else (0, part.casefold())
                 for part in re.split(r"(\d+)", name))


def positive_lengths(names, lengths):
    problem = [b for b, t in zip(names, lengths)
               if t is None or not math.isfinite(t) or t <= 0]
    if problem:
        raise InputError(f"Missing or non-positive lengths on internal branches: {', '.join(problem[:12])}. "
                         "Supply completed OrthoFinder results with estimated branch lengths.")
    if all(math.isclose(t, lengths[0], rel_tol=1e-12) for t in lengths):
        raise InputError("All scored internal branch lengths are equal. ADI requires informative "
                         "lengths. Use OrthoFinder results with estimated lengths. A topology-only input may give all ones.")


def project_tree(ref, supplied):
    """Match the two rooted OrthoFinder trees even when sibling order differs."""
    desc = childsets(supplied, ref.species)
    retained = {s: c for c, s in desc.items()
                if s and (c.is_terminal() or sum(bool(desc[x]) for x in c.clades) >= 2)}
    expected = set(ref.descendants.values())
    if set(retained) != expected:
        missing = sorted((x for x in expected if x not in retained), key=lambda x: (len(x), sorted(x)))
        example = ", ".join(sorted(missing[0])[:8]) if missing else "additional internal clades"
        raise InputError("The supplied rooted topology differs from the OrthoFinder topology "
                         f"(example clade: {example}).")
    return {b: retained[s] for b, s in ref.descendants.items()}
