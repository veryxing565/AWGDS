"""Prepare saved AWGDS results for the independent R graphics command."""

from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import product
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from .cli_help import CommandParser
from .io import InputError, SPECIES_NAME, executable, open_text, read_table, tsv_writer
from .orthology import TREE_FILE, find_results
from .phylogeny import SpeciesTree, natural
from .report import ASSESSMENTS, CORE_FIELDS, EVIDENCE_FIELDS, RunPaths
from .wgd import LINK_FIELDS, SHARED_FIELDS, compare_link_to_ancestors


class FigureUnavailable(InputError):
    """A completed run did not produce the inputs for this figure."""


@dataclass(frozen=True)
class PhaseMatch:
    left_pair: frozenset[str]
    right_pair: frozenset[str]
    families: int
    independent: bool | None = None
    size: int = 0
    swapped: bool = False


def parser():
    p = CommandParser(prog="awgds plot", usage="%(prog)s ORTHOFINDER AWGDS",
                      description="Draw the rooted OrthoFinder tree and supported chromosome panels in AWGDS/figures/.")
    required = p.add_argument_group("Required directories")
    required.add_argument("orthofinder", type=Path, metavar="ORTHOFINDER", help="same OrthoFinder results as the scan")
    required.add_argument("run", type=Path, metavar="AWGDS", help="AWGDS output containing summary.tsv")
    p.general_options()
    return p


def load_results(folder, summary):
    fields = ("node", "parent", "branch_length", "left_species", "right_species", "adi_raw",
              "recommended", "wgd_result", "wgd_diagnostic")
    with open_text(summary) as f:
        compact = f.readline().startswith("branch\t")
    scores = {}
    for row in read_table(summary, CORE_FIELDS if compact else fields):
        if compact:
            assessment = row["WGD_assessment"].split(" (")[0]
            row.update(node=row["branch"], adi_raw=row["ADI"],
                       recommended="no" if row["WGD_assessment"] in
                       (ASSESSMENTS["adi_not_scored"], ASSESSMENTS["adi_below_threshold"]) else "yes",
                       wgd_result="detected" if assessment == "Candidate WGD" else "NA")
        node = row["node"]
        if node in scores:
            raise InputError(f"{summary}: duplicate branch {node}.")
        scores[node] = row
    if not scores:
        raise InputError(f"{summary}: no branches to plot.")
    path = folder / TREE_FILE
    if not path.is_file():
        path = find_results(folder) / TREE_FILE
    tree = SpeciesTree(path, None)
    tree.substitution_lengths()
    if set(scores) != set(tree.scored):
        raise InputError("The OrthoFinder and AWGDS directories contain different branch IDs.")
    for node, row in scores.items():
        branch = tree.branches[node]
        if compact:
            children = row["daughter_clades"].split(",")
            actual = [tree.names[x] for x in tree.clades[node].clades]
            if sorted(children) != sorted(actual):
                raise InputError(f"OrthoFinder tree and AWGDS summary disagree at {node}.")
            row.update(parent=branch.parent, left_species=",".join(sorted(tree.descendants[children[0]])),
                       right_species=",".join(sorted(tree.descendants[children[1]])))
        sides = {frozenset(row[key].split(",")) for key in ("left_species", "right_species")}
        if (row["parent"] != branch.parent or sides != {frozenset(branch.left), frozenset(branch.right)}
                or not math.isclose(float(row["branch_length"]), tree.clades[node].branch_length, rel_tol=1e-10)):
            raise InputError(f"OrthoFinder tree and AWGDS summary disagree at {node}. Check the two directories.")
    return tree, scores


def wgd_detected(row):
    if "wgd_result" in row:
        return row["wgd_result"] == "detected"
    return row.get("wgd_status") == "shared_macrosynteny"


def prepare_tree(stage, tree, scores):
    """Keep the OrthoFinder root and the original association of each score with its edge."""
    with open_text(stage / "tree.tsv", "w") as stream:
        writer = tsv_writer(stream, ("node", "parent", "length", "tip", "label", "kind"))
        for clade in tree.tree.find_clades(order="preorder"):
            node = tree.names[clade]
            length = 0 if node == tree.root else clade.branch_length
            if length is None or not math.isfinite(length) or length < 0:
                raise InputError(f"Cannot draw {node}: missing or invalid OrthoFinder branch length.")
            row = scores.get(node)
            label, kind = "", ""
            if row and (wgd_detected(row) or row["recommended"] == "yes"):
                kind = "wgd" if wgd_detected(row) else "candidate"
                adi = float(row["adi_raw"])
                if not math.isfinite(adi):
                    raise InputError(f"Invalid ADI for {node}.")
                label = f"{node}  ADI {adi:.4g}"
            writer.writerow((node, tree.parent.get(node, ""), length, node if clade.is_terminal() else "",
                             label, kind))
    return {"species_tree": "Species tree with the OrthoFinder root"}


def phase_support(path, nodes, minimum_events):
    """Keep the exact passing pairs reported for each branch and species trio."""
    result = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    selected = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    if path.is_file():
        for row in read_table(path, SHARED_FIELDS[:-3]):
            if row["node"] not in nodes:
                continue
            families = int(row["phase_consistent_families"])
            if row.get("passes", str(int(families >= minimum_events))) != "1":
                continue
            trio = row["reference"], row["left_target"], row["right_target"]
            size = int(row.get("combination_size") or 0)
            table = selected if size >= 2 else result
            table[row["node"]][trio][row["reference_chromosome"]].append(PhaseMatch(
                frozenset((row["left_chromosome_1"], row["left_chromosome_2"])),
                frozenset((row["right_chromosome_1"], row["right_chromosome_2"])),
                families, row["independent"] == "1" if "independent" in row else None, size, row["swap_target_chromosomes"] == "1"))
    result.update(selected)
    return result


def classify_independent_matches(phased, ancestors, profiles):
    """Gate independence on accepted branches, checking archived pairs when needed."""
    for node, parents in ancestors.items():
        evidence = {parent: profiles[parent] for parent in parents}
        for (reference, left, right), chromosomes in phased[node].items():
            for chromosome, matches in chromosomes.items():
                for index, match in enumerate(matches):
                    independent = match.independent
                    if not parents:
                        independent = False
                    elif independent is None:
                        independent = all(compare_link_to_ancestors(
                            evidence, reference, chromosome, species, pair)[1]
                            for species, pair in ((left, match.left_pair), (right, match.right_pair)))
                    matches[index] = replace(match, independent=independent)


def choose_trio(targets, significant, phased, allow_unlinked):
    best, strength = None, None
    for ref, sides in sorted(targets.items()):
        for left, right in product(sorted(sides["left"]), sorted(sides["right"])):
            first, second = significant[ref, left], significant[ref, right]
            if not allow_unlinked and not (first and second):
                continue
            trio = ref, left, right
            support = phased.get(trio, {})
            independent = sum(any(match.independent for match in matches) for matches in support.values())
            key = (independent, len(support),
                   sum(max(match.families for match in matches) for matches in support.values()), len(first & second),
                   min(len(first), len(second)), len(first | second),
                   min(sides["left"][left], sides["right"][right]))
            if strength is None or key > strength:
                best, strength = trio, key
    return best


def chromosome_links(path, selected):
    """Expand each tested one-to-two association to two connections for its branch."""
    links = {node: {} for node in selected}
    for row in read_table(path, LINK_FIELDS):
        node = row["node"]
        if node not in selected:
            continue
        (ref, left, right), phased = selected[node]
        side, target = row["daughter_side"], row["target"]
        if row["reference"] != ref or (side, target) not in (("left", left), ("right", right)):
            continue
        if row["significant"] != "1":
            continue
        reference = row["reference_chromosome"]
        pair = frozenset((row["target_chromosome_1"], row["target_chromosome_2"]))
        level = max((3 if match.independent else 2
                     for match in phased.get(reference, ())
                     if pair == (match.left_pair if side == "left" else match.right_pair)), default=1)
        for chromosome in pair:
            key = side, reference, chromosome
            links[node][key] = max(links[node].get(key, 0), level)
    return links


def select_panels(paths, scores):
    links = paths.root / "chromosome_correspondences.tsv"
    shared_path = paths.root / "shared_chromosome_correspondences.tsv"
    if not links.exists():
        links = paths.chromosome_table("links")
        shared_path = paths.chromosome_table("shared")
    if not links.is_file() or not shared_path.is_file():
        if any(wgd_detected(row) for row in scores.values()):
            raise InputError("Chromosome evidence files are missing for a supported WGD branch.")
        return {}
    ranked = sorted(scores, key=lambda n: -float(scores[n]["adi_raw"])
                    if scores[n]["recommended"] == "yes" else math.inf)
    wgd_nodes = [node for node in ranked if wgd_detected(scores[node])]
    order = wgd_nodes or ranked
    nodes = set(order)
    if any(not SPECIES_NAME.fullmatch(node) for node in nodes):
        raise InputError("Chromosome figure branch names must use letters, digits, underscores or hyphens.")
    targets = defaultdict(lambda: defaultdict(lambda: {"left": {}, "right": {}}))
    ancestors = {node: tuple(parent for parent in scores[node].get("wgd_ancestor_nodes", "").split(",")
                            if parent in wgd_nodes) if node in wgd_nodes else () for node in nodes}
    ancestor_nodes = {parent for parents in ancestors.values() for parent in parents}
    phased = phase_support(shared_path, nodes | ancestor_nodes, 3)
    ancestor_references = {node: {(trio[0], chromosome) for trio, matches in phased[node].items()
                                  for chromosome in matches} for node in ancestor_nodes}
    profiles = defaultdict(lambda: defaultdict(set))
    significant = defaultdict(lambda: defaultdict(set))
    tests = paths.chromosome_table("tests")
    anchors = {}
    if tests.is_file():
        anchors = {(r["node"], r["reference"], r["target"]): r["anchored_families"]
                   for r in read_table(tests, ("node", "reference", "target", "anchored_families"))}
    for row in read_table(links, LINK_FIELDS):
        if row["significant"] != "1":
            continue
        node, reference, target, chromosome = (row[k] for k in ("node", "reference", "target", "reference_chromosome"))
        if node in nodes:
            side = row["daughter_side"]
            if side not in ("left", "right") or target not in scores[node][side + "_species"].split(","):
                raise InputError(f"Inconsistent species or daughter side in {links}: {node}, {target}.")
            targets[node][reference][side][target] = int(
                row.get("anchored_families") or anchors.get((node, reference, target), 0))
            significant[node][reference, target].add(chromosome)
        if (reference, chromosome) in ancestor_references.get(node, ()):
            profiles[node][reference, target, chromosome].add(
                frozenset((row["target_chromosome_1"], row["target_chromosome_2"])))
    classify_independent_matches(phased, ancestors, profiles)
    selected = {}
    for node in order:
        trio = choose_trio(targets[node], significant[node], phased[node], False)
        if trio is not None:
            selected[node] = (trio, phased[node].get(trio, {}))
            if not wgd_nodes:
                break
        elif wgd_nodes:
            raise InputError(f"Missing two-sided chromosome evidence for supported branch {node}.")
    return selected


def write_evidence(paths, selected, output):
    """Join the two significant pairs in the orientation supported by shared events."""
    import json
    links = defaultdict(dict)
    for r in read_table(paths.chromosome_table("links"), LINK_FIELDS):
        node = r["node"]
        if node not in selected or r["significant"] != "1":
            continue
        ref, left, right = selected[node][0]
        side = r["daughter_side"]
        if ref != r["reference"] or r["target"] != (left if side == "left" else right):
            continue
        pair = (r["target_chromosome_1"], r["target_chromosome_2"])
        links[node, r["reference_chromosome"]][side, pair] = r["max_adjusted_p"]

    with open_text(output, "w") as stream:
        writer = tsv_writer(stream, EVIDENCE_FIELDS)
        for node, chrom in sorted(links, key=lambda k: (natural(k[0]), natural(k[1]))):
            values = links[node, chrom]
            (ref, left, right), phased = selected[node]
            used = set()

            def emit(a, b, match=None):
                cells = [node, ref, chrom]
                for side, target, pair in (("left", left, a), ("right", right, b)):
                    if not pair:
                        cells.extend((target, "NA", "NA"))
                        continue
                    key = side, tuple(sorted(pair))
                    used.add(key)
                    label = json.dumps(pair, ensure_ascii=False) if any("," in c or "[" in c for c in pair) else ",".join(pair)
                    cells.extend((target, label, values[key]))
                size = match.size if match else 0
                writer.writerow((*cells, match.families if match else "NA", f"1:{size}" if size else "NA"))

            for match in phased.get(chrom, ()):
                emit(sorted(match.left_pair), sorted(match.right_pair, reverse=match.swapped), match)
            for side, pair in values:
                if (side, pair) not in used:
                    emit(pair, None) if side == "left" else emit(None, pair)


def load_evidence(path, scores):
    """Read the panel directly, retaining links without cross-clade support."""
    import json
    selected, connections = {}, defaultdict(dict)
    expected = {n for n, r in scores.items() if r["outgroup"] != "NA" or wgd_detected(r)}
    if not path.exists() and not expected:
        return selected, connections
    for r in read_table(path, EVIDENCE_FIELDS):
        node, chrom = r["branch"], r["outgroup_chromosome"]
        trio = r["outgroup"], r["ingroup_1"], r["ingroup_2"]
        if node not in expected or trio[0] != scores[node]["outgroup"]:
            raise InputError(f"Unexpected branch or outgroup in {path}: {node}")
        chosen, phased = selected.setdefault(node, (trio, defaultdict(list)))
        if chosen != trio:
            raise InputError(f"Inconsistent species in {path}: {node}")
        shared = r["shared_orthogroups"] != "NA"
        independent = scores[node]["WGD_assessment"] == ASSESSMENTS["independent_threshold_met"]
        level = (3 if independent else 2) if shared else 1
        pairs = []
        for i, side in enumerate(("left", "right"), 1):
            if trio[i] not in scores[node][side + "_species"].split(","):
                raise InputError(f"Incorrect daughter clade in {path}: {trio[i]}")
            label = r[f"chromosome_pair_{i}"]
            if label == "NA" and not shared:
                continue
            pair = json.loads(label) if label.startswith("[") else label.split(",")
            if len(pair) != 2 or len(set(pair)) != 2:
                raise InputError(f"Invalid chromosome pair in {path}: {label}")
            pairs.append(frozenset(pair))
            for c in pair:
                key = (side, chrom, c)
                connections[node][key] = max(level, connections[node].get(key, 0))
        if shared:
            ratio = r["chromosome_correspondence"]
            size = 0 if ratio == "NA" else int(ratio.removeprefix("1:"))
            phased[chrom].append(PhaseMatch(*pairs, int(r["shared_orthogroups"]), independent, size))
    if set(selected) != expected:
        raise InputError(f"Missing chromosome evidence in {path}")
    for node, (_, groups) in selected.items():
        if not wgd_detected(scores[node]):
            continue
        sizes = []
        for chrom, matches in groups.items():
            n = matches[0].size
            if n < 2 or any(m.size != n for m in matches):
                raise InputError(f"Inconsistent chromosome correspondence at {node}, {chrom}.")
            for pairs in ([m.left_pair for m in matches], [m.right_pair for m in matches]):
                if len(set(pairs)) != n*(n-1)//2 or len(set().union(*pairs)) != n:
                    raise InputError(f"Incomplete chromosome correspondence at {node}, {chrom}.")
            sizes.append(n)
        if (not sizes or f"1:{max(sizes)}" != scores[node]["chromosome_correspondence"]
                or str(sizes.count(max(sizes))) != scores[node]["supporting_outgroup_chromosomes"]):
            raise InputError(f"Chromosome evidence disagrees with the summary at {node}.")
    return selected, connections


def prepare_chromosomes(stage, paths, scores):
    if any("WGD_assessment" in r for r in scores.values()):
        selected, connections = load_evidence(paths.root / "chromosome_correspondences.tsv", scores)
    else:
        selected = select_panels(paths, scores)
        links = paths.root / "chromosome_correspondences.tsv"
        if not links.exists():
            links = paths.chromosome_table("links")
        connections = chromosome_links(links, selected) if selected else {}
    species_names = {species for trio, _ in selected.values() for species in trio}
    labels = {species: species for species in species_names}
    messages = {}
    for node, (trio, shared) in selected.items():
        name = f"chromosome_correspondence_{node}"
        messages[name] = write_chromosome_panel(stage / name, node, trio, shared, connections[node], labels, {})
    return messages


def write_chromosome_panel(folder, node, trio, phased, connections, labels, mapped):
    ref, left, right = trio
    rows = (("left", left), ("reference", ref), ("right", right))
    groups = {side: set(mapped.get(species, ())) for side, species in rows}
    for side, ref_chr, target_chr in connections:
        groups["reference"].add(ref_chr)
        groups[side].add(target_chr)
    if not all(groups.values()):
        raise FigureUnavailable("No drawable chromosome rows.")

    levels = {side: defaultdict(int) for side in groups}
    for (side, ref_chr, target_chr), level in connections.items():
        levels["reference"][ref_chr] = max(levels["reference"][ref_chr], level)
        levels[side][target_chr] = max(levels[side][target_chr], level)
    folder.mkdir()
    with open_text(folder / "chromosomes.tsv", "w") as f:
        out = tsv_writer(f, ("row", "genome_label", "chromosome", "level", "pattern"))
        for side, species in rows:
            for chrom in sorted(groups[side], key=natural):
                matches = phased.get(chrom, ()) if side == "reference" else ()
                n = max((m.size for m in matches), default=0)
                out.writerow((side, labels[species], chrom, levels[side][chrom], f"1:{n}" if n else ""))
    with open_text(folder / "links.tsv", "w") as f:
        tsv_writer(f, ("side", "ref", "target", "level")).writerows((*key, level)
                for key, level in sorted(connections.items()))
    return (f"Chromosome panel: {node}, {left} / {ref} / {right}; "
            f"{len(phased)} reference chromosome(s) with recorded cross-daughter phase support")


def publish_figures(root, files):
    output = root / "figures"
    output.mkdir(exist_ok=True)
    lock = output / ".publish"
    try:
        lock.mkdir()
    except FileExistsError as exc:
        raise InputError(f"Another figure export is publishing to {output}.") from exc
    original, written = {}, []
    try:
        for file in files:
            dest = output / file.name
            if dest.exists():
                original[dest] = file.with_name(".previous_" + file.name)
                shutil.copy2(dest, original[dest])
        for file in files:
            dest = output / file.name
            file.replace(dest)
            written.append(dest)
    except BaseException:
        for dest in reversed(written):
            if dest in original:
                original[dest].replace(dest)
            else:
                dest.unlink()
        raise
    finally:
        lock.rmdir()
    return output


def plot_main(argv):
    p = parser()
    opts = p.parse_args(argv)
    try:
        paths = RunPaths(opts.run.expanduser().resolve())
        tree, scores = load_results(opts.orthofinder.expanduser().resolve(), paths.summary)
        rscript = executable("Rscript")
        with TemporaryDirectory(prefix=".awgds-plot-", dir=paths.root) as scratch:
            stage = Path(scratch)
            messages = prepare_tree(stage, tree, scores)
            messages.update(prepare_chromosomes(stage, paths, scores))
            renderer = Path(__file__).with_name("figures.R")
            process = subprocess.run([rscript, "--vanilla", str(renderer), str(stage), *messages],
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
            # Some builds print a font cache notice without a trailing newline.
            notice = ("systemfonts and textshaping have been compiled with different versions of Freetype. "
                      "Because of this, textshaping will not use the font cache provided by systemfonts")
            diagnostics = process.stdout if process.returncode else process.stdout.replace(notice, "")
            if diagnostics.strip():
                print(diagnostics.rstrip(), file=sys.stderr)
            process.check_returncode()
            filenames = [stage / f"{name}.{suffix}" for name in messages for suffix in ("svg", "pdf")]
            if not all(file.is_file() and file.stat().st_size for file in filenames):
                raise InputError("R did not produce both requested vector formats.")
            output = publish_figures(paths.root, filenames)
        print(f"Figures: {output}")
        return 0
    except KeyboardInterrupt:
        return 130
    except (InputError, OSError, ValueError, subprocess.CalledProcessError) as exc:
        print(f"awgds plot: error: {exc}", file=sys.stderr)
        return 1
