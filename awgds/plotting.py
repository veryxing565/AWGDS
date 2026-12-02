"""Prepare saved AWGDS results for the independent R graphics command."""

from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import product
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from .cli_help import CommandParser
from .io import InputError, SPECIES_NAME, executable, open_text, read_table, tsv_writer
from .phylogeny import SpeciesTree, UNIT_TO_MYR, dated_edge_lengths, natural, parse_tree_file, tip_names
from .report import RunPaths
from .wgd import LINK_FIELDS, SHARED_FIELDS, TEST_FIELDS, compare_link_to_ancestors


class FigureUnavailable(InputError):
    """A completed run did not produce the inputs for this figure."""


@dataclass(frozen=True)
class PhaseMatch:
    left_pair: frozenset[str]
    right_pair: frozenset[str]
    families: int
    independent: bool | None = None


def parser():
    p = CommandParser(prog="awgds plot", usage="%(prog)s RUN [options]",
        description="Draw editable SVG and PDF figures from saved AWGDS results.",
        examples=("awgds plot results/",
                  "awgds plot results/ --figure chromosomes --node N2",
                  "awgds plot results/ --figure tree --rooting unrooted"))
    required = p.add_argument_group("Required input and output")
    required.add_argument("run", type=Path, metavar="RUN",
                          help="completed AWGDS output directory. Figures are written to RUN/figures/")
    general = p.general_options()
    general.add_argument("--figure", choices=("both", "tree", "chromosomes"), default="both",
                         help="figure type to draw (default: both)")
    general.add_argument("--rscript", metavar="PATH", default="Rscript", help="Rscript executable (requires svglite)")
    tree = p.add_argument_group("Time tree")
    tree.add_argument("--clock", metavar="NAME", help="saved clock name (default: prefer independent rates)")
    tree.add_argument("--rooting", choices=("midpoint", "outgroup", "unrooted", "original"),
                      help="display rooting (default: midpoint, or outgroup when specified)")
    tree.add_argument("--outgroup", metavar="SPECIES", action="append", default=[],
                      help="exact species key, repeat for an outgroup clade")
    tree.add_argument("--source-run", metavar="DIR", type=Path,
                      help="original full run if its path in the validation metadata has moved")
    chromosomes = p.add_argument_group("Chromosome correspondence")
    chromosomes.add_argument("--node", metavar="NODE", help="draw a single chromosome panel for this branch")
    chromosomes.add_argument("--all-chromosomes", action="store_true",
                             help="include archived chromosomes with no significant correspondence")
    chromosomes.add_argument("--genome-labels", metavar="TSV", type=Path,
                             help="override display names with species and genome_id columns")
    return p


def completed_run(path):
    try:
        with open_text(path / "run.json") as stream:
            report = json.load(stream)
    except (OSError, ValueError) as exc:
        raise InputError(f"{path}: expected a readable AWGDS run.json.") from exc
    if not isinstance(report, dict) or report.get("status") != "completed":
        raise InputError(f"{path}: plotting requires a completed AWGDS run.")
    return RunPaths.from_manifest(path, report), report


def dating_source(paths, report, override):
    if report.get("mode") != "validate":
        if override is not None:
            raise InputError("--source-run applies to output from awgds validate.")
        return paths, report
    recorded = report.get("source_run")
    location = (override.expanduser().resolve() if override is not None else
                paths.root / Path(recorded).expanduser() if recorded else None)
    if location is None or not (location / "run.json").is_file():
        raise FigureUnavailable("Original dating run unavailable. Provide --source-run DIR.")
    source, manifest = completed_run(location.resolve())
    if manifest.get("mode") == "validate":
        raise InputError("--source-run must identify the original full analysis.")
    return source, manifest


def independent_clock(name):
    return bool(re.fullmatch(r"(?:independent(?:[_-](?:rates|clock))?|ir|clock[_-]?2(?:_chain\d+(?:_attempt\d+)?)?)",
                             name.casefold()))


def saved_clock(report, requested):
    clocks = [clock for clock in report.get("clocks", []) if clock.get("length_unit") == "Myr"]
    if not clocks:
        raise FigureUnavailable("The run has no saved time-calibrated clock.")
    if requested:
        clock = next((clock for clock in clocks if clock["name"] == requested), None)
        if clock is None:
            raise InputError(f"Unknown dated clock {requested!r}. Available: "
                             + ", ".join(clock["name"] for clock in clocks))
        return clock
    return next((clock for clock in clocks if independent_clock(clock["name"])), clocks[0])


def archived_trees(paths, report, clock):
    name = clock["name"]
    imported = report.get("preserved_clock_inputs", {}).get(name)
    if imported:
        source = paths.root / imported["tree_or_report"]
        unit = imported["input_unit"]
        if unit not in UNIT_TO_MYR:
            raise InputError(f"Unknown input time unit {unit!r} for clock {name!r}.")
        if not source.is_file():
            raise FigureUnavailable(f"The archived time tree for {name!r} is missing: {source}")
        return [source], unit

    work = paths.trees / "mcmctree"
    attempts = work / "sampling_attempts.tsv"
    if attempts.is_file():
        accepted = [row for row in read_table(attempts, ("clock", "status", "chain_1", "chain_2"))
                    if row["clock"] == name and row["status"] == "passed"]
        if not accepted:
            raise FigureUnavailable(f"No accepted MCMCtree attempt for clock {name!r}.")
        chains = [work / accepted[-1][key] for key in ("chain_1", "chain_2")]
        candidates = [chain / ("FigTree.tre" if (chain / "FigTree.tre").is_file() else "mcmctree.out")
                      for chain in chains]
    else:
        # Older automatic runs record the report path and trace paths in the clock entry.
        reports = re.split(r";\s+", clock.get("source", ""))
        candidates = [work / Path(raw.replace("\\", "/")).parent.name / "FigTree.tre"
                      for raw in reports if raw.endswith(("mcmctree.out", "mcmc.txt"))]
        candidates = list(dict.fromkeys(candidates))
    files = [path for path in candidates if path.is_file()]
    if not files:
        raise FigureUnavailable(f"No archived MCMCtree chronogram for clock {name!r}.")
    return files, "100Myr"


def tree_graph(tree, lengths):
    graph = {node: [] for node in tree.clades}
    for child, parent in tree.parent.items():
        length = lengths[child]
        graph[parent].append((child, length, child))
        graph[child].append((parent, length, child))
    return graph


def walk(graph, start):
    """Return a traversal with parents, original edge IDs and cumulative distances."""
    parents, depths = {}, {start: 0.0}
    pending = [(start, "", 0.0, "")]
    while pending:
        node, parent, length, edge = pending.pop()
        parents[node] = (parent, length, edge)
        if parent:
            depths[node] = depths[parent] + length
        pending.extend((child, node, distance, key) for child, distance, key in reversed(graph[node])
                       if child != parent)
    return parents, depths


def split_edge(graph, a, b, offset):
    _, length, edge = next(item for item in graph[a] if item[0] == b)
    tolerance = 1e-10 * max(1.0, length)
    if offset <= tolerance:
        return a
    if length - offset <= tolerance:
        return b
    root = "@plot_root"
    graph[a] = [item for item in graph[a] if item[0] != b] + [(root, offset, edge)]
    graph[b] = [item for item in graph[b] if item[0] != a] + [(root, length - offset, edge)]
    graph[root] = [(a, offset, edge), (b, length - offset, edge)]
    return root


def display_root(tree, graph, mode, outgroup):
    if mode in {"original", "unrooted"}:
        return tree.root
    if mode == "outgroup":
        unknown = outgroup - tree.species
        if unknown or outgroup == tree.species:
            raise InputError("Outgroup must be a proper subset of the tree tips. "
                             f"Unknown species: {', '.join(sorted(unknown)) or 'none'}.")
        out, inside = next(((node, parent) for node, parent in tree.parent.items()
                            if tree.descendants[node] == outgroup), (None, None))
        if out is None:
            inside, out = next(((node, parent) for node, parent in tree.parent.items()
                                if tree.species - tree.descendants[node] == outgroup), (None, None))
        if out is None:
            raise InputError("The selected outgroup must be separated by one edge of the species tree.")
        if tree.root in (out, inside):
            return tree.root
        distance = next(length for neighbor, length, _ in graph[out] if neighbor == inside)
        if distance == 0:
            raise InputError("The selected outgroup has a zero-length stem; choose another rooting.")
        return split_edge(graph, out, inside, distance / 2)

    # The midpoint of a longest tip-to-tip path is the midpoint root.
    _, depths = walk(graph, tree.root)
    tips = sorted(tree.species)
    heights = [depths[tip] for tip in tips]
    # Rounded MCMCtree branch lengths can displace the midpoint by a tiny
    # fraction of a branch. Keep an already ultrametric root at that precision.
    if max(heights) - min(heights) <= max(1e-7, max(heights) * 1e-6):
        return tree.root
    start = max(tips, key=depths.get)
    parents, depths = walk(graph, start)
    end = max(tips, key=depths.get)
    midpoint = depths[end] / 2
    node = end
    while parents[node][0]:
        parent = parents[node][0]
        if depths[parent] <= midpoint <= depths[node]:
            return split_edge(graph, parent, node, midpoint - depths[parent])
        node = parent
    return tree.root


def age_interval(older, younger):
    for precision in range(4, 10):
        a, b = (f"{v:.{precision}g}" for v in (older, younger))
        if a != b:
            break
    return f"{b}-{a} Ma"


def wgd_detected(row):
    if "wgd_result" in row:
        return row["wgd_result"] == "detected"
    return row.get("wgd_status") == "shared_macrosynteny"


def prepare_tree(stage, paths, report, scores, opts):
    source, metadata = dating_source(paths, report, opts.source_run)
    clock = saved_clock(metadata, opts.clock)
    files, unit = archived_trees(source, metadata, clock)
    if not source.species_tree.is_file():
        raise FigureUnavailable(f"Labelled analysis tree is missing: {source.species_tree}")
    taxa = ({row["species"] for row in read_table(paths.input_files, ("species",))}
            if paths.input_files.is_file() else tip_names(parse_tree_file(source.species_tree)))
    tree = SpeciesTree(source.species_tree, taxa)
    if not set(scores) <= set(tree.scored):
        raise InputError("The supplied analysis tree and summary have different branch labels.")
    for node, score in scores.items():
        if score.get("parent", tree.parent[node]) != tree.parent[node]:
            raise InputError(f"The supplied analysis tree and summary disagree at {node}.")
    projected = [dated_edge_lengths(tree, file, unit) for file in files]
    lengths = {node: math.fsum(edges[node] for edges in projected) / len(projected)
               for node in tree.parent}
    graph = tree_graph(tree, lengths)
    _, original_depth = walk(graph, tree.root)
    root_age = max(original_depth[tip] for tip in taxa)
    root = display_root(tree, graph, opts.rooting, set(opts.outgroup))
    parents, depth = walk(graph, root)
    heights = [depth[tip] for tip in taxa]
    span = max(heights)
    axis = "scale" if opts.rooting == "unrooted" else "age"
    if axis == "age" and span - min(heights) > max(1e-7, span * 1e-4):
        axis = "distance"

    labels = {}
    for node, row in scores.items():
        status = row.get("wgd_status")
        detected = wgd_detected(row)
        if row.get("wgd_diagnostic") in {"ancestral_signal", "nested_signal_unresolved"} or (
                "wgd_diagnostic" not in row and status in {"ancestral_macrosynteny", "unresolved_nested_signal"}):
            continue
        if row["recommended"] != "yes" and not detected:
            continue
        kind = "wgd" if detected else "candidate"
        adi = float(row["adi_raw"])
        if not math.isfinite(adi):
            raise InputError(f"Invalid ADI for {node}.")
        interval = age_interval(root_age - original_depth[tree.parent[node]],
                                max(0., root_age - original_depth[node])) if kind == "wgd" else ""
        labels[node] = (f"{node}  ADI {adi:.4g}", kind, interval)
    # When a new root splits a marked edge, color both segments and label only the longer one.
    anchor = {}
    for node, (_, length, original) in parents.items():
        if original in labels and (original not in anchor or anchor[original][1] < length):
            anchor[original] = (node, length)
    with open_text(stage / "tree.tsv", "w") as f:
        out = tsv_writer(f, ("node", "parent", "length", "tip", "label", "kind", "age"))
        for node, (parent, length, original) in parents.items():
            label, kind, age = labels.get(original, ("", "", ""))
            if label and anchor[original][0] != node:
                label, age = "", ""
            out.writerow((node, parent, length, node if node in taxa else "", label, kind, age))
    with open_text(stage / "tree_info.tsv", "w") as f:
        tsv_writer(f, ("axis", "span")).writerow((axis, span))
    scale = {"age": "age axis", "distance": "root-distance axis", "scale": "branch-length scale"}[axis]
    return {"time_tree": f"Time tree: {clock['name']} ({opts.rooting}; {len(files)} saved tree(s), {scale})"}


def phase_support(path, nodes, minimum_events):
    """Keep the exact passing pairs reported for each branch and species trio."""
    result = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    if path.is_file():
        for row in read_table(path, SHARED_FIELDS[:-2]):
            if row["node"] not in nodes:
                continue
            families = int(row["phase_consistent_families"])
            if row.get("passes", str(int(families >= minimum_events))) != "1":
                continue
            trio = row["reference"], row["left_target"], row["right_target"]
            result[row["node"]][trio][row["reference_chromosome"]].append(PhaseMatch(
                frozenset((row["left_chromosome_1"], row["left_chromosome_2"])),
                frozenset((row["right_chromosome_1"], row["right_chromosome_2"])),
                families, row["independent"] == "1" if "independent" in row else None))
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


def genome_labels(paths, species_names, override):
    labels = {species: species for species in species_names}
    if paths.input_files.is_file():
        for row in read_table(paths.input_files, ("species", "genome")):
            if row["species"] in labels:
                labels[row["species"]] = Path(row["genome"].replace("\\", "/")).name or row["species"]
    if override is not None:
        seen = set()
        for row in read_table(override, ("species", "genome_id")):
            species, label = row["species"], row["genome_id"].strip()
            if species in seen or not label or any(ch in label for ch in "\t\r\n"):
                raise InputError(f"{override}: each species needs one nonempty, single-line genome ID.")
            seen.add(species)
            if species in labels:
                labels[species] = label
    return {species: re.sub(r"\.(?:fa|fna|fasta|fas)(?:\.gz)?$", "", label, flags=re.I) or species
            for species, label in labels.items()}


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


def prepare_chromosomes(stage, paths, report, scores, opts):
    tests, links, chromosomes = (paths.chromosome_table(k) for k in ("tests", "links", "chromosomes"))
    if opts.node and opts.node not in scores:
        raise InputError(f"Unknown scored branch {opts.node!r} in {paths.summary}.")
    if not all(path.is_file() for path in (tests, links, chromosomes)):
        raise FigureUnavailable("The run has no saved chromosome-validation tables.")
    ranked = sorted(scores, key=lambda n: -float(scores[n]["adi_raw"])
                    if scores[n]["recommended"] == "yes" else math.inf)
    wgd_nodes = [node for node in ranked if wgd_detected(scores[node])]
    order = [opts.node] if opts.node else wgd_nodes or ranked
    nodes = set(order)
    if any(not SPECIES_NAME.fullmatch(node) for node in nodes):
        raise InputError("Chromosome figure branch names must use letters, digits, underscores or hyphens.")
    targets = defaultdict(lambda: defaultdict(lambda: {"left": {}, "right": {}}))
    for row in read_table(tests, TEST_FIELDS):
        if row["node"] in nodes and row["status"] == "tested":
            targets[row["node"]][row["reference"]][row["daughter_side"]][row["target"]] = int(row["anchored_families"])
    ancestors = {node: tuple(parent for parent in scores[node].get("wgd_ancestor_nodes", "").split(",")
                            if parent in wgd_nodes) if node in wgd_nodes else () for node in nodes}
    ancestor_nodes = {parent for parents in ancestors.values() for parent in parents}
    minimum = int(report.get("configuration", {}).get("wgd_min_shared_events", 3))
    phased = phase_support(paths.chromosome_table("shared"), nodes | ancestor_nodes, minimum)
    ancestor_references = {node: {(trio[0], chromosome) for trio, matches in phased[node].items()
                                  for chromosome in matches} for node in ancestor_nodes}
    profiles = defaultdict(lambda: defaultdict(set))
    significant = defaultdict(lambda: defaultdict(set))
    for row in read_table(links, LINK_FIELDS):
        if row["significant"] != "1":
            continue
        node, reference, target, chromosome = (row[k] for k in ("node", "reference", "target", "reference_chromosome"))
        if node in nodes:
            significant[node][reference, target].add(chromosome)
        if (reference, chromosome) in ancestor_references.get(node, ()):
            profiles[node][reference, target, chromosome].add(
                frozenset((row["target_chromosome_1"], row["target_chromosome_2"])))
    classify_independent_matches(phased, ancestors, profiles)
    selected = {}
    requirement = "tested comparisons" if opts.all_chromosomes else "significant links"
    for node in order:
        trio = choose_trio(targets[node], significant[node], phased[node], opts.all_chromosomes)
        if trio is not None:
            selected[node] = (trio, phased[node].get(trio, {}))
            if not wgd_nodes:
                break
        elif not opts.node and wgd_nodes:
            print(f"awgds plot: skipping {node}: no trio with {requirement} on both daughter sides.",
                  file=sys.stderr)
    if not selected:
        branch = f" at {opts.node}" if opts.node else ""
        raise FigureUnavailable(f"No trio with {requirement} on both daughter sides{branch}.")

    connections = chromosome_links(links, selected)
    species_names = {species for trio, _ in selected.values() for species in trio}
    labels = genome_labels(paths, species_names, opts.genome_labels)
    mapped = defaultdict(set)
    if opts.all_chromosomes:
        for row in read_table(chromosomes, ("species", "chromosome")):
            if row["species"] in species_names:
                mapped[row["species"]].add(row["chromosome"])
    messages = {}
    for node, (trio, shared) in selected.items():
        name = f"chromosome_correspondence_{node}"
        try:
            messages[name] = write_chromosome_panel(stage / name, node, trio, shared,
                                                    connections[node], labels, mapped)
        except FigureUnavailable as exc:
            if opts.node:
                raise
            print(f"awgds plot: skipping {node}: {exc}", file=sys.stderr)
    if not messages:
        raise FigureUnavailable("No drawable chromosome panel for the selected branches.")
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
        out = tsv_writer(f, ("row", "genome_label", "chromosome", "level"))
        for side, species in rows:
            out.writerows((side, labels[species], chrom, levels[side][chrom])
                          for chrom in sorted(groups[side], key=natural))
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
    opts.rooting = opts.rooting or ("outgroup" if opts.outgroup else "midpoint")
    if bool(opts.outgroup) != (opts.rooting == "outgroup"):
        p.error("--outgroup and outgroup rooting must be used together.")
    try:
        paths, report = completed_run(opts.run.expanduser().resolve())
        scores = {row["node"]: row for row in read_table(paths.summary, ("node", "recommended", "adi_raw"))}
        jobs = (("tree", prepare_tree), ("chromosomes", prepare_chromosomes))
        messages = {}
        with TemporaryDirectory(prefix=".awgds-plot-", dir=paths.root) as scratch:
            stage = Path(scratch)
            for option, prepare in jobs:
                if opts.figure not in {"both", option}:
                    continue
                try:
                    messages.update(prepare(stage, paths, report, scores, opts))
                except FigureUnavailable as exc:
                    if opts.figure != "both" or (option == "tree" and (opts.clock or opts.source_run)) or (
                            option == "chromosomes" and opts.node):
                        raise
                    print(f"awgds plot: skipping {option}: {exc}", file=sys.stderr)
            if not messages:
                raise InputError("Neither plot has the required saved inputs.")
            rscript = executable(opts.rscript)
            renderer = Path(__file__).with_name("figures.R")
            subprocess.run([rscript, "--vanilla", str(renderer), str(stage), *messages], check=True)
            filenames = [stage / f"{name}.{suffix}" for name in messages for suffix in ("svg", "pdf")]
            if not all(file.is_file() and file.stat().st_size for file in filenames):
                raise InputError("R did not produce both requested vector formats.")
            output = publish_figures(paths.root, filenames)
        for message in messages.values():
            print(message)
        print(f"Figures: {output}")
        return 0
    except KeyboardInterrupt:
        return 130
    except (InputError, OSError, ValueError, subprocess.CalledProcessError) as exc:
        print(f"awgds plot: error: {exc}", file=sys.stderr)
        return 1
