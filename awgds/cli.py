"""Ancient Whole-Genome Duplication Search command-line interface."""

import argparse
from collections import Counter
import json
import logging
import math
import os
from pathlib import Path
import shlex
import shutil
import sys
from tempfile import TemporaryDirectory
import time

from threadpoolctl import threadpool_limits

from . import __version__
from .cli_help import CommandParser
from .io import (InputError, LOG, Runner, as_json, executable, annotations,
                 open_text, read_table, same_names, tsv_writer)
from .orthology import GeneResolver, OrthoResults, load_gene_map
from .pairs import collect_needed, extract_pairs, prepare_events
from .phylogeny import SpeciesTree
from .proteins import extract, inferred_chromosomes
from .report import ADI_TABLES, RunPaths, publish_core, read_scores, write_summary
from .similarity import read_chromosome_info, read_replicon_map, run_diamond, write_hits
from .statistics import assess
from .wgd import run_validation


LOGO = """  ###   #   #   ####  ####    ####
 #   #  #   #  #      #   #  #
 #####  # # #  #  ##  #   #   ###
 #   #  ## ##  #   #  #   #      #
 #   #  #   #   ###   ####   ####"""


def integer(minimum):
    def parse(raw):
        try:
            number = int(raw)
            if number < minimum:
                raise ValueError
            return number
        except ValueError:
            raise argparse.ArgumentTypeError(f"expected an integer >= {minimum}") from None
    return parse


def real(minimum, maximum=None, strict=False):
    def parse(raw):
        try:
            number = float(raw)
            if not math.isfinite(number) or number < minimum or strict and number == minimum:
                raise ValueError
            if maximum is not None and number > maximum:
                raise ValueError
            return number
        except ValueError:
            constraint = f"{'>' if strict else '>='} {minimum}"
            if maximum is not None:
                constraint += f" and <= {maximum}"
            raise argparse.ArgumentTypeError(f"expected a finite number {constraint}") from None
    return parse


def default_threads():
    available = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
    return min(available, 8)


def chromosome_arguments(p):
    group = p.add_argument_group("Chromosome input")
    options = group.add_mutually_exclusive_group()
    options.add_argument("--chromosome-info", type=Path, metavar="TXT",
                         help="chromosome whitelist: species (or genome basename), seqid, optional chromosome label")
    options.add_argument("--replicon-map", type=Path, metavar="TSV",
                         help="compatible species/seqid/replicon table; unlisted species use GFF seqids")
    options.add_argument("--assume-chromosomes", action="store_true",
                         help="use every GFF seqid as a chromosome (chromosome-only assemblies)")


def wgd_arguments(p):
    wgd = p.add_argument_group("Chromosome tests on ADI candidate branches")
    wgd.add_argument("--wgd-permutations", type=integer(1), default=1999, metavar="N",
                     help="permutations per ingroup/outgroup comparison (default: 1999)")
    wgd.add_argument("--wgd-alpha", type=real(0, 1, True), default=.05, metavar="P",
                     help="strict cutoff for within-comparison max-adjusted P (default: 0.05)")
    wgd.add_argument("--wgd-min-anchor-families", type=integer(2), default=20, metavar="N",
                     help="minimum anchored orthogroups per ingroup/outgroup test (default: 20)")
    wgd.add_argument("--wgd-min-link-families", type=real(0, strict=True), default=5., metavar="N",
                     help="minimum observed orthogroup weight per chromosome correspondence (default: 5)")
    wgd.add_argument("--wgd-min-shared-events", type=integer(1), default=3, metavar="N",
                     help="minimum shared duplication events with consistent A/B correspondence (default: 3)")
    wgd.add_argument("--wgd-min-shared-chromosomes", type=integer(2), default=2, metavar="N",
                     help="minimum reference chromosomes with correspondences shared across both sides (default: 2)")
    wgd.add_argument("--wgd-min-placed-fraction", type=real(0, 1), default=.5, metavar="FRAC",
                     help="minimum fraction of coding loci on assigned chromosomes (default: 0.5)")
    wgd.add_argument("--wgd-max-references", type=integer(0), default=4, metavar="N",
                     help="maximum outgroups per branch (default: 4, 0 means all eligible)")
    wgd.add_argument("--wgd-max-outgroup-depth", type=integer(0), default=0, metavar="N",
                     help="number of successive sister clades to consider (default: 0, all)")
    wgd.add_argument("--wgd-exclude-outgroup", action="append", default=[], metavar="SPECIES",
                     help="exclude a particular species from use as an outgroup; may be repeated")
    wgd.add_argument("--wgd-local", choices=("fallback", "always", "off"), default="fallback",
                     help="when to check local collinearity between both sides of a candidate branch (default: fallback)")
    wgd.add_argument("--wgd-local-gap", type=integer(0), default=25, metavar="N",
                     help="maximum intervening annotated coding loci in a local chain step (default: 25)")
    wgd.add_argument("--wgd-local-min-chain", type=integer(2), default=5, metavar="N",
                     help="minimum distinct orthogroups in each local collinearity chain (default: 5)")
    wgd.add_argument("--wgd-matched-draws", type=integer(0), default=0, metavar="N",
                     help="orthogroup-count-matched resamples for comparisons shared between branches (default: 0)")
    wgd.add_argument("--wgd-matched-permutations", type=integer(1), default=499, metavar="N",
                     help="permutations per family-count-matched resample (default: 499)")


def parser():
    p = CommandParser(
        prog="awgds", usage="%(prog)s GFFS RESULTS -o DIR [options]",
        description="Ancient Whole-Genome Duplication Search. Screen internal branches with ADI "
                    "and test shared chromosome correspondences.",
        epilog="""One .gff or .gff3 (optionally .gz) per species. The filename before the first
dot must match its OrthoFinder tip. Keep WorkingDirectory for DIAMOND.
The OrthoFinder tree must have positive, nonuniform internal branch lengths.
Chromosomes are inferred from explicit GFF metadata or standard chr names.
Supply --chromosome-info for ambiguous identifiers.
Use annotations from the same releases as the OrthoFinder proteins.

Results
  summary.tsv ranks branches by ADI and reports their chromosome test status.
  Final chromosome tables report outgroup coverage, significant links and shared evidence.
  --keep-work retains intermediate files and logs for debugging or awgds validate.
""")
    required = p.add_argument_group("Required inputs and output")
    required.add_argument("annotations", type=Path, metavar="GFFS", help="matching CDS GFF3 directory")
    required.add_argument("results_dir", nargs="?", type=Path, metavar="RESULTS",
                          help="complete OrthoFinder Results_* directory (or use --orthofinder-results)")
    required.add_argument("--orthofinder-results", type=Path, metavar="DIR", help="alternative to positional RESULTS")
    required.add_argument("-o", "--outdir", type=Path, required=True, metavar="DIR",
                          help="new or empty directory for summary.tsv and the supporting results")
    general = p.general_options()
    general.add_argument("-t", "--threads", type=integer(1), default=default_threads(),
                         help="maximum threads for a parallel stage (default: up to 8)")
    general.add_argument("--keep-work", action="store_true", help="retain detailed tables, logs and reusable pairs")
    required.add_argument("-c", "--chromosome-info", type=Path, metavar="TSV",
                          help="chromosome list: species, seqid, optional label (auto-detected if omitted)")
    p.set_defaults(replicon_map=None, gene_id_map=None, assume_chromosomes=False)
    inputs = p.add_argument_group("Protein similarity")
    inputs.add_argument("--diamond", default="diamond", metavar="EXE", help="DIAMOND executable")
    inputs.add_argument("--min-protein-aa", type=integer(1), default=20, metavar="AA",
                        help="minimum archived protein length (default: 20)")
    inputs.add_argument("--allow-unmapped-genes", action="store_true",
                        help="permit missing GFF gene IDs; pairs still must pass all enabled filters")

    flt = p.add_argument_group("Gene-pair screening and orthogroup set")
    flt.add_argument("--same-og", action=argparse.BooleanOptionalAction, default=True,
                     help="require agreement with the event's OrthoFinder orthogroup (default: on)")
    flt.add_argument("--cross-replicon", action=argparse.BooleanOptionalAction, default=True,
                     help="require two different assigned chromosomes (default: on)")
    flt.add_argument("--require-diamond", action=argparse.BooleanOptionalAction, default=True,
                     help="require protein similarity under the DIAMOND settings (default: on)")
    flt.add_argument("--cross-daughters", action=argparse.BooleanOptionalAction, default=True,
                     help="export only events with a qualifying pair on each daughter side (default: on)")
    flt.add_argument("--min-dup-support", type=real(0, 1), default=0., metavar="FRAC",
                     help="minimum OrthoFinder duplication support, 0 to 1 (default: 0)")
    flt.add_argument("--family-occupancy", type=real(0, 1, strict=True), default=1., metavar="FRAC",
                     help="fraction of sampled species required in an ADI orthogroup (default: 1)")
    flt.add_argument("--evalue", type=real(0, strict=True), default=1e-5, metavar="E",
                     help="maximum DIAMOND E-value (default: 1e-5)")
    flt.add_argument("--min-identity", type=real(0, 100), default=0., metavar="PCT",
                     help="minimum DIAMOND percent identity (default: 0)")
    flt.add_argument("--min-coverage", type=real(0, 100), default=0., metavar="PCT",
                     help="minimum DIAMOND coverage of each protein, in percent (default: 0)")
    flt.add_argument("--max-targets", type=integer(0), default=0, metavar="N",
                     help="DIAMOND target cap per query (default: 0, all passing)")
    flt.add_argument("--rbh", action="store_true", help="keep only reciprocal best eligible protein pairs within species")
    stats = p.add_argument_group("Abnormal Duplication Index (ADI)")
    stats.add_argument("--bootstrap", type=integer(20), default=12000, metavar="N", help="family bootstrap replicates (default: 12000)")
    stats.add_argument("--seed", type=integer(0), default=410611, metavar="N", help="random seed (default: 410611)")
    general.add_argument("--wgd-validation", action=argparse.BooleanOptionalAction, default=True,
                         help="run chromosome tests on ADI candidate branches (default: on)")
    wgd_arguments(p)
    return p


def validation_parser():
    p = CommandParser(prog="awgds validate", usage="%(prog)s RUN -o DIR [options]",
        description="Run chromosome tests on the ADI candidate branches from a saved full run.",
        examples=("awgds validate results/ -o revalidated/",
                  "awgds validate results/ -o revalidated/ --chromosome-info chromosomes.txt --threads 16"))
    required = p.add_argument_group("Required input and output")
    required.add_argument("run", type=Path, metavar="RUN", help="full AWGDS output with summary.tsv and saved gene pairs")
    required.add_argument("-o", "--outdir", type=Path, required=True, metavar="DIR",
                          help="new or empty directory for summary.tsv and chromosome_tests/")
    general = p.general_options()
    general.add_argument("--keep-work", action="store_true", help="retain intermediate files and logs")
    general.add_argument("--seed", type=integer(0), default=None, metavar="N", help="random seed (default: original run's seed)")
    general.add_argument("-t", "--threads", type=integer(1), default=default_threads(), help="parallel comparisons (default: up to 8)")
    inputs = p.add_argument_group("Replacement inputs")
    inputs.add_argument("--annotations", type=Path, metavar="DIR", help="override the saved GFF paths")
    inputs.add_argument("--orthofinder-results", type=Path, metavar="DIR", help="override the saved OrthoFinder location")
    inputs.add_argument("--gene-id-map", type=Path, metavar="TSV", help="override the saved GFF ID map")
    chromosome_arguments(p)
    wgd_arguments(p)
    return p


def checked_file(value):
    path = Path(value).expanduser().resolve()
    if not path.is_file():
        raise InputError(f"Input file does not exist: {path}")
    return path


def check_wgd_settings(opts):
    if opts.wgd_alpha >= 1:
        raise InputError("--wgd-alpha must be less than 1.")
    if 1 / (opts.wgd_permutations + 1) >= opts.wgd_alpha:
        raise InputError("Increase --wgd-permutations so the minimum empirical P is below --wgd-alpha.")
    if opts.wgd_matched_draws and 1 / (opts.wgd_matched_permutations + 1) >= opts.wgd_alpha:
        raise InputError("Increase --wgd-matched-permutations for this --wgd-alpha.")


def check_output(path, inputs):
    for folder in inputs:
        if folder is not None and path.is_relative_to(folder):
            raise InputError(f"The output directory must be outside input directories: {folder}")
    if path.exists() and (not path.is_dir() or any(path.iterdir())):
        raise InputError(f"Output directory must be new or empty: {path}")


def arguments(opts):
    if bool(opts.results_dir) == bool(opts.orthofinder_results):
        raise InputError("Provide one OrthoFinder results directory, positionally or via --orthofinder-results.")
    opts.orthofinder_results = opts.orthofinder_results or opts.results_dir
    del opts.results_dir
    for name in ("annotations", "outdir", "orthofinder_results"):
        value = getattr(opts, name)
        if value is not None:
            setattr(opts, name, value.expanduser().resolve())
    if opts.chromosome_info:
        opts.chromosome_info = checked_file(opts.chromosome_info)
    if opts.rbh and not opts.require_diamond:
        raise InputError("--rbh requires the DIAMOND filter.")
    check_output(opts.outdir, (opts.annotations, opts.orthofinder_results))
    if opts.wgd_validation:
        check_wgd_settings(opts)


def resolve_chromosomes(opts, genomes):
    if opts.chromosome_info:
        mapping = read_chromosome_info(opts.chromosome_info, genomes)
        LOG.info("Using the explicit chromosome whitelist: %s", opts.chromosome_info)
        return mapping, {"mode": "whitelist", "file": opts.chromosome_info}
    if opts.replicon_map:
        return read_replicon_map(opts.replicon_map, genomes), {"mode": "replicon_map", "file": opts.replicon_map}
    if opts.assume_chromosomes:
        return {}, {"mode": "all_gff_sequences"}
    mapping = inferred_chromosomes(genomes)
    LOG.info("Inferred chromosome labels from GFF3 for %d species.", len(mapping))
    return mapping, {"mode": "gff"}


def write_input_files(path, inputs):
    with open_text(path, "w") as f:
        tsv_writer(f, ("species", "annotation")).writerows(inputs.items())


def preserve_mapping_files(opts, paths, manifest):
    for attr in ("chromosome_info", "replicon_map", "gene_id_map"):
        source = getattr(opts, attr)
        if source:
            suffix = ".txt" if attr == "chromosome_info" else ".tsv"
            if source.suffix.lower() == ".gz":
                suffix += ".gz"
            saved = paths.inputs / (attr + suffix)
            shutil.copy2(source, saved)
            manifest.setdefault("preserved_inputs", {})[attr] = saved.relative_to(paths.root).as_posix()


def write_metadata(paths, tree, metrics, stages, families):
    with open_text(paths.branches / "branch_counts.tsv", "w") as f:
        output = tsv_writer(f, ("node", "parent", "scored", "left_species", "right_species", "species_pairs",
                               "supported_families", "family_species_pairs", "mean_families_per_pair",
                               "input_events", "low_support", "genes_outside_og", "no_within_species_pair",
                               "no_daughter_coverage", "potential_events", "potential_adi_events", "passing_events",
                               "passing_gene_pairs", "adi_events", "adi_gene_pairs"))
        for b in [*tree.scored, tree.root]:
            data = stages[b]
            parent, left, right, pairs, groups, observations, mean = metrics[b]
            n = b != tree.root
            output.writerow((b, parent, int(n), left, right, pairs,
                             groups if n else "NA", observations if n else "NA", f"{mean:.12g}" if n else "NA",
                             *[data[k] for k in ("input_events", "low_support", "genes_outside_og",
                                "no_within_species_pair", "no_daughter_coverage", "potential_events",
                                "potential_adi_events", "passing_events", "passing_gene_pairs",
                                "adi_events", "adi_gene_pairs")]))
    with open_text(paths.adi / ADI_TABLES["orthogroups"], "w") as f:
        tsv_writer(f, ("orthogroup",)).writerows((og,) for og in families)
    with open_text(paths.branches / "branch_taxa.tsv", "w") as f:
        out = tsv_writer(f, ("node", "parent", "left_species", "right_species"))
        for b, br in tree.branches.items():
            out.writerow((b, br.parent, ",".join(br.left), ",".join(br.right)))


def step(paths, manifest, phase, index, total, message):
    manifest["phase"] = phase
    if manifest["configuration"]["keep_work"]:
        as_json(paths.manifest, manifest)
    LOG.info("[%d/%d] %s", index, total, message)


def run_wgd(pair_dir, paths, nodes, tree, groups, genomes, aliases, mapping, opts, source, manifest):
    if nodes:
        print("Testing for shared macrosynteny...", file=sys.stderr)
        results = run_validation(pair_dir, paths, nodes, tree, groups, genomes, aliases, mapping, opts)
    else:
        LOG.info("No branches met the ADI recommendation threshold")
        results = {}
    manifest["wgd"] = {"examined_branches": len(results), "status_counts": dict(Counter(r["status"] for r in results.values())),
                       "chromosome_source": source}
    return results


def workflow(opts, paths, runner, manifest):
    step(paths, manifest, "inputs", 1, 6, "Check input files and analysis settings")
    inputs = annotations(opts.annotations)
    paths.inputs.mkdir(parents=True)
    if opts.keep_work:
        paths.trees.mkdir(parents=True)
        write_input_files(paths.input_files, inputs)
        preserve_mapping_files(opts, paths, manifest)
    results = OrthoResults(opts.orthofinder_results, inputs)
    tree = results.tree
    branch_lengths = results.branch_lengths
    LOG.info("Using OrthoFinder branch lengths from %s", branch_lengths.source)
    use_archives = opts.require_diamond
    if use_archives:
        if not results.protein_files:
            raise InputError("Missing OrthoFinder WorkingDirectory protein FASTAs or ID tables. "
                             "Restore Species*.fa, SpeciesIDs.txt and SequenceIDs.txt in the results folder "
                             "or explicitly disable similarity filtering with --no-require-diamond.")
        executable(opts.diamond)
    step(paths, manifest, "orthology", 2, 6, "Index GFF3 coordinates and OrthoFinder proteins")
    genomes = extract(inputs, paths.inputs)
    replicons, chromosome_source = resolve_chromosomes(opts, genomes)
    if opts.keep_work and chromosome_source["mode"] == "gff":
        inferred = paths.inputs / "inferred_chromosomes.tsv"
        with open_text(inferred, "w") as stream:
            writer = tsv_writer(stream, ("species", "seqid", "chromosome"))
            for species, labels in replicons.items():
                writer.writerows((species, seqid, label) for seqid, label in sorted(labels.items()))
        manifest.setdefault("preserved_inputs", {})["chromosome_info"] = inferred.relative_to(paths.root).as_posix()
    archives = results.read_working_proteins(opts.min_protein_aa) if use_archives else None
    manifest["protein_source"] = "orthofinder_working_directory" if use_archives else "none_required"
    manifest["orthofinder_directory"] = results.root
    manifest["species"] = sorted(tree.species)
    if opts.keep_work:
        if branch_lengths.source == str(tree.path):
            shutil.copy2(tree.path, paths.species_tree)
        else:
            tree.save(paths.species_tree)
    aliases = load_gene_map(opts.gene_id_map, genomes)
    print("Screening duplicate gene pairs...", file=sys.stderr)
    step(paths, manifest, "branch_pairs", 3, 6, "Map duplication events and export branch gene pairs")
    resolver = GeneResolver(results, genomes, aliases, opts.allow_unmapped_genes)
    families, events, stages, ignored = prepare_events(results, resolver, opts)
    hits = {}
    if opts.require_diamond:
        paths.similarity.mkdir(parents=True)
        needed, allowed = collect_needed(events, replicons, opts)
        hits = run_diamond(needed, allowed, paths.similarity / "raw", runner, opts, archives)
        if opts.keep_work:
            write_hits(paths.similarity / "diamond_hits.tsv.gz", hits)
        if not any(hits.values()):
            LOG.warning("No DIAMOND pairs passed. Inspect the inputs and filters if you expected candidates.")
    paths.adi.mkdir(parents=True)
    matrix, metrics = extract_pairs(events, families, tree, hits, replicons, paths.pairs,
                                    paths.adi / ADI_TABLES["species_pairs"], opts, stages)
    if opts.keep_work:
        write_metadata(paths, tree, metrics, stages, families)
    if resolver.unmapped:
        if opts.keep_work:
            with open_text(paths.inputs / "unmapped_genes.tsv", "w") as f:
                tsv_writer(f, ("species", "orthofinder_id")).writerows(sorted(resolver.unmapped))
        LOG.warning("%d genes could not be mapped to CDS models", len(resolver.unmapped))
    step(paths, manifest, "adi", 4, 6, "Prepare branch lengths and calculate ADI")
    print("Calculating ADI...", file=sys.stderr)
    LOG.info("Computing ADI on %d internal branches", len(tree.scored))
    with threadpool_limits(limits=opts.threads, user_api="blas"):
        threshold, columns, scores = assess(matrix, tree, branch_lengths, opts.bootstrap, opts.seed, paths.adi)
    manifest["terminal_duplication_records"] = ignored["terminal_events"]
    manifest["branch_lengths"] = {"name": branch_lengths.name, "length_unit": branch_lengths.unit,
                                  "source": branch_lengths.source}
    manifest["adi"] = threshold
    manifest["chromosomes"] = chromosome_source
    validation = None
    if opts.wgd_validation:
        if opts.keep_work:
            write_summary(paths.summary, columns, scores)
        step(paths, manifest, "wgd_validation", 5, 6, "Validate recommended branches")
        validation = run_wgd(paths.pairs, paths, threshold["recommended"], tree, results.groups,
                             genomes, aliases, replicons, opts, chromosome_source, manifest)
    else:
        step(paths, manifest, "wgd_disabled", 5, 6, "WGD validation disabled for this run")
    step(paths, manifest, "reporting", 6, 6, "Write the unified branch summary")
    write_summary(paths.summary, columns, scores, validation, awaiting="validation_disabled")


def validation_arguments(opts):
    opts.run = opts.run.expanduser().resolve()
    if not (opts.run / "run.json").exists():
        raise InputError("Revalidation needs a scan saved with --keep-work.")
    opts.outdir = opts.outdir.expanduser().resolve()
    check_wgd_settings(opts)
    try:
        with open_text(opts.run / "run.json") as f:
            previous = json.load(f)
    except (OSError, ValueError) as exc:
        raise InputError(f"{opts.run}: a valid AWGDS run.json is required.") from exc
    if previous.get("mode") == "validate":
        raise InputError(f"Use the original full run ({previous.get('source_run')}) as the validation input.")
    if previous.get("status") != "completed" and previous.get("phase") not in {"wgd_validation", "reporting"}:
        raise InputError(f"{opts.run}: the ADI phase must finish before validation.")
    old_config = previous.get("configuration", {})
    source_paths = RunPaths.from_manifest(opts.run, previous)

    def saved_input(key):
        relative = previous.get("preserved_inputs", {}).get(key)
        if relative and (opts.run / relative).is_file():
            return opts.run / relative
        return old_config.get(key)

    if not (opts.chromosome_info or opts.replicon_map or opts.assume_chromosomes):
        opts.assume_chromosomes = previous.get("chromosomes", {}).get("mode") in {
            "all_gff_sequences", "all_input_sequences_assumed_chromosomes"}
    opts.seed = opts.seed if opts.seed is not None else old_config.get("seed", 410611)
    if not (opts.chromosome_info or opts.replicon_map or opts.assume_chromosomes):
        opts.chromosome_info = saved_input("chromosome_info")
        opts.replicon_map = saved_input("replicon_map") if not opts.chromosome_info else None
    opts.gene_id_map = opts.gene_id_map or saved_input("gene_id_map")
    for name in ("chromosome_info", "replicon_map", "gene_id_map"):
        raw = getattr(opts, name)
        if raw:
            setattr(opts, name, checked_file(raw))
    relative_ortho = previous.get("orthofinder_relative_path")
    retained_ortho = opts.run / relative_ortho if relative_ortho else None
    if retained_ortho and not retained_ortho.is_dir():
        retained_ortho = None
    ortho = (opts.orthofinder_results or retained_ortho or previous.get("orthofinder_directory") or
             old_config.get("orthofinder_results"))
    opts.orthofinder_results = Path(ortho).expanduser().resolve() if ortho else None
    if opts.annotations:
        opts.annotations = opts.annotations.expanduser().resolve()
    check_output(opts.outdir, (source_paths.pairs, opts.annotations, opts.orthofinder_results))
    return source_paths, previous


def validate_existing(opts, source, previous, paths, manifest):
    step(paths, manifest, "inputs", 1, 3, "Load the saved branch scores and validation inputs")
    columns, scores = read_scores(source.summary)
    nodes = [x["node"] for x in scores if x["recommended"] == "yes"]
    input_files = {}
    for item in read_table(source.input_files, ("species", "annotation")):
        s = item["species"]
        if s in input_files:
            raise InputError(f"{source.input_files}: duplicate species {s!r}.")
        input_files[s] = item["annotation"]
    tree = SpeciesTree(source.species_tree, input_files)
    for node in nodes:
        if node not in tree.scored:
            raise InputError(f"{node!r} in the saved summary does not label a scored branch.")
        checked_file(source.pairs / f"{node}.pairs.tsv.gz")
    genomes, groups, aliases, mapping = {}, {}, {}, {}
    chromosome_source = {"mode": "no_recommended_branches"}
    manifest["source_run"] = source.root
    manifest["adi"] = previous.get("adi") or {"branches": len(scores), "recommended": nodes}
    if nodes:
        if opts.orthofinder_results is None:
            raise InputError("Use --orthofinder-results to find the orthogroup memberships.")
        if opts.annotations:
            inputs = annotations(opts.annotations)
            same_names(input_files, inputs, "source run", "replacement GFF directory")
        else:
            inputs = {s: checked_file(path) for s, path in input_files.items()}
        results = OrthoResults(opts.orthofinder_results, inputs, read_working_ids=False)
        if results.tree.descendants != tree.descendants:
            raise InputError("The OrthoFinder species-tree labels or clades differ from the saved run.")
        check_output_inputs = {p.parent for p in inputs.values()}
        for folder in check_output_inputs:
            if opts.outdir.is_relative_to(folder):
                raise InputError(f"The output directory must be outside input directories: {folder}")
        LOG.info("Reusing the ranked branches and candidate pairs in %s", source.root)
        groups = results.groups
        manifest["orthofinder_directory"] = results.root
        paths.inputs.mkdir(parents=True)
        write_input_files(paths.input_files, inputs)
        preserve_mapping_files(opts, paths, manifest)
        genomes = extract(inputs, paths.inputs)
        aliases = load_gene_map(opts.gene_id_map, genomes)
        mapping, chromosome_source = resolve_chromosomes(opts, genomes)
    step(paths, manifest, "wgd_validation", 2, 3, "Validate recommended branches")
    validation = run_wgd(source.pairs, paths, nodes, tree, groups, genomes, aliases, mapping, opts,
                         chromosome_source, manifest)
    step(paths, manifest, "reporting", 3, 3, "Write the unified branch summary")
    write_summary(paths.summary, columns, scores, validation)


class ConsoleFormatter(logging.Formatter):
    def format(self, record):
        prefix = "" if record.levelno < logging.WARNING else f"{record.levelname}: "
        return prefix + super().format(record)


def show_results(opts, manifest, detailed_summary):
    """Report only completed, published results. Keep diagnostics in run.log."""
    import csv
    summary = opts.outdir / "summary.tsv"
    with detailed_summary.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    detected = [r for r in rows if r["wgd_result"] == "detected"]
    print(f"Completed in {manifest['elapsed_seconds']:.1f} s.", file=sys.stderr)
    for row in detected:
        text = f"Candidate WGD on branch {row['node']}"
        pattern = row.get("shared_multiplicity", "NA")
        if pattern != "NA":
            count = int(row["multiplicity_support"])
            unit = "chromosome" if count == 1 else "chromosomes"
            text += f"\n  {pattern} chromosome correspondence supported by {count} outgroup {unit}."
        print(text, file=sys.stderr)
    if not detected:
        if "wgd" not in manifest:
            message = "Chromosome testing disabled."
        elif not any(r["recommended"] == "yes" for r in rows):
            message = "No branches passed the ADI threshold."
        elif all(r["wgd_result"] == "NA" for r in rows):
            message = "Insufficient data to assess WGD candidates."
        else:
            message = "No candidate WGD detected on the tested branches."
        print(message, file=sys.stderr)
    print(f"Summary: {display_path(summary)}", file=sys.stderr)
    of = opts.orthofinder_results
    if of:
        command = shlex.join(["awgds", "plot", display_path(of), display_path(opts.outdir)])
        print(f"To plot the results, run:\n  {command}", file=sys.stderr)


def display_path(path):
    relative = os.path.relpath(path)
    return relative if not relative.startswith(("../", "-")) else str(path)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "plot":
        from .plotting import plot_main
        return plot_main(argv[1:])
    validation_only = bool(argv and argv[0] == "validate")
    opts = validation_parser().parse_args(argv[1:]) if validation_only else parser().parse_args(argv)
    handlers = []
    scratch = None
    manifest = None
    started = time.monotonic()
    try:
        configs = validation_arguments(opts) if validation_only else arguments(opts)
        opts.outdir.parent.mkdir(parents=True, exist_ok=True)
        if opts.keep_work:
            paths = RunPaths(opts.outdir)
            paths.logs.mkdir(parents=True)
        else:
            scratch = TemporaryDirectory(prefix=".awgds-", dir=opts.outdir.parent)
            paths = RunPaths(Path(scratch.name) / "analysis")
            paths.root.mkdir()
        log_file = paths.logs / "run.log"
        fmt = logging.Formatter("%(asctime)s %(levelname)s %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
        console = logging.StreamHandler()
        console.addFilter(lambda record: record.levelno >= logging.WARNING or getattr(record, "progress", False))
        console.setFormatter(ConsoleFormatter())
        handlers = [console]
        if opts.keep_work:
            handlers.append(logging.FileHandler(log_file, encoding="utf-8"))
        LOG.setLevel(logging.INFO)
        LOG.propagate = False
        for handler in handlers:
            if handler is console:
                LOG.addHandler(handler)
                continue
            handler.stream.write(f"{LOGO}\nAWGDS v{__version__} | Ancient Whole-Genome Duplication Search\n\n")
            handler.flush()
            handler.setFormatter(fmt)
            LOG.addHandler(handler)
        runner = None if validation_only else Runner(paths.logs / "tools", opts.keep_work)
        manifest = {"software": "AWGDS", "version": __version__, "status": "running",
                    "output_layout": paths.layout, "mode": "validate" if validation_only else "scan",
                    "configuration": vars(opts), "commands": runner.commands if runner else []}
        if validation_only:
            manifest["source_run"] = opts.run
        if opts.keep_work:
            as_json(paths.manifest, manifest)
        LOG.info("Mode: %s | Threads: %d | Output directory: %s",
                 "validate saved results" if validation_only else "full scan", opts.threads, opts.outdir)
        mode = "validation" if validation_only else "analysis"
        print(f"AWGDS {__version__}\nStarting {mode}...", file=sys.stderr)
        if validation_only:
            validate_existing(opts, *configs, paths, manifest)
        else:
            workflow(opts, paths, runner, manifest)
        manifest["status"] = "completed"
        manifest["phase"] = "completed"
        manifest["elapsed_seconds"] = round(time.monotonic() - started, 3)
        if opts.keep_work:
            manifest["outputs"] = paths.result_paths()
            as_json(paths.manifest, manifest)
        else:
            publish = Path(scratch.name) / "results"
            publish_core(paths, publish)
            # A competing run or a user file must never be overwritten.
            check_output(opts.outdir, ())
            if opts.outdir.exists():
                opts.outdir.rmdir()
            publish.rename(opts.outdir)
        adi = manifest["adi"]
        LOG.info("Completed in %.1f s | %d internal branches | %d recommended | %d tested",
                 manifest["elapsed_seconds"], adi["branches"], len(adi["recommended"]),
                 manifest.get("wgd", {}).get("examined_branches", 0))
        LOG.info("Branch summary  %s", opts.outdir / "summary.tsv")
        show_results(opts, manifest, paths.summary)
        if not opts.keep_work:
            return 0
        if validation_only:
            LOG.info("Source pairs   %s", configs[0].pairs)
        else:
            LOG.info("Branch pairs   %s", paths.pairs)
            LOG.info("Species trees  %s", paths.trees)
            LOG.info("ADI tables     %s", paths.adi)
        if paths.evidence.is_dir():
            LOG.info("Chromosome tests  %s", paths.evidence)
        LOG.info("Run metadata   %s", paths.manifest)
        LOG.info("Run log        %s", log_file)
        return 0
    except (Exception, KeyboardInterrupt) as exc:
        error = "Interrupted by user." if isinstance(exc, KeyboardInterrupt) else str(exc)
        if handlers:
            if isinstance(exc, (InputError, OSError, KeyboardInterrupt)):
                LOG.error("%s", error)
            else:
                LOG.exception("Analysis failed: %s", error)
        else:
            print(f"awgds: error: {error}", file=sys.stderr)
        if manifest is not None and opts.keep_work:
            manifest.update(status="interrupted" if isinstance(exc, KeyboardInterrupt) else "failed", error=error)
            try:
                as_json(paths.manifest, manifest)
            except OSError:
                LOG.error("Could not update the run manifest.")
        return 130 if isinstance(exc, KeyboardInterrupt) else 1
    finally:
        for handler in handlers:
            LOG.removeHandler(handler)
            handler.close()
        if scratch is not None:
            scratch.cleanup()
