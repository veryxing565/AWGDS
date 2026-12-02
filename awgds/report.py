"""Run layout and the unified, one-row-per-branch result table."""

import csv

from .io import InputError, open_text, tsv_writer


OUTPUT_LAYOUT = 3
ADI_TABLES = {
    "orthogroups": "orthogroups.tsv",
    "species_pairs": "orthogroup_species_pairs.tsv.gz",
    "density": "retained_duplication_density.tsv",
}
CHROMOSOME_TABLES = {
    "selection": "species_selection.tsv",
    "chromosomes": "chromosomes.tsv",
    "tests": "ingroup_outgroup_tests.tsv",
    "links": "chromosome_correspondences.tsv.gz",
    "shared": "shared_chromosome_correspondences.tsv",
    "references": "outgroup_summary.tsv",
    "local": "local_collinearity.tsv",
    "matched": "matched_orthogroups.tsv",
}
OLD_CHROMOSOME_TABLES = {
    "selection": "selection.tsv",
    "chromosomes": "chromosomes.tsv",
    "tests": "target_reference.tsv",
    "links": "chromosome_links.tsv.gz",
    "shared": "shared_linkage.tsv",
    "references": "reference_summary.tsv",
    "local": "local_chains.tsv",
    "matched": "matched_families.tsv",
}


class RunPaths:
    def __init__(self, root, layout=OUTPUT_LAYOUT):
        if layout not in (1, 2, OUTPUT_LAYOUT):
            raise InputError(f"{root}: unsupported AWGDS output layout {layout!r}.")
        legacy = layout == 1
        self.layout = layout
        self.root = root
        self.summary = root / "summary.tsv"
        self.manifest = root / "run.json"
        self.logs = root / "logs"
        self.work = root / "work"
        self.inputs = root if legacy else self.work / "inputs"
        self.orthofinder = self.work / "orthofinder"
        self.trees = root if legacy else self.work / "trees"
        self.similarity = self.work / "similarity"
        self.branches = root if legacy else self.work / "branches"
        self.adi = (root if layout == OUTPUT_LAYOUT else self.work) / "adi"
        self.evidence = root / "chromosome_tests" if layout == OUTPUT_LAYOUT else self.work / "evidence"
        self.pairs = self.branches / "pairs"
        self.species_tree = self.trees / "species_tree.nwk"
        self.input_files = self.inputs / "input_files.tsv"

    @classmethod
    def from_manifest(cls, root, manifest):
        return cls(root, manifest.get("output_layout", 1))

    def chromosome_table(self, name):
        tables = CHROMOSOME_TABLES if self.layout == OUTPUT_LAYOUT else OLD_CHROMOSOME_TABLES
        return self.evidence / tables[name]

    def result_paths(self):
        indicators = {
            "branch_summary": self.summary,
            "retained_duplication_density": self.adi / ADI_TABLES["density"],
            "chromosome_tests": self.evidence,
            "gene_pairs": self.pairs,
            "species_tree": self.species_tree,
            "run_log": self.logs / "run.log",
        }
        return {kind: path.relative_to(self.root).as_posix()
                for kind, path in indicators.items() if path.exists()}


WGD_FIELDS = (
    "result", "diagnostic", "significant_correspondences", "independent_reference",
    "status", "selected_references", "tested_target_reference_combinations",
    "positive_target_reference_combinations", "reference_coverage", "best_reference",
    "shared_reference_chromosomes", "testable_reference_chromosomes", "shared_chromosome_fraction",
    "two_sided_references", "left_eligible_targets", "right_eligible_targets",
    "local_check", "local_matches", "positive_pairs", "local_target_pairs",
    "macro_status", "ancestor_nodes", "distinct_reference_chromosomes",
)


def wgd_outcome(evidence):
    """Report a binary WGD decision for branches with two-sided tests."""
    status = evidence["status"]
    if status == "shared_macrosynteny":
        diagnostic = ("independent_threshold_met" if evidence.get("ancestor_nodes", "NA") != "NA"
                      else "shared_threshold_met")
        return "detected", diagnostic
    if status == "ancestral_macrosynteny":
        return "not_detected", "ancestral_signal"
    if status == "unresolved_nested_signal":
        return "not_detected", "nested_signal_unresolved"
    skipped = {
        "not_scored": "adi_not_scored", "not_recommended": "adi_below_threshold",
        "validation_disabled": "validation_disabled", "pending": "validation_pending",
    }
    if status in skipped:
        return "NA", skipped[status]
    if evidence.get("input_usable") is False:
        return "NA", "unusable_input"
    if not evidence["tested_target_reference_combinations"]:
        return "NA", "no_eligible_comparison"
    if not evidence["two_sided_references"]:
        return "NA", "one_sided_coverage"
    if not evidence["significant_correspondences"]:
        return "not_detected", "no_significant_correspondence"
    return "not_detected", "shared_below_threshold"


def read_scores(path):
    """Read ADI columns from either legacy or unified output."""
    with open_text(path) as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        if not {"node", "recommended"} <= set(fields) or len(fields) != len(set(fields)):
            raise InputError(f"{path}: expected unique columns including node and recommended.")
        columns = tuple(k for k in fields if not k.startswith("wgd_"))
        seen, rows = set(), []
        for row in reader:
            if None in row or any(row[k] is None for k in fields) or not row["node"] or row["node"] in seen:
                raise InputError(f"{path}: missing, duplicate or malformed branch at line {reader.line_num}.")
            seen.add(row["node"])
            rows.append({k: row[k] for k in columns})
    return columns, rows


def write_summary(path, columns, rows, validation=None, awaiting="pending"):
    """Publish the ADI checkpoint or final merged summary atomically."""
    validated = {} if validation is None else validation
    temp = path.with_name(f".{path.name}.tmp")
    with open_text(temp, "w") as stream:
        out = tsv_writer(stream, (*columns, *(f"wgd_{key}" for key in WGD_FIELDS)))
        for row in rows:
            evidence = validated.get(row["node"])
            if evidence is None:
                status = {"no": "not_recommended", "yes": awaiting}.get(row["recommended"], "not_scored")
                evidence = {"status": status}
            result, diagnostic = wgd_outcome(evidence)
            evidence = {**evidence, "result": result, "diagnostic": diagnostic}
            out.writerow((*[row[k] for k in columns], *[evidence.get(k, "NA") for k in WGD_FIELDS]))
    temp.replace(path)
