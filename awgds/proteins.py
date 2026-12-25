"""Index annotated CDS identifiers and coordinates."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import cached_property
import re
from urllib.parse import unquote


from .io import InputError, LOG, open_text, tsv_writer


@dataclass(frozen=True)
class Segment:
    seqid: str
    start: int
    end: int
    strand: str
    phase: int | None


@dataclass
class Model:
    target: str
    gene: str
    transcript: str
    protein_id: str
    aliases: frozenset
    segments: tuple

    @cached_property
    def seqid(self):
        return self.segments[0].seqid

    @cached_property
    def start(self):
        return min(s.start for s in self.segments)

    @cached_property
    def end(self):
        return max(s.end for s in self.segments)

    @cached_property
    def strand(self):
        return self.segments[0].strand


def attributes(text, path, number):
    data = {}
    for item in text.split(";"):
        if not item.strip() or item == ".":
            continue
        field, equals, value = item.partition("=")
        if not equals or not field:
            raise InputError(f"{path}:{number}: expected GFF3 key=value attributes, not GTF.")
        values = value.split(",") if field in {"Parent", "Alias"} else [value]
        data[field] = [unquote(part) for part in values if part]
    return data


def first(fields, *keys):
    return next((fields[k][0] for k in keys if fields.get(k)), "")


def parse_gff(path, replicons, chromosomes):
    features, coding = {}, []
    with open_text(path) as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith(("##sequence-region ", "##sequence-region\t")):
                directive = line.split()
                if len(directive) != 4:
                    raise InputError(f"{path}:{number}: malformed sequence-region directive.")
                replicons.add(unquote(directive[1]))
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) != 9:
                raise InputError(f"{path}:{number}: expected 9 GFF3 columns.")
            seqid, _, kind, start, end, _, strand, phase, raw = parts
            name = unquote(seqid)
            replicons.add(name)
            if kind in {"region", "chromosome"}:
                meta = attributes(raw, path, number)
                label = first(meta, "chromosome")
                if kind == "chromosome" or (label and first(meta, "genome").lower() == "chromosome"):
                    if not first(meta, "organelle") and label.lower() not in {"unknown", "unplaced", "un", "mt", "m", "na", "."}:
                        chromosomes[name] = label or name
                continue
            if kind in {"exon", "match", "match_part"}:
                continue
            fields = attributes(raw, path, number)
            feature_id = first(fields, "ID")
            if kind == "CDS":
                try:
                    begin, stop = int(start), int(end)
                    offset = int(phase) if phase != "." else None
                    if begin < 1 or stop < begin or strand not in {"+", "-"} or offset not in {0, 1, 2, None}:
                        raise ValueError
                except ValueError as exc:
                    raise InputError(f"{path}:{number}: invalid CDS coordinates, strand or phase.") from exc
                coding.append((Segment(unquote(seqid), begin, stop, strand, offset), fields))
            elif feature_id:
                if feature_id in features and features[feature_id] != (kind, fields):
                    # Some discontinuous non-coding features share an ID. Only the attributes
                    # used for locating a CDS parent must agree.
                    old_kind, old_fields = features[feature_id]
                    if old_kind != kind or old_fields.get("Parent") != fields.get("Parent"):
                        raise InputError(f"{path}:{number}: conflicting parent information for {feature_id!r}.")
                else:
                    features[feature_id] = (kind, fields)
    if not coding:
        raise InputError(f"{path}: no CDS features. CDS features are required to map protein IDs.")

    grouped = defaultdict(list)
    for piece, fields in coding:
        pid = first(fields, "protein_id")
        tid = first(fields, "transcript_id")
        targets = fields.get("Parent") or [tid or pid or first(fields, "ID")]
        for target in targets:
            if not target:
                raise InputError(f"{path}: a CDS is missing Parent, transcript_id, protein_id and ID.")
            kind = features.get(target, ("", {}))[0]
            grouped[(target, (tid or pid) if kind in {"gene", "pseudogene"} else "")].append((piece, fields))

    models = []
    for (target, isoform), chunks in grouped.items():
        kind, feature = features.get(target, ("", {}))
        parent_fields = features.get(first(feature, "Parent"), ("", {}))[1]
        pid_set = {first(f, "protein_id") for _, f in chunks} - {""}
        tid_set = {first(f, "transcript_id") for _, f in chunks} - {""}
        if len(pid_set) > 1 or len(tid_set) > 1:
            raise InputError(f"{path}: inconsistent protein_id/transcript_id for {target!r}.")
        pid = next(iter(pid_set), first(feature, "protein_id"))
        transcript = (next(iter(tid_set), "") or first(feature, "transcript_id")
                      or isoform or target)
        gene = (target if kind in {"gene", "pseudogene"} else first(feature, "Parent") or
                first(feature, "gene_id") or first(chunks[0][1], "gene_id") or target)
        gene_fields = features.get(gene, ("", {}))[1]
        all_aliases = {target, isoform, transcript, pid, gene}
        for source in (feature, parent_fields, gene_fields, *(parts for _, parts in chunks)):
            for key in ("ID", "Alias", "protein_id", "transcript_id", "gene_id", "locus_tag"):
                all_aliases.update(source.get(key, ()))
        # Permit NCBI prefixes when they resolve uniquely, while keeping exact aliases first.
        for alias in tuple(all_aliases):
            for prefix in ("rna-", "cds-", "gene-"):
                if alias.startswith(prefix):
                    all_aliases.add(alias[len(prefix):])
        parts = tuple(sorted({p for p, _ in chunks}, key=lambda x: (x.start, x.end),
                             reverse=chunks[0][0].strand == "-"))
        models.append(Model(target, gene, transcript, pid, frozenset(all_aliases - {""}), parts))
    return models


class Proteome:
    def __init__(self, species, annotation):
        self.species = species
        self.gff = annotation
        self.replicons = set()
        self.chromosomes = {}
        self.models = parse_gff(annotation, self.replicons, self.chromosomes)
        self.aliases = defaultdict(list)
        self.preferred = defaultdict(list)
        self.by_seqid = defaultdict(list)
        self.rejected = Counter()
        for model in self.models:
            if len({(part.seqid, part.strand) for part in model.segments}) == 1:
                self.by_seqid[model.seqid].append(model)
            else:
                self.rejected["mixed_sequences_or_strands"] += 1
                continue
            for name in model.aliases:
                self.aliases[name].append(model)
            for name in {model.transcript, model.protein_id, model.target} - {""}:
                self.preferred[name].append(model)

    def locate(self, gene_id):
        matches = self.preferred.get(gene_id) or self.aliases.get(gene_id, [])
        if not matches:
            return None
        if len({(m.gene, m.seqid, m.start, m.end, m.strand) for m in matches}) == 1:
            return matches[0]
        raise InputError(f"{self.species}: GFF identifier {gene_id!r} matches multiple CDS models. "
                         "Use unique transcript/protein IDs that match the OrthoFinder proteins.")


def extract(inputs, folder):
    genomes = {}
    with open_text(folder / "extraction.tsv", "w") as stream:
        out = tsv_writer(stream, ("species", "annotation", "cds_models", "cds_sequences", "rejected_models"))
        for species, annotation in inputs.items():
            LOG.info("Reading CDS coordinates: %s", species)
            genome = Proteome(species, annotation)
            genomes[species] = genome
            out.writerow((species, annotation, len(genome.models), len(genome.by_seqid), sum(genome.rejected.values())))
    return genomes


def inferred_chromosomes(genomes):
    mapping = {}
    for species, genome in genomes.items():
        labels = dict(genome.chromosomes)
        for seqid in genome.by_seqid:
            if seqid in labels:
                continue
            if re.fullmatch(r"chr(?:omosome)?[_-]?(?:[0-9]+|X|Y|Z|W)", seqid, re.I):
                labels[seqid] = seqid
            elif not re.match(r"^(?:scaffold|contig|chrUn|NW_|NT_|chrM(?:T)?$|MT$|mitochond|chloroplast)", seqid, re.I):
                raise InputError(f"{species}: unclear chromosome ID {seqid!r}. Provide --chromosome-info with the chromosome list.")
        if not labels.keys() & genome.by_seqid.keys() or len(set(labels.values())) != len(labels):
            raise InputError(f"{species}: missing or ambiguous chromosome labels. Provide --chromosome-info.")
        mapping[species] = labels
    return mapping
