"""Create synthetic inputs and verify the installed AWGDS CLI, DIAMOND and R."""
import csv
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

from fixture import SPECIES, write
from test_wgd import data, table


def inputs(root, pattern=None):
    results = data(root, pattern=pattern)
    wd = results / "WorkingDirectory"
    write(wd / "SpeciesIDs.txt", "".join(f"{i}: {s}.fa\n" for i, s in enumerate(SPECIES)))
    with (results / "Orthogroups/Orthogroups.tsv").open() as stream:
        members = list(csv.DictReader(stream, delimiter="\t"))
    seqids = []
    for i, species in enumerate(SPECIES):
        records = []
        for row in members:
            rng = random.Random(row["Orthogroup"])
            aa = "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=100))
            for gene in row[species].split(", "):
                key = f"{i}_{len(records)}"
                seqids.append(f"{key}: {gene}\n")
                records.append(f">{key}\n{aa}\n")
        write(wd / f"Species{i}.fa", "".join(records))
    write(wd / "SequenceIDs.txt", "".join(seqids))
    write(root / "chromosomes.tsv", "species\tseqid\n" + "".join(
        f"{s}\tchr{k}\n" for s in SPECIES for k in range(1, 10 if pattern and s in SPECIES[:2] else 7)))
    return results


def check(root):
    of = inputs(root)
    out = root / "results"
    subprocess.run(["awgds", root / "gff", of, "-c", root / "chromosomes.tsv", "-o", out], check=True)
    assert {p.name for p in out.iterdir()} == {
        "summary.tsv", "chromosome_correspondences.tsv"}
    assert [r["branch"] for r in table(out / "summary.tsv") if r["WGD_assessment"] == "Candidate WGD"] == ["N2"]
    subprocess.run(["awgds", "plot", of, out], check=True)
    figures = out / "figures"
    for name in ("species_tree", "chromosome_correspondence_N2"):
        assert (figures / (name + ".pdf")).read_bytes().startswith(b"%PDF-")
        svg = ET.parse(figures / (name + ".svg"))
        assert "N2" in "".join(svg.getroot().itertext())
    # No passing events: only the tree should be drawn, with no invented labels.
    no_hits = root / "no_hits"
    subprocess.run(["awgds", root / "gff", of, "-o", no_hits, "--min-protein-aa", "150"], check=True)
    assert {p.name for p in no_hits.iterdir()} == {"summary.tsv"}
    assert all(row["WGD_assessment"].startswith("Not tested") for row in table(no_hits / "summary.tsv"))
    subprocess.run(["awgds", "plot", of, no_hits], check=True)
    assert {p.name for p in (no_hits / "figures").iterdir()} == {"species_tree.svg", "species_tree.pdf"}
    assert not list(root.rglob(".awgds-*"))
    for pattern, size in (("consistent", 3), ("conflict", 2)):
        case = root / pattern
        source = inputs(case, pattern)
        dest = case / "results"
        subprocess.run(["awgds", case / "gff", source, "-c", case / "chromosomes.tsv",
                        "-o", dest], check=True)
        row = next(r for r in table(dest / "summary.tsv") if r["branch"] == "N2")
        assert row["WGD_assessment"] == "Candidate WGD", row
        assert row["chromosome_correspondence"] == f"1:{size}" and row["supporting_outgroup_chromosomes"] == "3", row
        subprocess.run(["awgds", "plot", source, dest], check=True)
        svg = ET.parse(dest / "figures/chromosome_correspondence_N2.svg")
        assert "".join(svg.getroot().itertext()).count(f"[1:{size}]") == 3
        thick = [e for e in svg.iter() if e.tag.endswith("polyline") and
                 "#285F9F" in e.get("style", "").upper()]
        assert len(thick) == 6 * size, len(thick)
        print(f"{pattern} case passed, 1:{size} across three reference chromosomes")
    print("Installed CLI, DIAMOND, chromosome test, SVG and PDF checks passed.")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="AWGDS smoke ") as folder:
        check(Path(folder))
