# AWGDS

```text
  ###   #   #   ####  ####    ####
 #   #  #   #  #      #   #  #
 #####  # # #  #  ##  #   #   ###
 #   #  ## ##  #   #  #   #      #
 #   #  #   #   ###   ####   ####
```

**Ancient Whole-Genome Duplication Search**  
A command-line workflow for identifying candidate branches of ancient whole-genome duplication (WGD) using retained gene duplication and shared chromosome correspondences.

**Python ≥ 3.10 · Linux or WSL for the full analysis · One ranked result table**

[Installation](#installation) · [Quick start](#quick-start) · [Plotting](#plotting) · [Teleost 3R example](#teleost-3r-example) · [Outputs](#outputs) · [Input formats](#input-formats) · [Parameters](#parameters) · [Methods](#methods)

AWGDS links within-species A/B gene pairs to duplication events on the species tree. It calculates retained duplication density and uses the Abnormal Duplication Index (ADI) to screen internal branches. For each candidate branch, AWGDS uses an outgroup reference chromosome to test whether both sides of the branch share significant chromosome correspondences. It compares ancestor and descendant branches to assess whether they have evidence for independent events.

## Installation

Clone the repository and install AWGDS with Python 3.10 or later.

```bash
git clone https://github.com/veryxing565/AWGDS.git
cd AWGDS
python -m venv .venv
source .venv/bin/activate
python -m pip install .
awgds --version
awgds --help
```

For a downloaded release wheel, run `python -m pip install ./awgds-0.3.6-py3-none-any.whl` in your selected Python environment. `python -m awgds` is equivalent to the `awgds` command.

| Analysis | External executables |
| --- | --- |
| Fresh orthogroups and species tree | OrthoFinder, DIAMOND and the helper tools configured for that OrthoFinder installation |
| Pair similarity with reused OrthoFinder results | DIAMOND. A compatible `--diamond-hits` table can supply this evidence |
| Automatic dating with `--divergence-times` | IQ-TREE 3 with `--dating mcmctree`, PAML MCMCtree, and MAFFT for automatic alignments |
| Revalidation from saved pairs | Python dependencies installed with AWGDS |
| Plotting completed results | R with `Rscript` and the R package `svglite` |

Put the relevant executables on your `PATH` or pass their locations as [parameters](#parameters). Start OrthoFinder from the environment containing its helper programs. [OrthoFinder](https://orthofinder.github.io/OrthoFinder/tutorials/beginner-tutorial/) · [DIAMOND](https://github.com/bbuchfink/diamond) · [IQ-TREE dating](https://iqtree.github.io/doc/Dating) · [PAML](https://github.com/abacus-gene/paml) · [MAFFT](https://mafft.cbrc.jp/alignment/software/)

Install the optional graphics dependency in the R environment you will use for plotting. The examples were tested with R 4.4 and svglite 2.2.

```bash
Rscript --vanilla -e 'install.packages("svglite", repos="https://cloud.r-project.org")'
```

For a separate R environment, use `conda create -n awgds-plot -c conda-forge r-base r-svglite`. Activate that environment or pass its `Rscript` path to `awgds plot --rscript`. The scan and validation commands use their own dependencies. [svglite](https://svglite.r-lib.org/)

## Quick start

### 1. Run the whole analysis

```bash
awgds genomes/ annotations/ -o results/ --threads 16 \
  --chromosome-info chromosomes.txt
```

Use FASTA genomes and matching GFF3 files with CDS features. Each output directory must be new or empty. With a chromosome-only FASTA and GFF3 collection, omit `--chromosome-info`. With no dating input, AWGDS uses the original OrthoFinder branch lengths. Open `results/summary.tsv` when the run completes.

### 2. Reuse OrthoFinder and a dated tree

```bash
awgds genomes/ annotations/ -o dated_results/ --threads 16 \
  --orthofinder-results Results_Nov09/ \
  --chromosome-info chromosomes.txt \
  --time-tree clock=chronogram.nwk --time-unit Myr
```

For two clocks, repeat `--time-tree` and supply a common `--time-unit` or one unit per input. To date the species tree from calibration points or intervals, use `--divergence-times divergence_times.txt`. See [Dating inputs](#dating-inputs).

### 3. Revalidate the recommended branches

```bash
awgds validate results/ -o revalidated/ --threads 16 --wgd-local always
```

Point `validate` to the **full run directory**. It reads the saved ADI scores, labelled species tree and branch pairs, and uses the recorded genome, GFF3 and OrthoFinder membership inputs. It writes a unified `summary.tsv` with the original ADI ranking and the current WGD evidence. This also applies the updated validation to AWGDS 0.3.1 and earlier full runs. You can supply replacement paths when inputs from the same genome release have moved.

The help for each command starts with runnable examples and the required inputs and output. Run `awgds -h`, `awgds validate -h` or `awgds plot -h`.

## Plotting

```bash
awgds plot results/
awgds plot revalidated/ --figure tree --clock autocorrelated
awgds plot results/ --figure tree --outgroup Taxon_E --outgroup Taxon_F
awgds plot results/ --figure tree --rooting unrooted
awgds plot results/ --figure chromosomes --node N2 --all-chromosomes
```

`plot` runs separately after the analysis. Give it a completed scan or validation directory. It reads the saved summary, tree files and chromosome evidence, then writes `time_tree.svg` and `time_tree.pdf` under `RUN/figures/`. Each plotted chromosome panel has its own pair of files, such as `chromosome_correspondence_N2.svg` and `chromosome_correspondence_N2.pdf`. SVG labels are editable text. A repeated plot replaces the files for each plotted tree or node. `--figure tree` draws only the tree and `--figure chromosomes` draws only the chromosome panels. The command reports panels whose inputs are unavailable. For a moved validation output, use `--source-run DIR` to locate the original dating files.

**Time tree.** The independent-rates clock is preferred when available. Use `--clock NAME` to select another saved clock. The plot reads the archived input chronogram, the dated tree in an imported MCMCtree report, or the chronograms from the accepted MCMCtree chains. When both accepted trees are present, each branch length is their mean. Clades are mapped to the analysis tree so the original candidate branch identifiers and raw ADI values follow the correct edges. Red marks candidates retained by the final chromosome validation. Their age ranges span the start and end of the branches in the calibrated tree. Branches classified as ancestral or unresolved nested signals use ordinary tree styling. Other branches recommended by ADI are marked in blue.

The default midpoint root keeps all patristic distances. Supply one `--outgroup SPECIES` per tip in an outgroup separated by a single edge. `--rooting original` uses the analysis root. A rooted tree with equal root-to-tip distances has an age axis in Ma. When an alternative root changes those distances, the axis gives distance from the display root in Myr and WGD branch age ranges still come from the original chronogram. An unrooted phylogram shows a Myr scale bar. A time tree requires saved calibration.

**Chromosome correspondence.** The default export draws one figure per branch with final shared macrosynteny and a drawable comparison. When the run has no such status, the export draws the highest-ranked branch with drawable comparisons. Each panel displays the node name. The best recorded trio for a branch consists of one species from each daughter lineage and the outgroup between them. Trios are ranked by the number of reference chromosomes with passing shared evidence for the exact trio, then the sum of their phase-consistent families, followed by significant chromosome coverage across both sides. The selection uses the archived evidence, which retains one best shared comparison per reference chromosome. Dark connections identify the exact pairs in its shared evidence and lighter connections show the other significant pairs. Chromosome bars are schematic.

By default each row contains chromosomes with a significant link in the selected trio. `--all-chromosomes` also displays mapped chromosomes with no significant correspondence. Chromosomes take their highest supported category in this order: independently shared, shared, corresponding, and no correspondence. Independently shared chromosomes are shown when a confirmed descendant WGD has corresponding evidence distinct from a confirmed ancestor WGD. To use custom genome names, pass `--genome-labels FILE.tsv` with the columns `species` and `genome_id`. To draw a single branch, use `--node NODE`.

## Teleost 3R example

This run evaluates the ancient teleost genome duplication using eight teleosts and two outgroups, spotted gar and bowfin. Of the eight scored internal branches, only the teleost ancestor branch `N2` exceeded the ADI threshold.

| Result | Value |
| --- | --- |
| ADI for `N2` | 0.658085, rank 1 |
| ADI threshold | 0.595366 |
| Ingroup–outgroup combinations with significant correspondences | 16 of 16 tested |
| Spotted gar reference chromosomes with shared support | 22 of 29 testable |
| Bowfin reference chromosomes with shared support | 21 of 23 testable |
| Final status | `shared_macrosynteny` |

![Time tree for the 10-species teleost 3R dataset with N2 highlighted](examples/teleost_3r/figures/time_tree.svg)

![Chromosome correspondences for N2 with spotted gar in the middle row](examples/teleost_3r/figures/chromosome_correspondence_N2.svg)

The chromosome panel illustrates one trio selected for `N2`. The outgroup totals in the table combine support across all tested combinations for each outgroup. [Time tree PDF](examples/teleost_3r/figures/time_tree.pdf) · [Chromosome panel PDF](examples/teleost_3r/figures/chromosome_correspondence_N2.pdf)

The [plotting example](examples/teleost_3r/README.md) contains the saved 3R [branch summary](examples/teleost_3r/summary.tsv), [outgroup summary](examples/teleost_3r/chromosome_tests/outgroup_summary.tsv), and the files needed to redraw the figures with R.

```bash
awgds plot examples/teleost_3r/
awgds plot examples/teleost_3r/ --figure chromosomes --node N2
```

## Outputs

### The main result

**`summary.tsv`** contains one row per scored internal branch in ADI rank order. It includes branches below the recommendation threshold, with their WGD evaluation status.

| Columns | Contents |
| --- | --- |
| `rank`, `node`, `parent` | Order and labels from the rooted species tree |
| `density_unit`, `clock_density_<name>` | Unit and median retained duplication density for each clock |
| `adi_raw`, `adi_percent`, `recommended` | ADI, its relative 0–100 scale and whether the branch is an ADI candidate |
| `global_ratio`, `neighbor_ratio` | Conservative ratios against the whole-tree and neighboring-branch backgrounds |
| `wgd_result`, `wgd_diagnostic` | WGD chromosome evidence (`detected`, `not_detected`, or `NA`) and its fixed reason code |
| `wgd_significant_correspondences` | Sum of significant chromosome correspondences across tested ingroup–outgroup combinations |
| `wgd_independent_reference` | Reference used for the maximum number of independent shared chromosomes, when applicable |
| `wgd_status`, `wgd_macro_status` | Final validation outcome and the within-branch chromosome outcome before ancestor comparison |
| `wgd_ancestor_nodes`, `wgd_distinct_reference_chromosomes` | Ancestor branches considered and the largest number of reference chromosomes with distinct two-sided support in any one reference |
| `wgd_selected_references` | Selected outgroup species |
| `wgd_tested_target_reference_combinations`, `wgd_positive_target_reference_combinations`, `wgd_positive_pairs` | Ingroup–outgroup test counts and the combinations with at least one significant chromosome correspondence. Each entry uses `ingroup\|outgroup` |
| `wgd_reference_coverage` | Shared versus testable chromosomes for each reference, for example `Taxon_C=3/3;Taxon_E=2/4` |
| `wgd_best_reference`, `wgd_shared_reference_chromosomes`, `wgd_testable_reference_chromosomes`, `wgd_shared_chromosome_fraction` | The strongest reference and its chromosome evidence |
| `wgd_two_sided_references`, `wgd_left_eligible_targets`, `wgd_right_eligible_targets` | Availability of comparisons across the daughter split |
| `wgd_local_check`, `wgd_local_matches`, `wgd_local_target_pairs` | Local collinearity check status, match count and species pairs on opposite sides of the branch |

`detected` indicates that the applicable shared or independent chromosome threshold was met. `not_detected` indicates that two-sided comparisons were tested but the chromosome evidence did not support a WGD on the focal branch. This includes tests with zero significant correspondences. `NA` indicates that the chromosome test was skipped or could not assess both daughter lineages against a common reference. See `wgd_diagnostic` for the reason and the numeric columns for counts. An observed zero is recorded as `0`.

| `wgd_result` | Allowed `wgd_diagnostic` values |
| --- | --- |
| `detected` | `shared_threshold_met`, `independent_threshold_met` |
| `not_detected` | `no_significant_correspondence`, `shared_below_threshold`, `ancestral_signal`, `nested_signal_unresolved` |
| `NA` | `adi_not_scored`, `adi_below_threshold`, `validation_disabled`, `validation_pending`, `unusable_input`, `no_eligible_comparison`, `one_sided_coverage` |

In the legacy column `wgd_status`, `shared_macrosynteny` identifies branches retained as WGD candidates after ancestor comparison. `ancestral_macrosynteny` identifies branches whose matching links to the same ancestor reach the chromosome threshold and whose distinct links fall below it. `unresolved_nested_signal` identifies nested branches that pass the within-branch test and lack enough comparable evidence to reach either threshold. The within-branch evidence remains available for both nested statuses.

`no_broad_linkage_detected` means an eligible comparison fell below the within-branch coverage criterion. `insufficient_data` records limited chromosome or anchor coverage. `not_recommended`, `not_scored` and `validation_disabled` identify branches outside the validation run. `pending` marks a saved ADI checkpoint while validation is in progress or incomplete. A local check with zero matches has `0` in its match column. A skipped local check has `NA`.

### Retained files

```text
results/
|-- summary.tsv                         # Branch ranking and chromosome test status
|-- run.json                            # Settings, provenance, thresholds and output paths
|-- adi/
|   |-- orthogroups.tsv                  # Orthogroups used for ADI
|   |-- orthogroup_species_pairs.tsv.gz  # Co-retention observations across both sides
|   `-- retained_duplication_density.tsv
|-- chromosome_tests/
|   |-- species_selection.tsv
|   |-- chromosomes.tsv
|   |-- ingroup_outgroup_tests.tsv
|   |-- chromosome_correspondences.tsv.gz
|   |-- shared_chromosome_correspondences.tsv
|   `-- outgroup_summary.tsv
|-- figures/                             # SVG and PDF created by awgds plot
|-- logs/
|   |-- run.log                         # Banner, numbered stages and output paths
|   `-- tools/                          # Full logs for external programs, when run
`-- work/
    |-- inputs/                         # Genome/GFF paths, extraction report and input maps
    |-- orthofinder/                     # Complete OrthoFinder results from a fresh run
    |-- trees/                          # Rooted tree, archived time trees and dating runs
    |-- similarity/                     # Reusable DIAMOND hits and optional raw search files
    `-- branches/
        |-- pairs/                       # One compressed A/B gene-pair table per node
        |-- branch_taxa.tsv              # Taxa on the two sides of each split
        |-- branch_counts.tsv            # Counts by gene-pair screening step
        `-- events.tsv.gz                # Duplication event and pair evidence
```

| Path | What to keep it for |
| --- | --- |
| `run.json` | Run status, version, input provenance, clock models, ADI threshold and relative result paths in `outputs`. Check for `"status": "completed"` before using a final run |
| `work/inputs/input_files.tsv`, `extraction.tsv` and optional maps | Genome and annotation provenance. Fresh OrthoFinder inputs are available in `work/inputs/proteins/` |
| `work/orthofinder/` | OrthoFinder's native result directory, including the original labels, memberships and duplication calls. In reuse mode the original result path is recorded in `run.json` |
| `work/trees/species_tree.nwk` | Labelled rooted species tree used for branch assignments |
| `work/trees/imported/`, `work/trees/mcmctree/` | Saved time-tree inputs, compressed imported posterior traces and diagnostics, or generated dated trees, calibration settings, alignments and chains |
| `work/similarity/diamond_hits.tsv.gz` | Candidate hits suitable for `--diamond-hits` with the same eligible genes and search settings. `--keep-search` keeps candidate FASTAs, identifier maps, databases and native hits under `work/similarity/raw/` |
| `work/branches/pairs/<node>.pairs.tsv.gz` | A/B IDs, species, orthogroup, gene-tree split, GFF3 coordinates, replicons and hit metrics. `used_in_adi=1` marks pairs from contributing events in the common ADI panel |
| `adi/orthogroups.tsv` and `adi/orthogroup_species_pairs.tsv.gz` | Orthogroups in the ADI set and their observations of shared retained duplication for species pairs |
| `adi/retained_duplication_density.tsv` | Per-clock branch lengths, retained duplication density intervals and ADI backgrounds |
| `chromosome_tests/species_selection.tsv` and `chromosome_tests/chromosomes.tsv` | Ingroup and outgroup selection and the sequence-to-chromosome assignments |
| `chromosome_tests/ingroup_outgroup_tests.tsv` | Orthogroup anchor counts, eligibility and counts of significant correspondences for each species comparison |
| `chromosome_tests/chromosome_correspondences.tsv.gz` | One reference chromosome and two ingroup chromosomes per correspondence, with observed weight, max-adjusted permutation P-value and significance |
| `chromosome_tests/shared_chromosome_correspondences.tsv` | Correspondences on both sides with matching duplication events and A/B copy orientation, plus an independent comparison when separately supported |
| `chromosome_tests/outgroup_summary.tsv` | Testable and shared reference chromosomes, overlap with ancestor branches and support for distinct correspondences |
| `chromosome_tests/local_collinearity.tsv` | Matched short collinear chains, including node, species, ranges and duplication events. Created when the local check runs |
| `chromosome_tests/matched_orthogroups.tsv` | Optional comparisons across branches after matching the number of orthogroups |
| `figures/` | Time tree and one chromosome panel per plotted node, each in SVG and PDF |

The chromosome test directory appears when at least one ADI candidate is evaluated. Dating and raw search directories appear when the corresponding options are used. Revalidation writes its own `summary.tsv` and `chromosome_tests/`. Its `run.json` points to the original full run for the ADI details, gene pairs and dated tree. AWGDS reads earlier output layouts for `validate` and `plot`.

## Input formats

### Genome FASTA and GFF3

AWGDS searches the two input directories recursively. The case-sensitive species key is the filename prefix before the first dot. For example, `Taxon_A.softmasked.fna.gz` matches `Taxon_A.longest.gff3`. Species keys start with a letter or digit and may contain letters, digits, underscores and hyphens. Provide one genome and one GFF3 per key, with at least four species for the branch comparison.

FASTA extensions are `.fna`, `.fa`, `.fasta` and `.fas`. Annotation extensions are `.gff3` and `.gff`. Both accept a final `.gz`. Use the FASTA header's first token as the GFF3 sequence ID. The GFF3 should contain phased CDS records and gene/transcript relationships. Here is one record of each format.

```text
>chr01 Taxon_A
ATGGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTTAA
```

```text
##gff-version 3
chr01	Example	gene	1	66	.	+	.	ID=g1
chr01	Example	mRNA	1	66	.	+	.	ID=g1.t1;Parent=g1
chr01	Example	CDS	1	66	.	+	0	Parent=g1.t1
```

For a fresh run, the longest usable CDS translation per gene is selected. Reuse assemblies and annotations from the same releases used to generate the OrthoFinder proteins. [GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)

### Chromosome assignments

`--chromosome-info` accepts a whitespace-delimited whitelist with an optional header. Enter a species key or genome basename and the exact FASTA sequence ID. An optional third column gives the chromosome label and can join components assigned to the same chromosome.

```text
species	seqid	chromosome
Taxon_A	CM012345.1	chr01
Taxon_A	CM012346.1	chr02
Taxon_B	chr01	chr01
Taxon_B	chr02	chr02
```

In whitelist mode, omitted sequences remain unassigned. Without a whitelist or replicon map, AWGDS assumes all supplied FASTA sequences are chromosomes. [Chromosome whitelist example](examples/chromosomes.txt) · [Legacy replicon map example](examples/replicon_map.tsv)

### Reusable orthogroups and protein hits

`--orthofinder-results` points to an OrthoFinder result directory with the labelled species tree, duplication calls and orthogroup tables. These paths are standard.

```text
Results_Nov09/
|-- Species_Tree/SpeciesTree_rooted_node_labels.txt
|-- Gene_Duplication_Events/Duplications.tsv
|-- Orthogroups/Orthogroups.tsv
|-- Orthogroups/Orthogroups.GeneCount.tsv
`-- WorkingDirectory/                   # Archived protein FASTAs, when available
```

The species-tree tips and orthogroup columns must match the genome keys. Chromosome verification uses orthogroup membership to anchor outgroup singleton genes. AWGDS can reuse the archived protein sequences in a complete `WorkingDirectory`. Pass `--gene-id-map` to resolve individual OrthoFinder IDs against your annotation.

```text
species	orthofinder_id	gff_id
Taxon_A	old_transcript_100	g1.t1
```

`--diamond-hits` accepts AWGDS's normalized hit export. `species`, `gene1`, `gene2`, `evalue` and `bitscore` are required. Identity and query/subject coverage are percentages and support the corresponding filters.

```text
species	gene1	gene2	evalue	bitscore	pident	qcov	scov
Taxon_A	g1.t1	g2.t1	1e-30	142	61.5	93	91
```

[ID map example](examples/gene_id_map.tsv)

### Dating inputs

**Fixed trees.** `--time-tree` accepts a dated, rooted Newick tree, a FigTree/NEXUS tree or the dated mean tree in an MCMCtree report. Supply `--time-unit` as `years`, `kyr`, `Myr`, `100Myr` or `Gyr`. Target species must be present. After extra tips are pruned, the rooted clades must agree with the OrthoFinder tree and the projected time tree must be ultrametric.

```newick
((Taxon_A:5,Taxon_B:5):10,(Taxon_C:5,Taxon_D:5):10);
```

**Posterior draws.** Provide the matching MCMCtree report and its comma-separated traces to propagate dating uncertainty. The report must include the numbered tree and the traces must contain its age columns, such as `t_n9`. Supply the report's original length unit.

```bash
awgds genomes/ annotations/ -o posterior_run/ \
  --orthofinder-results Results_Nov09/ \
  --mcmc-posterior independent dating/clock2_chain1/mcmctree.out \
    dating/clock2_chain1/mcmc.txt,dating/clock2_chain2/mcmc.txt \
  --time-unit 100Myr
```

When mixing fixed trees and posterior bundles, list repeatable units in the order of the fixed trees followed by the posterior bundles. A single unit applies to all inputs.

**Calibrations.** `--divergence-times` takes a tab-separated table. In each row, `species_a` and `species_b` define the calibrated MRCA. Supply both `min_mya` and `max_mya` or a positive `age_mya`. By default, a point age becomes a soft interval of ±20%. The root needs either a calibration row or `--root-max-mya`. An optional `source` column records where an age came from.

```text
species_a	species_b	age_mya	min_mya	max_mya	source
Taxon_A	Taxon_D		170	260	Illustrative root range
Taxon_A	Taxon_B	100			Illustrative point age
```

AWGDS uses all complete single-copy groups for the MAFFT and IQ-TREE alignment workflow by default. `--dating-alignment` accepts a pre-aligned protein FASTA or relaxed PHYLIP with one record per sampled species. [Calibration example](examples/divergence_times.txt)

For automatic dating, each clock starts with two independent chains, each with 1,000,000 burn-in iterations and 1,000,000 saved draws. Before calculating ADI, AWGDS checks split R-hat for every internal node age and every scored branch duration. A duration is calculated from the parent and daughter ages in the same posterior draw. When a diagnostic is unavailable or exceeds 1.05, AWGDS reruns the affected clock with two new seeds and doubles both burn-in and saved draws. It reuses the alignment, tree and Hessian. After three unsuccessful retries, the run stops before ADI and records the failed checks. The per-attempt diagnostics and `sampling_attempts.tsv` are saved in `work/trees/mcmctree/`. Imported traces also receive both diagnostics and warnings where applicable.

## Parameters

Run `awgds --help` for the full workflow or `awgds validate --help` for validation of a saved run.

<details>
<summary><strong>Inputs and execution</strong></summary>

| Argument | Default | Purpose |
| --- | --- | --- |
| `GENOMES`, `GFFS` | Required | Folders containing matched genome and annotation files |
| `RUN` | Required for `validate` | Saved full-run directory |
| `-o`, `--outdir DIR` | Required | New or empty output directory |
| `-t`, `--threads N` | Up to 8 | Threads for each parallel stage |
| `-h`, `--help` | — | Display command help |
| `--version` | — | Display the AWGDS version |
| `--genomes DIR`, `--annotations DIR` | Saved source paths | In `validate`, supply both to repoint to matching genome and GFF3 folders |
| `--orthofinder-results DIR` | Fresh OrthoFinder run | Reuse complete results, or override the saved location in `validate` |
| `--species-tree TREE` | Inferred by OrthoFinder | Supply a rooted, bifurcating species tree for a fresh run |
| `--orthofinder-arg TOKEN` | None | Repeat to pass tokens to fresh OrthoFinder. Example `--orthofinder-arg=-ST --orthofinder-arg=astral-pro` |
| `--orthofinder EXE`, `--diamond EXE` | `orthofinder`, `diamond` | Select executable names or paths |
| `--protein-id {transcript,protein,gene}` | `transcript` | IDs in fresh protein FASTAs |
| `--prefix-protein-ids` | Off | Prefix fresh FASTA protein IDs with the species key |
| `--genetic-code INT` | `1` | Default NCBI translation table. CDS-level `transl_table` takes precedence |
| `--min-protein-aa N` | `20` | Minimum usable protein length |
| `--retranslate` | Off | Derive proteins from CDS when reusing OrthoFinder results |
| `--gene-id-map TSV` | None | Resolve alternate gene IDs, or override the recorded map in `validate` |
| `--allow-unmapped-genes` | Off | Permit saved IDs with missing coordinates when enabled filters allow them |

</details>

<details>
<summary><strong>Gene-pair filters and chromosomes</strong></summary>

| Argument | Default | Purpose |
| --- | --- | --- |
| `--same-og` / `--no-same-og` | On | Require membership in the orthogroup named by the duplication record |
| `--cross-replicon` / `--no-cross-replicon` | On | Require the two genes to lie on different assigned chromosome or sequence IDs during candidate filtering |
| `--require-diamond` / `--no-require-diamond` | On | Require the branch-pair similarity hit. Fresh OrthoFinder still uses DIAMOND for its own search |
| `--cross-daughters` / `--no-cross-daughters` | On | Export only events with accepted A/B pairs on both daughter sides. One-sided events remain outside ADI |
| `--min-dup-support FRAC` | `0` | Minimum OrthoFinder duplication support on the 0–1 scale |
| `--family-occupancy FRAC` | `1` | Minimum fraction of sampled species represented in the common ADI group panel |
| `--chromosome-info TXT` | None | Use an explicit chromosome whitelist and optional chromosome labels |
| `--replicon-map TSV` | None | Use the legacy partial map with `species`, `seqid` and `replicon` columns |
| `--assume-chromosomes` | Off | In `validate`, use all input sequence IDs in place of the saved chromosome map |
| `--diamond-hits TSV` | New DIAMOND search | Read saved candidate hits |
| `--evalue E` | `1e-5` | Maximum DIAMOND E-value |
| `--min-identity PCT` | `0` | Minimum DIAMOND identity percent |
| `--min-coverage PCT` | `0` | Minimum percent coverage of each protein |
| `--max-targets N` | `0` | Cap hits per query. Zero retains all passing targets |
| `--rbh` | Off | Keep reciprocal best eligible pairs, ranked by bit score, E-value, then ID |
| `--keep-search` | Off | Retain native DIAMOND inputs, ID maps, databases and results |

An updated chromosome whitelist in `validate` operates on the candidate pairs already present in the saved run. During a full run, chromosome assignments apply to both candidate filtering and validation. The macro test always uses pairs on different chromosomes. Same-chromosome pairs can enter the fallback local check when the original full run includes them via `--no-cross-replicon`.

</details>

<details>
<summary><strong>Time trees and ADI</strong></summary>

| Argument | Default | Purpose |
| --- | --- | --- |
| `--time-tree [NAME=]TREE` | None | Dated Newick, NEXUS/FigTree or MCMCtree mean tree. Repeatable |
| `--mcmc-posterior NAME REPORT TRACE[,TRACE]` | None | Numbered MCMCtree report with one or more traces. Repeatable |
| `--time-unit UNIT` | Required for imported dates | `years`, `kyr`, `Myr`, `100Myr` or `Gyr` |
| `--divergence-times TXT` | None | Calibrate the species tree from MRCA ages |
| `--point-age-width FRAC` | `0.2` | Fraction of a point age on each side of its soft interval |
| `--root-max-mya AGE` | None | Root age upper bound when the table has no root calibration |
| `--dating-alignment FILE` | Auto-align single-copy families | Use a supplied protein alignment |
| `--dating-max-ogs N` | `0` | Select at most this many single-copy orthogroups. Zero uses all |
| `--dating-model MODEL` | `LG+F+G4` | IQ-TREE protein model for dating |
| `--dating-clock {both,independent,autocorrelated}` | `both` | Clock models for calibration, with two chains per clock |
| `--mcmc-burnin N` | `1000000` | Initial burn-in iterations per chain |
| `--mcmc-samples N` | `1000000` | Initial saved samples per chain |
| `--mcmc-sample-every N` | `20` | Iterations between saved MCMC samples |
| `--mcmc-max-rhat R` | `1.05` | Maximum split R-hat for ages and durations from automatic dating |
| `--mcmc-max-retries N` | `3` | Sampling retries per clock with a twofold increase in chain length |
| `--iqtree EXE`, `--mafft EXE`, `--mcmctree EXE` | `iqtree3`, `mafft`, `mcmctree` | Executable names or paths for dating |
| `--bootstrap N` | `12000` | ADI family replicates |
| `--seed N` | `410611` | Reproducible random seed. Revalidation inherits the source seed by default |

</details>

<details>
<summary><strong>WGD validation</strong></summary>

| Argument | Default | Purpose |
| --- | --- | --- |
| `--wgd-validation` / `--no-wgd-validation` | On | Run or skip chromosome validation after ranking |
| `--wgd-permutations N` | `1999` | Permutations per target/reference comparison |
| `--wgd-alpha P` | `0.05` | Strict threshold for within-comparison max-adjusted P |
| `--wgd-min-anchor-families N` | `20` | Minimum shared families for a target/reference test |
| `--wgd-min-link-families N` | `5` | Minimum sum of family weights for a chromosome link |
| `--wgd-min-shared-events N` | `3` | Minimum common events with coherent A/B orientation across daughter sides |
| `--wgd-min-shared-chromosomes N` | `2` | Minimum matching reference chromosomes for shared macrosynteny |
| `--wgd-min-placed-fraction FRAC` | `0.5` | Minimum fraction of coding loci on assigned chromosomes |
| `--wgd-max-references N` | `4` | Maximum selected outgroups per branch. Zero uses all eligible outgroups |
| `--wgd-max-outgroup-depth N` | `0` | Limit successive sister clades searched. Zero searches all depths |
| `--wgd-exclude-outgroup SPECIES` | None | Exclude a specified reference species. Repeatable |
| `--wgd-local {fallback,always,off}` | `fallback` | Run local chains after insufficient macro evidence, on every recommended branch, or skip them |
| `--wgd-local-gap N` | `25` | Maximum annotated coding loci between adjacent ordered anchors |
| `--wgd-local-min-chain N` | `5` | Minimum distinct families per local chain |
| `--wgd-matched-draws N` | `0` | Enable family-count-matched resampling for the same comparison on multiple branches |
| `--wgd-matched-permutations N` | `499` | Permutations per matched resample |

</details>

## Methods

1. **Screen A/B gene pairs.** AWGDS reads the two child clades of each OrthoFinder duplication event and screens gene pairs within each descendant species. By default, the genes belong to the same orthogroup, satisfy the DIAMOND similarity criterion and occur on different chromosomes or scaffolds. The event must have a qualifying pair on each side of the branch.
2. **Calculate ADI.** For each species pair across the two sides of a branch, an orthogroup contributes once if both species retain a qualifying gene pair from the same duplication event. AWGDS averages counts over species pairs and divides by the branch length and the size of the common orthogroup set to obtain retained duplication density per 1,000 orthogroups. Orthogroup bootstraps and, when provided, joint posterior branch lengths give density intervals. ADI compares the branch's lower density limit to global and neighboring-branch backgrounds based on upper density limits. It takes the smaller ratio across clock models for each valid background and the larger ratio across backgrounds. An ADI above `Q3 + 1.5 × IQR` identifies a candidate branch.
3. **Test chromosome correspondences.** A single-copy gene in the outgroup anchors its orthogroup to a reference chromosome. The orthogroup's weight is divided across the supported pairs of ingroup chromosomes. A max-statistic permutation assesses each correspondence in an ingroup–outgroup comparison. Shared chromosome evidence requires matching duplication events and consistent A/B copy orientation in descendants on both sides of the branch. AWGDS can also check for shared local collinearity.
4. **Compare ancestor and descendant branches.** AWGDS checks whether both sides of a descendant branch reproduce correspondences already observed for the same ancestor branch, outgroup, and reference chromosome. A reference chromosome provides distinct support if comparable correspondences exist for all retained ancestors and both descendant sides have different ingroup chromosome pairs. The shared chromosome threshold is applied within each outgroup to assess evidence for an independent WGD.

ADI describes enrichment of detectable retained duplication. The permutation P-values assess individual chromosome correspondences. Branch-level chromosome evidence depends on shared support across both sides and the ancestor comparison. Copy loss, chromosome rearrangement, gene-family reconstruction, assemblies and species sampling all affect detection.

## Troubleshooting

| Message or result | What to check |
| --- | --- |
| Species names differ | FASTA and GFF3 filename prefixes, tree tip labels and orthogroup column names, including case |
| Missing or non-positive branch lengths | Use a compatible rooted tree with positive internal branch lengths or supply explicit time inputs |
| No recommendable ADI scores | Check the shared family panel, candidate filters and retained A/B pairs in `work/branches/branch_counts.tsv` |
| Limited chromosome evidence | Check the whitelist and `chromosome_tests/species_selection.tsv` for eligible outgroups and species on both sides of the branch |
| An external command failed | Open the command-specific log under `logs/tools/` and check the executable and its dependencies |

To run the regression tests from the source tree after installation:

```bash
python -m unittest discover -s tests -v
```

## Citation

Record the AWGDS version or commit, the command line and the saved `run.json` when reporting results. Cite the methods used for the underlying analyses. [OrthoFinder](https://doi.org/10.1186/s13059-019-1832-y) · [DIAMOND](https://doi.org/10.1038/s41592-021-01101-x) · [Comparative macrosynteny](https://pmc.ncbi.nlm.nih.gov/articles/PMC7145513/) · [NIST boxplot fences](https://www.itl.nist.gov/div898/handbook/prc/section1/prc16.htm)

## License

AWGDS source code is available under the [MIT License](LICENSE).
