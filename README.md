# AWGDS: A tool for detecting and phylogenetically locating whole-genome duplication (WGD) events

```text
  ###   #   #   ####  ####    ####
 #   #  #   #  #      #   #  #
 #####  # # #  #  ##  #   #   ###
 #   #  ## ##  #   #  #   #      #
 #   #  #   #   ###   ####   ####
```

A command-line workflow for identifying candidate branches of ancient whole-genome duplication (WGD) events using retained gene duplication signals and shared chromosome correspondences.

**Python ≥ 3.10 · Linux required for the full analysis**

[Installation](#installation) · [Quick start](#quick-start) · [Plotting](#plotting) · [Teleost 3R example](#teleost-3r-example) · [Outputs](#outputs) · [Input formats](#input-formats) · [Parameters](#parameters)

## Installation

1. Create and activate the Conda environment
```bash
conda create -n awgds --override-channels -c conda-forge -c bioconda --strict-channel-priority python=3.12 git pip 'setuptools>=77.0.3' wheel 'biopython>=1.81' 'numpy>=1.24' 'threadpoolctl>=3.1' orthofinder=3.2 mcl famsa fasttree diamond=2.2.8 iqtree=3.1.4 mafft paml=4.10.10 r-base r-svglite=2.2.2
conda activate awgds
```
2. Install AWGDS 0.3.6
```bash
git clone https://github.com/veryxing565/AWGDS.git
cd AWGDS
python -m pip install --no-build-isolation --no-deps .
```
3. Verify the installation
```bash
awgds –version
```
Fresh runs use OrthoFinder with MCL, FAMSA and FastTree, plus DIAMOND, IQ-TREE 3 with MCMCtree dating support, MAFFT and PAML MCMCtree. The analysis environment used Python 3.12.16, Biopython 1.88, NumPy 2.5.4, threadpoolctl 3.7.0, OrthoFinder 3.2, MCL 22-282, FAMSA 2.4.1, FastTree 2.2.0, DIAMOND 2.2.8, IQ-TREE 3.1.4, MAFFT 7.526, PAML 4.10.10, R 4.4.3 and svglite 2.2.2.

## Quick start

### 1. Run the whole analysis

```bash
awgds genomes/ annotations/ -o results/ --threads 16 \
  --chromosome-info chromosomes.txt
```

If the FASTA and GFF3 files contain only chromosome-level sequences and their corresponding annotations, the `--chromosome-info` parameter can be omitted.

### 2. Reuse OrthoFinder and a dated tree

```bash
awgds genomes/ annotations/ -o dated_results/ --threads 16 \
  --orthofinder-results Results_Nov09/ \
  --chromosome-info chromosomes.txt \
  --time-tree clock=chronogram.nwk --time-unit Myr
```

## Plotting

```bash
awgds plot results/
awgds plot results/ --outgroup Taxon_E --outgroup Taxon_F
```

The `plot` command runs separately after the analysis and takes a completed run directory as input. It generates `time_tree.svg` and `time_tree.pdf` under `RUN/figures/`. For nodes that pass chromosome validation, AWGDS selects the best species combination to generate chromosome correspondence plots, such as `chromosome_correspondence_N2.svg` and `chromosome_correspondence_N2.pdf`. Use `--figure tree` to plot only the species tree and `--figure chromosomes` to plot only the chromosome correspondence panels. Use `--source-run DIR` to locate the original dating files. Repeat `--outgroup SPECIES` to specify each species in the outgroup.

## Teleost 3R example

Eight teleost species and two outgroups (spotted gar and bowfin) were used to evaluate the ancient teleost whole-genome duplication event. Of the eight internal branches scored by ADI, only the teleost ancestor branch `N2` exceeded the ADI threshold and passed chromosome validation.

| Result | Value |
| --- | --- |
| ADI for `N2` | 0.658085, rank 1 |
| ADI threshold | 0.595366 |
| Ingroup–outgroup combinations with significant chromosome correspondences | 16 of 16 tested |
| Spotted gar reference chromosomes with shared support | 22 of 29 testable |
| Bowfin reference chromosomes with shared support | 21 of 23 testable |
| Final status | `shared_macrosynteny` |

![Time tree for the 10-species teleost 3R dataset with N2 highlighted](examples/teleost_3r/figures/time_tree.svg)

![Chromosome correspondences for N2 with spotted gar in the middle row](examples/teleost_3r/figures/chromosome_correspondence_N2.svg)

[Time tree PDF](examples/teleost_3r/figures/time_tree.pdf) · [Chromosome correspondence panel PDF](examples/teleost_3r/figures/chromosome_correspondence_N2.pdf)

The [plotting example](examples/teleost_3r/README.md) contains the saved 3R [branch summary](examples/teleost_3r/summary.tsv), [outgroup summary](examples/teleost_3r/chromosome_tests/outgroup_summary.tsv), and the files required to reproduce these figures using R.

## Outputs

### The main result

**`summary.tsv`** contains one row per scored internal branch in ADI rank order, including branches below the recommendation threshold and their WGD evaluation status. It also provides detailed chromosome validation results.

| Columns | Contents |
| --- | --- |
| `rank`, `node`, `parent` | Branch rank and node and parent labels from the rooted species tree |
| `density_unit`, `clock_density_<name>` | Density unit and median retained duplication density under each molecular clock model |
| `adi_raw`, `adi_percent`, `recommended` | Raw ADI value, ADI rescaled to a relative 0–100 scale, and whether the branch is recommended as an ADI candidate |
| `global_ratio`, `neighbor_ratio` | Conservative ratios against the whole-tree and neighboring-branch backgrounds |
| `wgd_result`, `wgd_diagnostic` | WGD chromosome evidence (`detected`, `not_detected`, or `NA`) and the corresponding fixed reason code |
| `wgd_significant_correspondences` | Total number of significant chromosome correspondences across all tested ingroup–outgroup combinations |
| `wgd_independent_reference` | Reference species with the highest number of independently shared chromosomes, when applicable |
| `wgd_status`, `wgd_macro_status` | Final validation outcome and within-branch chromosome validation outcome before ancestor comparison |
| `wgd_ancestor_nodes`, `wgd_distinct_reference_chromosomes` | Ancestor branches included in the comparison and the maximum number of reference chromosomes with distinct two-sided support in any single reference species |
| `wgd_selected_references` | Selected outgroup reference species |
| `wgd_tested_target_reference_combinations`, `wgd_positive_target_reference_combinations`, `wgd_positive_pairs` | Number of tested ingroup–outgroup combinations, number of combinations with at least one significant chromosome correspondence, and the corresponding combinations. Each entry uses the `ingroup\|outgroup` format |
| `wgd_reference_coverage` | Ratio of chromosomes with shared support to testable chromosomes for each reference species, for example `Taxon_C=3/3;Taxon_E=2/4` |
| `wgd_best_reference`, `wgd_shared_reference_chromosomes`, `wgd_testable_reference_chromosomes`, `wgd_shared_chromosome_fraction` | Reference species with the strongest evidence, its number of shared reference chromosomes, number of testable reference chromosomes, and shared chromosome fraction |
| `wgd_two_sided_references`, `wgd_left_eligible_targets`, `wgd_right_eligible_targets` | Availability of reference species and eligible target species for comparisons across the two daughter lineages |
| `wgd_local_check`, `wgd_local_matches`, `wgd_local_target_pairs` | Local collinearity validation status, number of matches, and tested species pairs on opposite sides of the branch |

`detected` indicates that the branch passed chromosome validation, supporting a potential WGD event on that internal branch. `not_detected` indicates that the chromosome evidence does not support a WGD event on the focal branch.

| `wgd_result` | Allowed `wgd_diagnostic` values |
| --- | --- |
| `detected` | `shared_threshold_met`, `independent_threshold_met` |
| `not_detected` | `no_significant_correspondence`, `shared_below_threshold`, `ancestral_signal`, `nested_signal_unresolved` |
| `NA` | `adi_not_scored`, `adi_below_threshold`, `validation_disabled`, `validation_pending`, `unusable_input`, `no_eligible_comparison`, `one_sided_coverage` |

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

For a fresh run, the longest usable CDS translation per gene is selected. Reuse assemblies and annotations from the same releases used to generate the OrthoFinder proteins. 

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

### Reusable orthogroups

`--orthofinder-results` specifies the OrthoFinder results directory.

### Dating inputs

**Fixed time trees.** `--time-tree` accepts a dated, rooted Newick tree, a FigTree/NEXUS tree, or the dated mean tree from an MCMCtree report. Use `--time-unit` to specify the time unit: `years`, `kyr`, `Myr`, `100Myr`, or `Gyr`. The time tree must contain all target species. After pruning extra tips, the rooted clades must agree with the OrthoFinder species tree, and the projected time tree must be ultrametric.

```newick
((Taxon_A:5,Taxon_B:5):10,(Taxon_C:5,Taxon_D:5):10);
```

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

## Citation

Record the AWGDS version or commit, the command line and the saved `run.json` when reporting results. Cite the methods used for the underlying analyses. [OrthoFinder](https://doi.org/10.1186/s13059-019-1832-y) · [DIAMOND](https://doi.org/10.1038/s41592-021-01101-x) · [Comparative macrosynteny](https://pmc.ncbi.nlm.nih.gov/articles/PMC7145513/) · [NIST boxplot fences](https://www.itl.nist.gov/div898/handbook/prc/section1/prc16.htm)

## License

AWGDS source code is available under the [MIT License](LICENSE).
