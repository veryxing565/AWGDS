# Teleost 3R plotting example

This example uses saved AWGDS results from eight teleost species and two outgroups. The ADI and dating results came from a completed AWGDS 0.3.1 scan. Chromosome tests came from its AWGDS 0.3.2 revalidation. The files use the current output layout, and the figures were redrawn with AWGDS 0.3.4.

`summary.tsv` ranks the eight internal branches. The teleost ancestor `N2` had ADI 0.658085 against a cutoff of 0.595366. All 16 tested ingroup–outgroup combinations for `N2` had a significant chromosome correspondence. Across the tested combinations, 22 of 29 testable reference chromosomes in spotted gar and 21 of 23 in bowfin had shared support across the two sides of `N2`.

The [chromosome panel](figures/chromosome_correspondence_N2.svg) shows the comparison of `Megalops_cyprinoides` and `Clupea_harengus` with `Lepisosteus_oculatus` as the outgroup. It uses the evidence for that trio. The [outgroup summary](chromosome_tests/outgroup_summary.tsv) covers all tested combinations. The red span on the [time tree](figures/time_tree.svg) gives the age range of the candidate branch.

## Redraw the figures

Install AWGDS and R with `svglite` as described in the [main README](../../README.md). From the repository root, run

```bash
awgds plot examples/teleost_3r/
awgds plot examples/teleost_3r/ --figure chromosomes --node N2 --all-chromosomes
```

The folder includes the labelled species tree, the saved dated trees, the per-clock retained duplication densities and the chromosome test tables. Assemblies are listed in [assemblies.tsv](assemblies.tsv). Plotting uses the tables in this folder. Running the full analysis or revalidation from scratch requires the genome, annotation and OrthoFinder inputs.
