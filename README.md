# AWGDS — A Fast and Easy-to-Use WGD Detection Tool

AWGDS identifies candidate whole-genome duplications (WGDs) on a dated species tree using gene duplications and shared macrosynteny. It runs OrthoFinder to infer orthogroups and gene trees and uses MCMCtree to estimate divergence times.

## Installation

```bash
conda create -n awgds-dating -c conda-forge -c bioconda python=3.12 pip git orthofinder=3.2 mcl famsa fasttree diamond iqtree=3.1.4 mafft paml=4.10.10 biopython numpy threadpoolctl r-base r-svglite
conda activate awgds-dating
python -m pip install git+https://github.com/veryxing565/AWGDS.git@v0.3.6
```

## Usage

Provide a genome FASTA file and a matching GFF3 file with CDS annotations for each species, for example, `genomes/Species_A.fna` and `gff/Species_A.gff3`. Prepare a [chromosome list](examples/chromosomes.txt) and [divergence time calibrations](examples/divergence_times.txt) in millions of years, including an upper bound for the root age.

```bash
# Run AWGDS with OrthoFinder and MCMCtree
awgds genomes/ gff/ --chromosome-info chromosomes.txt --divergence-times divergence_times.txt -o results/

# Plot the results
awgds plot results/
```
