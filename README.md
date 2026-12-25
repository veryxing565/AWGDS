# AWGDS — A Fast and Easy-to-Use WGD Detection Tool

AWGDS is a fast, easy-to-use tool for identifying whole-genome duplications (WGDs) from OrthoFinder results. It examines chromosome correspondences between ingroup and outgroup species to assess patterns of polyploidy.

## Installation

```bash
conda create -n awgds -c conda-forge -c bioconda python=3.12 pip git orthofinder=3.2 diamond biopython numpy threadpoolctl r-base r-svglite
conda activate awgds
python -m pip install git+https://github.com/veryxing565/AWGDS.git
```

## Usage

For each protein FASTA file used by OrthoFinder, provide a matching GFF3 file with CDS annotations. Use the same species name in both filenames, for example, `proteins/Species_A.faa` and `gff/Species_A.gff3`.

```bash
# Run OrthoFinder
orthofinder -f proteins/ -o orthofinder -n AWGDS

# Run AWGDS
awgds gff/ orthofinder/Results_AWGDS/ -c chromosomes.tsv -o results/

# Plot the results
awgds plot orthofinder/Results_AWGDS/ results/
```
