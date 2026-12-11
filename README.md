# Metagenomics 2026 - Group 11

Analysis of long-read (PacBio HiFi)
[metagenomic samples from a nutrient removal plant at LACSD](https://doi.org/10.1128/mra.01494-25)
(SRA: SRR35571890–SRR35571894).

The project has three parts:

1. [Analysis pipeline](#1-pipeline)
2. [Data visualization](#2-data-visualization)
3. Final poster (WIP)

## 1. Pipeline

![Subway diagram of the metagenome analysis pipeline](1_pipeline/results/pipeline_map.png)

A Snakemake-based long-read metagenome analysis pipeline designed to run on DTU Computerome.
It includes quality control, compositional analysis, genome binning and taxonomy.

Run it from `1_pipeline/` (Snakemake 8.20.5, conda and environment modules):

```bash
sbatch config.sh
```

Optional rules, run as `snakemake -c <cores> --use-envmodules --use-conda <rule>`:

- `pipeline_draft`: writes a [slitherFlow](https://github.com/mikemartinez99/slitherFlow) starter yaml configuration, `results/pipeline_map.yaml`.
  It runs only when that file is missing, so hand edits are kept.
- `pipeline_map`: draws the subway diagram above from that yaml configuration.
- `large_files`: lists results over 95 MiB in `.gitignore` files and packs them into a split archive for a GitHub release.
  Afterwards run `git rm -r -q --cached results && git add results`.

### Large result files

Files over 95 MiB are in [releases](https://github.com/TheBrch/Metagenomics-Group11/releases).
Download the `large_files.tar.gz.part*` files into the repository root, then:

```bash
cat large_files.tar.gz.part* | tar -xzpf -
sha256sum -c 1_pipeline/results/large_files.sha256
```

## 2. Data visualization

![Circular GTDB-Tk tree of the bacterial genomes, coloured by phylum](2_visualization/figures/tree_ggtree.png)

R scripts that turn the pipeline results into the poster figures and tables:
read QC, community composition, AMR abundance, bin quality, taxonomy, the genome tree and a comparison with the paper's genomes.
See [2_visualization/README.md](2_visualization/README.md) for every figure.

Run it from `2_visualization/` (Snakemake 8.20.5, R with the packages in `requirements_R.txt`):

```bash
snakemake -c all
```
