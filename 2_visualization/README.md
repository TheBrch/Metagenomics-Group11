# 2. Data visualization (Group 11)

Figures and tables comparing the **low dissolved-oxygen (DO)** and **high-DO** samples.

| Sample (SRR) | Condition |
|---|---|
| SRR35571890, SRR35571891 | Low DO (0.7 mg/L) |
| SRR35571892, SRR35571893, SRR35571894 | High DO (3.5 mg/L) |

The condition of each sample was matched to the SRA titles of BioProject PRJNA1333415 by read count.

## Run

```bash
Rscript -e 'install.packages("BiocManager"); BiocManager::install(readLines("2_visualization/requirements_R.txt"))'   # once; ggtree is on Bioconductor
cd 2_visualization && snakemake -c all   # all figures, reruns only what changed; one script: Rscript 2_visualization/scripts/visualize.R
```

`python_version/visualize.py` is the first Python version of the same analysis. It gives identical numbers (every table was compared with the R output), but the R script is the one used for the poster figures. Output folder of the R script can be changed with the environment variable `G11_OUT`.

Reads `1_pipeline/results/` and `data/phenotypes.txt` (ResFinder gene-to-antibiotic-class table, copied from our ResFinder database folder). Writes `figures/` and `tables/`.

## Contents

| Figure | Tool | What it shows |
|---|---|---|
| `AMR_ALR_total.png`, `AMR_ALR_by_class.png` | KMA + ResFinder, SILVA | AMR abundance as ALR: ln(AMR / bacterial rRNA fragments) |
| `AMR_CLR_PCA.png` | KMA + ResFinder | CLR + PCA of AMR gene composition |
| `SILVA_phyla.png`, `SILVA_top_genera.png`, `SILVA_genus_CLR_PCA.png` | KMA + SILVA | Microbial composition and genus-level CLR PCA |
| `Kraken2_phyla.png` | Kraken2 | Phyla from the small minikraken2 database |
| `bins_quality.png`, `bins_completeness_vs_contamination.png` | CheckM2 | High: >90% complete and <5% contaminated; medium: >=50% and <10%; low: the rest |
| `genomes_named_vs_novel.png`, `genomes_overlap_by_phylum.png` | dRep + GTDB-Tk | 556 species-level clusters: named vs possible novel, and found in low DO, high DO or both |
| `tree_ggtree.png` | GTDB-Tk infer (FastTree) | Circular tree of 552 bacterial genomes, branches coloured by phylum, outer ring = found in low DO, high DO or both. `scripts/tree.R` |
| `qc_reads.png` | fastplong | Sequencing depth (Gbp after QC) and read-length distribution (% of bases) per sample. `scripts/qc_reads.R` |
| `paper_comparison.png` | GTDB-Tk vs the paper's MAG table | Our 399 genomes ≥75 % complete per phylum: same species as a paper MAG (GTDB reference accession), same genus only, or not in the paper. `scripts/paper_comparison.R` |

Tables in `tables/` hold the numbers behind each figure; `genomes_gtdb.csv` lists every dereplicated genome with its GTDB-Tk name, quality and where it was found.

## Notes

- The low-DO samples have about 20 times more sequencing data (52-60 Gbp vs 2.6-3.4 Gbp), so differences may reflect depth and not only oxygen. Only 2 low-DO and 3 high-DO samples: no statistical tests.
- "Novel" means no species or genus name in GTDB-Tk; it is not proof of a new species.
- "Found in" comes from dRep clusters (95% ANI) of bins with >=50% completeness and <10% contamination.
- Taxonomy: GTDB-Tk with GTDB release R220.Í
