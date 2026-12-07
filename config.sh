#!/bin/bash
### Note: No commands may be executed until after the #PBS lines
### Account information and working directory
#PBS -W group_list=co_23260 -A co_23260
#PBS -N snakemake
#PBS -e snakemake.err_log
#PBS -o snakemake.log
#PBS -l nodes=1:ppn=8,walltime=5:00:00:00,mem=80gb
### Submit via job arrays
module load tools
module load snakemake/8.20.5
cd $PBS_O_WORKDIR
snakemake --cores 8 --max-status-checks-per-second 0.01 --use-envmodules -s Snakefile

