#!/bin/bash
### Note: No commands may be executed until after the #SBATCH lines
### Account information and working directory
#SBATCH --account=co_23260
#SBATCH --job-name=snakemake
#SBATCH --error=snakemake.err_log
#SBATCH --output=snakemake.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=5-00:00:00
### Submit via job arrays
module load tools
module load snakemake/8.20.5
source ~/miniforge3/etc/profile.d/conda.sh
export PATH="$HOME/bin:$PATH"  
cd $SLURM_SUBMIT_DIR
snakemake --cores 8 --max-status-checks-per-second 0.01 --use-envmodules --use-conda -s Snakefile
#snakemake --dag |dot -Tpdf > DAG.pdf