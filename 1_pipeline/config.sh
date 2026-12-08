#!/bin/bash
### Note: No commands may be executed until after the #SBATCH lines
### Account information and working directory
#SBATCH --account=co_23260
#SBATCH --job-name=snakemake
#SBATCH --error=snakemake.err_log
#SBATCH --output=snakemake.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=180G
#SBATCH --time=5-00:00:00
### Submit via job arrays
source ~/miniforge3/etc/profile.d/conda.sh
conda deactivate 2>/dev/null || true
module purge
module load tools
module load snakemake/8.20.5
unset PYTHONPATH
export PATH="$HOME/bin:$PATH"  
cd $SLURM_SUBMIT_DIR
snakemake --cores $SLURM_CPUS_PER_TASK --max-status-checks-per-second 0.01 --use-envmodules --use-conda --conda-frontend conda -k --ri -s Snakefile
#snakemake --dag |dot -Tpdf > DAG.pdf