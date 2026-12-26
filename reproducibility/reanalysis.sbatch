#!/bin/bash
# Steps 3-4 under SLURM. Submit from the repository root with the Python environment of
# lipid-formula-classifier (environment.yml) active:  sbatch reproducibility/reanalysis.sbatch
#SBATCH --job-name=algae
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=04:00:00
set -e
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1
python scripts/03_reanalysis.py --jobs=16
python scripts/04_sensitivity.py --jobs=16
