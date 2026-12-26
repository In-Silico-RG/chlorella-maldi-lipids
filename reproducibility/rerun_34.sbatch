#!/bin/bash
# Steps 3-4 for the six datasets (GUANE). Usage from the repo root: sbatch reproducibility/rerun_34.sbatch
#SBATCH --job-name=chlorella34
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=30G
#SBATCH --time=04:00:00
#SBATCH --output=reproducibility/%x_%j.out
#SBATCH --partition=legacy
set -e
cd "$SLURM_SUBMIT_DIR"
export PATH=~/envs/lipid_p/bin:$PATH
run() { echo "== $(date -Is) $*"; python scripts/03_candidates.py "$@" && python scripts/04_classify.py "$@"; }
run
run --tag=bianco2024_ --peaks=data/derived/bianco2024_peaks.csv --mzcol=mz_observed --formcol=formula --polarity=neg --typical=50
run --tag=krismer2015_ --peaks=data/derived/krismer2015_peaks.csv --mzcol=mz_measured --formcol=formula --polarity=pos --typical=5
run --tag=shanta2020_ --peaks=data/derived/shanta2020_peaks.csv --mzcol=mz_measured --formcol=formula --polarity=pos --typical=50
run --tag=li2022_ --peaks=data/derived/li2022_peaks.csv --mzcol=mz_measured --formcol=formula --polarity=pos --typical=50
run --tag=giraldo2020_ --peaks=data/derived/giraldo2020_peaks.csv --mzcol=mz_measured --formcol=formula --polarity=pos --typical=20
echo "end $(date -Is)"
