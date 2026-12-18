#!/bin/bash
#SBATCH --job-name=s7realign
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --mem-per-cpu=5gb
#SBATCH --cpus-per-task=94
# One shard of S7's Muscle5 realignment (decision 048; CODE_PLAN.md section 4, S7, step 2). Submit every shard
# from the run directory, outside the clone:
#   sbatch --account=ACCOUNT --partition=standard --cpus-per-task=94 CLONE/test_scripts/fixedeq/s7/slurm/realign.sbatch \
#       SHARD SHARDS RUNDIR TAR MUSCLE CLONE
# TAR is the deposit's orthomam.tar.gz and MUSCLE the Muscle5 v5.3 release binary; realign.py checks both by
# SHA-256. No account or path is written in this file. Slurm runs a copy of this script, so the clone is an
# argument. A shard resubmitted with the same arguments resumes, skipping its aligned loci.

# conda loads through a module, before set -euo pipefail (CLAUDE.md, Puma)
module load anaconda
source ~/.bashrc && conda activate
conda activate iqtree3-fixedeq

set -euo pipefail
if [ "${CONDA_DEFAULT_ENV:-}" != "iqtree3-fixedeq" ]; then
    echo "the iqtree3-fixedeq environment is not active" >&2
    exit 1
fi
if [ "$#" -ne 6 ]; then
    echo "usage: realign.sbatch SHARD SHARDS RUNDIR TAR MUSCLE CLONE" >&2
    exit 2
fi
SHARD=$1 SHARDS=$2 RUNDIR=$3 TAR=$4 MUSCLE=$5 CLONE=$6
# the driver's numpy single-threaded; Muscle5's threads are its -threads, as on the laptop where they were timed
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

python "$CLONE/test_scripts/fixedeq/s7/realign.py" run --tar "$TAR" --muscle "$MUSCLE" --out "$RUNDIR" \
    --shard "$SHARD" --shards "$SHARDS" --cores "$SLURM_CPUS_PER_TASK" --git git
