#!/bin/bash
#SBATCH --job-name=s7divvierpf
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --mem-per-cpu=5gb
#SBATCH --cpus-per-task=94
# One shard of S7's Divvier-pf on the training loci (decision 048; CODE_PLAN.md section 4, S7, step 3). Submit
# every shard from the run directory, outside the clone:
#   sbatch --account=ACCOUNT --partition=standard --cpus-per-task=94 CLONE/test_scripts/fixedeq/s7/slurm/divvierpf.sbatch \
#       SHARD SHARDS RUNDIR ALIGNED DIVVIER CLONE
# ALIGNED is realign.py collect's aligned.tar.gz and DIVVIER the binary of the environment made from
# s7/divvier.lock (PREFIX/bin/divvier); divvierpf.py checks the binary by SHA-256. No account or path is written in
# this file. Slurm runs a copy of this script, so the clone is an argument. A shard resubmitted with the same
# arguments resumes, skipping its filtered loci.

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
    echo "usage: divvierpf.sbatch SHARD SHARDS RUNDIR ALIGNED DIVVIER CLONE" >&2
    exit 2
fi
SHARD=$1 SHARDS=$2 RUNDIR=$3 ALIGNED=$4 DIVVIER=$5 CLONE=$6
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

python "$CLONE/test_scripts/fixedeq/s7/divvierpf.py" run --aligned "$ALIGNED" --divvier "$DIVVIER" --out "$RUNDIR" \
    --shard "$SHARD" --shards "$SHARDS" --cores "$SLURM_CPUS_PER_TASK" --git git
