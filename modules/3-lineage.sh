#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4000             # in megabytes, unless unit explicitly stated
#SBATCH --time=04:00:00        # walltime limit

# Step 3: look up the lineage (domain to species) of every organism

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"

# Write jobscript to output file (good for reproducibility)
cat $0

set -e    # stop at the first command that fails

python3 "${scriptdir}/get_lineage.py" \
    --records "${seqdir}/sequences.tsv" \
    --output "${lineagedir}/lineage.tsv"
