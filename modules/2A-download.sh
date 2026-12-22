#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8000             # in megabytes, unless unit explicitly stated
#SBATCH --time=24:00:00        # walltime limit

# Step 2A: download the nucleotide sequence of every record (batches already downloaded are reused)

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"

# Write jobscript to output file (good for reproducibility)
cat $0

set -e    # stop at the first command that fails

options=()
[[ "${complete_only}" == "yes" ]] && options+=(--complete-only)

python3 "${scriptdir}/download_sequences.py" \
    --records "${searchdir}/records.tsv" \
    --mode "${mode}" \
    --min-length "${min_length}" \
    --max-length "${max_length}" \
    "${options[@]}" \
    --output "${seqdir}"
