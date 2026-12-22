#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8000             # in megabytes, unless unit explicitly stated
#SBATCH --time=24:00:00        # walltime limit

# Step 1C: search the proteins of the genomes with the HMMs (batches already searched are skipped)

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"

# Write jobscript to output file (good for reproducibility)
cat $0
echo "SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID} of ${SLURM_ARRAY_TASK_COUNT}"

[[ -n "${apptainer_module}" ]] && module load ${apptainer_module}
export hmm_tmp="${hitdir}"
set -e    # stop at the first command that fails

python3 "${scriptdir}/search_genomes.py" \
    --genomes "${hmmdir}/genomes.tsv" \
    --models "${hmmdir}" \
    --evalue "${evalue}" \
    --task "${SLURM_ARRAY_TASK_ID}" \
    --tasks "${SLURM_ARRAY_TASK_COUNT}" \
    --cpus "${SLURM_CPUS_PER_TASK:-1}" \
    --output "${hitdir}"
