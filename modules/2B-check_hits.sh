#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8000             # in megabytes, unless unit explicitly stated
#SBATCH --time=12:00:00        # walltime limit

# Step 2B: check the genes found by name with the HMM, and add the genes found by HMM

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"

# Write jobscript to output file (good for reproducibility)
cat $0

[[ -n "${apptainer_module}" ]] && module load ${apptainer_module}
export hmm_tmp="${seqdir}"
set -e    # stop at the first command that fails

options=()
[[ "${complete_only}" == "yes" ]] && options+=(--complete-only)
[[ "${strict}" == "yes" ]] && options+=(--strict)

python3 "${scriptdir}/check_hits.py" \
    --sequences "${seqdir}" \
    --hits "${hitdir}" \
    --genes "${genelist}" \
    --models "${hmmdir}" \
    --evalue "${evalue}" \
    --min-score "${min_score}" \
    --min-coverage "${min_coverage}" \
    --min-length "${min_length}" \
    --max-length "${max_length}" \
    "${options[@]}" \
    --output "${seqdir}"

# Keep the models and the list of rejected genes with the results
cp "${seqdir}/rejected.tsv" "${outdir}/${NAME}.hmm_rejected.tsv"
cp "${hmmdir}/models.hmm" "${outdir}/${NAME}.models.hmm"
