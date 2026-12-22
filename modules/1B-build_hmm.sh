#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16000             # in megabytes, unless unit explicitly stated
#SBATCH --time=06:00:00        # walltime limit

# Step 1B: build an HMM from the reference proteins of each gene, and list the genomes to search

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"

# Write jobscript to output file (good for reproducibility)
cat $0

[[ -n "${mafft_module}" ]] && module load ${mafft_module}
[[ -n "${apptainer_module}" ]] && module load ${apptainer_module}
export hmm_tmp="${hmmdir}"
set -e    # stop at the first command that fails

# Get the HMMER container, unless HMMER is installed: link the shared copy if there is one, otherwise download it.
# The final name only appears when the download is complete.
if [[ -n "${hmmer_prefix}" && ! -s "${hmmer_sif}" ]]; then
    shared_copy="${resources_dir}/containers/$(basename "${hmmer_sif}")"
    if [[ -s "${shared_copy}" ]]; then
        ln -sfn "${shared_copy}" "${hmmer_sif}"
    else
        export APPTAINER_TMPDIR="${containerdir}/cache"
        apptainer pull --force "${hmmer_sif}.part" "${hmmer_image}"
        mv "${hmmer_sif}.part" "${hmmer_sif}"
    fi
fi
${hmmer_prefix} hmmsearch -h | sed -n 2p

# The genomes to search
python3 "${scriptdir}/list_genomes.py" \
    --taxid "${taxid}" \
    --genomes "${genomes}" \
    --max-genomes "${max_genomes}" \
    --output "${hmmdir}/genomes.tsv"

# The models. File names in the gene list are relative to the folder of the list
python3 "${scriptdir}/build_hmm.py" \
    --genes "${genelist}" \
    --folder "$(dirname "${genes}")" \
    --output "${hmmdir}"

# Results of an earlier search with other models or genomes are of no use
rm -f "${hitdir}"/batch_*.tsv "${hitdir}"/batch_*.part
