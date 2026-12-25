#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16000             # in megabytes, unless unit explicitly stated
#SBATCH --time=12:00:00        # walltime limit

# Step 4: keep the longest of redundant sequences, and write the FASTA and taxonomy table,
# and the same genes as protein

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"

# Write jobscript to output file (good for reproducibility)
cat $0

set -e    # stop at the first command that fails

python3 "${scriptdir}/dedupe.py" \
    --fasta "${final_sequences}.fasta" \
    --records "${final_sequences}.tsv" \
    --lineage "${lineagedir}/lineage.tsv" \
    --shared "${shared}" \
    --output "${outdir}/${NAME}"

# What the HMM check left out, and why
if [[ "${use_hmm}" == "yes" ]]; then
    { echo ""; cat "${seqdir}/rejected.txt"; } >> "${outdir}/${NAME}.report.txt"
fi

# Records that were found, but have no nucleotide sequence at NCBI (e.g. protein-only entries)
{
    echo ""
    echo "Records found without a nucleotide sequence: $(wc -l < "${seqdir}/not_available.txt") (listed in ${seqdir}/not_available.txt)"
} >> "${outdir}/${NAME}.report.txt"

# The kept genes as protein. After an HMM search also their look-alikes: related proteins that are not the gene
if [[ "${mode}" == "cds" ]]; then
    hits=()
    [[ "${use_hmm}" == "yes" ]] && hits=(--hits "${hitdir}")
    python3 "${scriptdir}/write_proteins.py" \
        --fasta "${outdir}/${NAME}.fasta" \
        --sequences "${seqdir}" \
        "${hits[@]}" \
        --output "${outdir}/${NAME}" > "${seqdir}/proteins.txt"
    { echo ""; cat "${seqdir}/proteins.txt"; } | tee -a "${outdir}/${NAME}.report.txt"
fi
