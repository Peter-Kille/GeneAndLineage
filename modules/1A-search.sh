#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8000             # in megabytes, unless unit explicitly stated
#SBATCH --time=24:00:00        # walltime limit

# Step 1A: find the records of every gene at NCBI, within the taxonomic group

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"

# Write jobscript to output file (good for reproducibility)
cat $0

set -e    # stop at the first command that fails

options=()
[[ "${no_uncultured}" == "yes" ]] && options+=(--no-uncultured)
[[ -n "${extra}" ]] && options+=(--extra "${extra}")

python3 "${scriptdir}/search_ncbi.py" \
    --genes "${genelist}" \
    --taxid "${taxid}" \
    --mode "${mode}" \
    --min-length "${min_length}" \
    --max-length "${max_length}" \
    --max-records "${max_records}" \
    "${options[@]}" \
    --output "${searchdir}"

# Keep the number of records per search term with the results
cp "${searchdir}/search.txt" "${outdir}/${NAME}.search.tsv"
