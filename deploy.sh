#!/bin/bash
# Pipeline launcher / driver (same design as metagenomic_slurm).
#  - Run normally, it validates the configuration and then re-submits ITSELF as one small Slurm "driver" job,
#    so nothing has to stay alive on the head node.
#  - The driver submits ONE stage at a time with `sbatch --wait` and only moves on if that stage succeeded.
#  - Finished stages leave a marker in ${workdir}/.done_<stage>; a rerun skips them.
#  - Use -F/--foreground to run the driver in the current shell (e.g. inside tmux/screen) instead.
#  - Use -N/--local to run everything in the current shell, without Slurm.

pipedir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
source "${pipedir}/config/arguments"
source "${pipedir}/config/folders"
source "${pipedir}/config/programs"

# ---- hand over to a driver job ----
if [[ -z "${PIPELINE_DRIVER}" && "${foreground}" != "yes" && "${local_run}" != "yes" ]]; then
    driver_id=$(sbatch --parsable \
        --job-name="${NAME}_driver" --partition=${driver_part} \
        --time="${driver_time}" --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=1G \
        --output="${log}/0_driver_%J.out" --error="${log}/0_driver_%J.err" \
        --export=ALL,PIPELINE_DRIVER=1 \
        --wrap "cd '$(pwd -P)' && bash ${CMDLINE}")
    if [[ -z "${driver_id}" ]]; then
        echo "Error: the driver job could not be submitted (try -D epyc -T 3-00:00:00)" >&2
        exit 1
    fi
    echo "Driver job submitted: ${driver_id} (partition ${driver_part}, walltime ${driver_time})"
    echo "  progress: tail -f ${log}/0_driver_${driver_id}.out"
    echo "  cancel:   scancel ${driver_id}   (then scancel any running stage: squeue -u \$USER -n ${NAME})"
    exit 0
fi

# ---- driver: below here runs inside the driver job (or the foreground shell) ----
# the child sbatch calls must not inherit the driver's own memory request
unset SLURM_MEM_PER_NODE SLURM_MEM_PER_CPU SLURM_MEM_PER_GPU

# Usage: run_here SCRIPT  runs a module in this shell (--local). With $tasks set, it runs as that many
# array tasks, 4 at a time. Fails if one of the tasks failed.
run_here() {
    if [[ -z "${tasks}" ]]; then
        bash "$1"
        return
    fi
    export SLURM_ARRAY_TASK_COUNT="${tasks}"
    seq "${tasks}" | xargs -P 4 -I {} env SLURM_ARRAY_TASK_ID={} bash "$1"
    result=$?
    unset SLURM_ARRAY_TASK_COUNT
    return ${result}
}

# Usage: run STEP_NAME  <module script>  [number of array tasks]
# Runs one stage, waits for it to finish, and stops the pipeline if it failed.
# STEP_NAME is a label (we use the module's filename without .sh); it names the done-marker file.
run() {
    step_name="$1"
    script="$2"
    tasks="$3"
    marker="${workdir}/.done_${step_name}"

    # 1. Already finished in an earlier run? Then skip it.
    if [ -e "$marker" ]; then
        echo "$(date '+%F %T') SKIP   ${step_name} (done marker found)"
        return 0
    fi

    # 2. Submit the job and wait until it finishes (or run it here, with --local).
    if [[ "${local_run}" == "yes" ]]; then
        echo "$(date '+%F %T') RUN    ${step_name} (progress: tail -f ${log}/${step_name}_local.out)"
        run_here "$script" > "${log}/${step_name}_local.out" 2> "${log}/${step_name}_local.err"
        exit_code=$?
    else
        echo "$(date '+%F %T') SUBMIT ${step_name}"
        sbatch --wait --job-name=${NAME} --partition=${PART} \
            --error="${log}/${step_name}_%J.err" --output="${log}/${step_name}_%J.out" \
            ${tasks:+--array="1-${tasks}"} "$script"
        exit_code=$?
    fi

    # 3. Success: leave a marker. Failure: stop everything.
    if [ "$exit_code" -eq 0 ]; then
        touch "$marker"
        echo "$(date '+%F %T') DONE   ${step_name}"
    else
        echo "$(date '+%F %T') FAILED ${step_name} - stopping the pipeline (see ${log}/${step_name}_*)" >&2
        # show the reason straight away
        newest=$(ls -t "${log}/${step_name}"_*.err 2> /dev/null | head -n 1)
        [ -n "$newest" ] && tail -n 5 "$newest" >&2
        exit 1
    fi
}

# Usage: redo_if_changed LABEL "current settings" STEP...
# Compares the settings with those of the last run in this work folder. If they changed, the done
# markers of the steps named are removed, so those stages run again instead of keeping old results.
redo_if_changed() {
    label="$1"
    current="$2"
    shift 2
    saved="${workdir}/.settings_${label}"

    if [ -e "$saved" ] && [ "$(cat "$saved")" != "$current" ]; then
        echo "$(date '+%F %T') ${label} changed since the last run in ${workdir} - these stages will run again: $*"
        for step in "$@"; do
            rm -f "${workdir:?}/.done_${step:?}"
        done
    fi
    echo "$current" > "$saved"
}

# The genes of this run, one per line: name <tab> symbols <tab> keywords
if [[ -n "${genes}" ]]; then
    cp "${genes}" "${genelist}"
else
    # every symbol and every keyword given on the command line is a gene of its own
    {
        echo "${symbols}"  | tr ',' '\n' | sed 's/^ *//; s/ *$//' | awk 'NF {print $0 "\t" $0 "\t"}'
        echo "${keywords}" | tr ',' '\n' | sed 's/^ *//; s/ *$//' | awk 'NF {print $0 "\t\t" $0}'
    } > "${genelist}"
fi

# Which stages have to be repeated if something changed since the last run in this work folder?
# Columns 4 and 5 of the gene list (reference proteins and motifs) only matter for the HMM search.
redo_if_changed names "${search_settings} $(cut -f 1-3 "${genelist}")" \
    1A-search 2A-download 2B-check_hits 3-lineage 4-dedupe
redo_if_changed filter "complete only: ${complete_only}" \
    2A-download 2B-check_hits 3-lineage 4-dedupe
if [[ "${use_hmm}" == "yes" ]]; then
    # A file in column 4 is part of the settings too: its contents may have changed
    reference_files=$(cd "$(dirname "${genes}")" && awk -F'\t' '!/^#/ {print $4}' "${genelist}" | tr ';' '\n' |
        while read -r file; do [[ -f "$file" ]] && md5sum "$file"; done)
    model_settings="taxid ${taxid} | ${genomes} | E-value ${evalue} $(grep -v '^#' "${genelist}" | cut -f 1,4) ${reference_files}"
    redo_if_changed models "${model_settings}" \
        1B-build_hmm 1C-search_genomes 2B-check_hits 3-lineage 4-dedupe
    redo_if_changed limits "${hmm_settings} $(grep -v '^#' "${genelist}" | cut -f 1,5)" \
        2B-check_hits 3-lineage 4-dedupe
fi
redo_if_changed output "run ${NAME}, shared lineage: ${shared}, hmm: ${use_hmm}" \
    3-lineage 4-dedupe

# Step 1A: search NCBI by gene symbol and keyword
# INPUT: genelist, taxid   OUTPUT: searchdir/records.tsv (accession, gene, taxid, organism)
run 1A-search "${moduledir}/1A-search.sh"

if [[ "${use_hmm}" == "yes" ]]; then
    # Step 1B: build an HMM from the reference proteins of each gene, and list the genomes to search
    # INPUT: genelist   OUTPUT: hmmdir/models.hmm, models.tsv, genomes.tsv
    run 1B-build_hmm "${moduledir}/1B-build_hmm.sh"

    # Step 1C: search the proteins of all genomes with the HMMs, 50 genomes at a time, shared by up to 8 tasks
    # INPUT: hmmdir   OUTPUT: hitdir/batch_*.tsv
    genome_number=$(($(wc -l < "${hmmdir}/genomes.tsv") - 1))
    task_number=$(((genome_number + 49) / 50))
    [[ "$task_number" -gt 8 ]] && task_number=8
    echo "Genomes to search: ${genome_number}, in ${task_number} task(s)"
    run 1C-search_genomes "${moduledir}/1C-search_genomes_array.sh" "${task_number}"
fi

# Step 2A: download the nucleotide sequences of the records found by name
# INPUT: searchdir   OUTPUT: seqdir/sequences.fasta and sequences.tsv
run 2A-download "${moduledir}/2A-download.sh"

if [[ "${use_hmm}" == "yes" ]]; then
    # Step 2B: check the genes found by name with the HMM, and add the genes found by HMM
    # INPUT: seqdir, hitdir, hmmdir   OUTPUT: seqdir/checked.fasta and checked.tsv
    run 2B-check_hits "${moduledir}/2B-check_hits.sh"
fi

# Step 3: look up the full lineage of every organism
# INPUT: seqdir   OUTPUT: lineagedir/lineage.tsv
run 3-lineage "${moduledir}/3-lineage.sh"

# Step 4: remove redundant sequences (the longest is kept) and write the FASTA and taxonomy table
# INPUT: seqdir, lineagedir   OUTPUT: outdir/<NAME>.*
run 4-dedupe "${moduledir}/4-dedupe.sh"

echo ""
cat "${outdir}/${NAME}.report.txt"
echo ""
echo "$(date '+%F %T') FINISHED - results are in ${outdir}"
