#!/usr/bin/env python3
"""
check_hits.py - combine the genes found by name with those found by HMM, and check the names with the HMM.

A gene with a model is checked however it was found:
  - found in a genome by HMM: kept if it matches the model (see hmm.py), otherwise listed as rejected
  - found by name: kept, with the result of the check in the metadata. With --strict it is only kept if it matches.

Output (in --output folder)
  checked.fasta, checked.tsv   sequences.fasta and .tsv, plus the genes found by HMM and the columns of the check
  rejected.tsv                 what was left out, and why
"""
import argparse
import csv
import glob
import os
from collections import Counter

import hmm
import ncbi
from genelist import read_genes

CHECK = ["hmm_evalue", "hmm_score", "hmm_coverage", "motifs", "hmm_match", "reason"]
COLUMNS = ["id", "gene", "taxid", "organism", "partial", "nucleotide", "location", "protein", "description",
           "found_by"] + CHECK


def read_table(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))


def get_proteins(accessions, path):
    """Return {accession: sequence}. They are kept in a file, so a check with other limits does not download them again"""
    proteins = {}
    if os.path.exists(path):
        with open(path) as fh:
            proteins = dict(ncbi.read_fasta(fh.read()))
    missing = sorted(accessions - set(proteins))
    if missing:
        proteins.update(ncbi.proteins(missing))
        with open(path + ".part", "w") as fh:
            fh.writelines(">%s\n%s\n" % item for item in proteins.items())
        os.rename(path + ".part", path)
    return {accession: proteins[accession] for accession in accessions if accession in proteins}


def main():
    parser = argparse.ArgumentParser(description="Combine and check the genes found by name and by HMM")
    parser.add_argument("--sequences", required=True, help="folder with sequences.fasta and sequences.tsv")
    parser.add_argument("--hits", required=True, help="folder with the tables of search_genomes.py")
    parser.add_argument("--genes", required=True)
    parser.add_argument("--models", required=True)
    parser.add_argument("--evalue", type=float, required=True)
    parser.add_argument("--min-score", type=float, required=True)
    parser.add_argument("--min-coverage", type=float, required=True)
    parser.add_argument("--min-length", type=int, required=True)
    parser.add_argument("--max-length", type=int, required=True)
    parser.add_argument("--complete-only", action="store_true")
    parser.add_argument("--strict", action="store_true")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    models = hmm.read_models(args.models + "/models.tsv", read_genes(args.genes))
    for model in models.values():
        ncbi.log("%s: complete proteins need a score of %.0f" % (
            model.gene, model.cutoff or args.min_score * model.reference_score))
    with open(os.path.join(args.sequences, "sequences.fasta")) as fh:
        sequences = {header.split()[0]: sequence for header, sequence in ncbi.read_fasta(fh.read())}
    records = read_table(os.path.join(args.sequences, "sequences.tsv"))

    # 1. Compare the proteins that were found by name with the model of their gene
    for record in records:
        record.update(found_by="name", hmm_evalue="NA", hmm_score="NA", hmm_coverage="NA", motifs="NA",
                      hmm_match="NA", reason="")
    to_check = {r["protein"] for r in records if r["gene"] in models}
    if to_check:
        ncbi.log("Checking %d proteins that were found by name" % len(to_check))
        proteins = get_proteins(to_check, os.path.join(args.output, "proteins.faa"))
        results = {(r[0], r[1]): r for r in hmm.search(args.models + "/models.hmm", proteins, args.evalue)}
        for record in records:
            model = models.get(record["gene"])
            if not model or record["protein"] not in proteins:
                continue
            result = results.get((record["protein"], record["gene"]))
            if result:
                hit = hmm.judge(result, model, proteins[record["protein"]], record["partial"] == "yes",
                                args.min_score, args.min_coverage)
                values = hit[2:]
            else:
                values = hmm.NO_HIT
            record.update(zip(CHECK, values))

    # 2. Add the genes that were found in genomes
    for path in sorted(glob.glob(os.path.join(args.hits, "batch_*.tsv"))):
        for row in read_table(path):
            sequence = row["sequence"]
            if row["id"] in sequences:
                continue
            result = (row["protein"], row["gene"]) + tuple(
                float(row[column]) for column in ("evalue", "score", "on_model", "on_protein"))
            hit = hmm.judge(result, models[row["gene"]], row["protein_sequence"], row["partial"] == "yes",
                            args.min_score, args.min_coverage)
            row.update(zip(CHECK, hit[2:]))
            if not args.min_length <= len(sequence) <= args.max_length:
                row.update(hmm_match="no", reason="length %d" % len(sequence))
            elif args.complete_only and row["partial"] == "yes":
                row.update(hmm_match="no", reason="partial gene")
            sequences[row["id"]] = sequence
            records.append(dict(row, found_by="hmm"))

    # 3. Write what is kept, and what is not
    counts = Counter()
    with open(os.path.join(args.output, "checked.fasta"), "w") as fasta, \
            open(os.path.join(args.output, "checked.tsv"), "w") as table, \
            open(os.path.join(args.output, "rejected.tsv"), "w") as rejected:
        table.write("\t".join(COLUMNS) + "\n")
        rejected.write("\t".join(COLUMNS) + "\n")
        for record in records:
            line = "\t".join(record[column] for column in COLUMNS) + "\n"
            keep = record["hmm_match"] != "no" or (record["found_by"] == "name" and not args.strict)
            counts[(record["found_by"], record["hmm_match"], keep)] += 1
            if keep:
                fasta.write(">%s\n%s\n" % (record["id"], sequences[record["id"]]))
                table.write(line)
            else:
                rejected.write(line)
    for (found_by, match, keep), number in sorted(counts.items()):
        ncbi.log("found by %s, matches the HMM: %s, %s: %d" % (found_by, match, "kept" if keep else "left out", number))
    if not any(keep for _, _, keep in counts):
        ncbi.stop("no sequences are left. The reasons are in %s" % os.path.join(args.output, "rejected.tsv"))


if __name__ == "__main__":
    main()
