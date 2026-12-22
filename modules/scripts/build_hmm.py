#!/usr/bin/env python3
"""
build_hmm.py - build a protein profile (HMM) for every gene that has reference proteins in the gene list.

The references are aligned with MAFFT, and hmmbuild turns the alignment into a model of which amino acids
occur at each position. A ready-made .hmm file (e.g. from Pfam or NCBIfam) is used as it is.

Output (in --output folder)
  <gene>.faa, <gene>.aln, <gene>.hmm   reference proteins, alignment and model of each gene
  models.hmm                           all models together
  models.tsv                           gene, lowest score of its reference proteins, cutoff of a ready-made model
"""
import argparse
import os
import re
import shlex
import subprocess

import hmm
import ncbi
from genelist import read_genes


def run(command, output=None):
    if command[0] == "hmmbuild":
        command = shlex.split(os.environ.get("hmmer_prefix", "")) + command
    done = subprocess.run(command, stdout=output or subprocess.DEVNULL, stderr=subprocess.PIPE)
    if done.returncode:
        ncbi.stop("%s failed: %s" % (" ".join(command), done.stderr.decode(errors="replace")[-800:]))


def reference_proteins(gene, folder):
    """Return {name: sequence} from the accessions or the FASTA file of a gene"""
    first = os.path.join(folder, gene.references[0])
    if os.path.isfile(first):
        with open(first) as fh:
            found = {header.split()[0]: sequence.replace("*", "").replace("-", "")
                     for header, sequence in ncbi.read_fasta(fh.read())}
        if not found:
            ncbi.stop("%s: there are no sequences in %s" % (gene.name, first))
        if all(set(sequence) <= set("ACGTUN") for sequence in found.values()):
            ncbi.stop("%s: %s holds nucleotide sequences. The HMM needs proteins." % (gene.name, first))
        return found
    if re.search(r"[/\\]|\.(faa|fa|fasta|hmm)$", gene.references[0]):
        ncbi.stop("%s: reference file not found: %s" % (gene.name, first))
    found = ncbi.proteins(gene.references)
    versions = {name.split(".")[0] for name in found}
    missing = [a for a in gene.references if a.split(".")[0] not in versions]
    if missing:
        ncbi.stop("%s: NCBI has no protein with accession %s" % (gene.name, ", ".join(missing)))
    return found


def ready_made_model(path):
    """Return the text of a model, and its own trusted cutoff (TC) or gathering cutoff (GA)"""
    with open(path) as fh:
        text = fh.read()
    if len(re.findall(r"^NAME ", text, flags=re.MULTILINE)) != 1:
        ncbi.stop("%s must hold exactly one model" % path)
    for cutoff in ("TC", "GA"):
        match = re.search(r"^%s +([0-9.]+)" % cutoff, text, flags=re.MULTILINE)
        if match:
            return text, float(match.group(1))
    return text, 0.0


def main():
    parser = argparse.ArgumentParser(description="Build an HMM for every gene with reference proteins")
    parser.add_argument("--genes", required=True)
    parser.add_argument("--folder", required=True, help="folder that file names in the gene list are relative to")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    models, table = [], ["gene\treference_score\tcutoff"]
    for gene in read_genes(args.genes):
        if not gene.references:
            continue
        base = os.path.join(args.output, gene.name)

        if gene.references[0].endswith(".hmm"):
            path = os.path.join(args.folder, gene.references[0])
            if not os.path.isfile(path):
                ncbi.stop("%s: model not found: %s" % (gene.name, path))
            text, cutoff = ready_made_model(path)
            lowest = 0.0
            with open(base + ".hmm", "w") as fh:
                fh.write(re.sub(r"^NAME .*", "NAME  " + gene.name, text, flags=re.MULTILINE))
            ncbi.log("%s: model from %s, %s" % (gene.name, path, "with a score cutoff of %.0f" % cutoff if cutoff
                                                else "without a score cutoff: only the E-value and coverage count"))
        else:
            references = reference_proteins(gene, args.folder)
            with open(base + ".faa", "w") as fh:
                fh.writelines(">%s\n%s\n" % item for item in references.items())
            if len(references) > 1:
                with open(base + ".aln", "w") as fh:
                    run(["mafft", "--auto", "--amino", "--anysymbol", base + ".faa"], output=fh)
            else:
                ncbi.log("%s: NOTE: one reference protein makes a weak model, 3 or more diverse ones are better" % gene.name)
                with open(base + ".aln", "w") as fh:
                    fh.writelines(">%s\n%s\n" % item for item in references.items())
            run(["hmmbuild", "--amino", "--informat", "afa", "--singlemx", "-n", gene.name, base + ".hmm", base + ".aln"])

            # How well do the references fit their own model? This sets the score that other proteins need
            scores = {r[0]: r[3] for r in hmm.search(base + ".hmm", references, 10)}
            for name, sequence in references.items():
                score = scores.get(name, 0.0)
                present = hmm.find_motifs(gene.motifs, sequence)
                ncbi.log("%s: reference %s, %d amino acids, score %.0f, motifs %d of %d"
                         % (gene.name, name, len(sequence), score, sum(present), len(present)))
                if not all(present):
                    ncbi.log("  WARNING: this reference does not have motif %s. Similar proteins will be rejected."
                             % ", ".join(m for m, found in zip(gene.motifs, present) if not found))
            lowest, cutoff = min(scores.get(name, 0.0) for name in references), 0.0
        with open(base + ".hmm") as fh:
            models.append(fh.read())
        table.append("%s\t%.1f\t%.1f" % (gene.name, lowest, cutoff))

    with open(os.path.join(args.output, "models.hmm"), "w") as fh:
        fh.writelines(models)
    with open(os.path.join(args.output, "models.tsv"), "w") as fh:
        fh.write("\n".join(table) + "\n")


if __name__ == "__main__":
    main()
