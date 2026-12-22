"""
hmm.py - run hmmsearch and judge the hits (used by the other scripts).

A protein matches a model if
  - its E-value is good enough (--evalue)
  - its score is at least a fraction of that of the lowest-scoring reference protein (--min-score)
  - it covers most of the model (--min-coverage)
  - it has all motifs of the gene list, if there are any
The gene of a partial protein is cut off, so it is judged on the part that is there: most of the protein must
fit the model, with a score in proportion, and missing motifs are only reported.
"""
import collections
import os
import re
import shlex
import subprocess
import tempfile

import ncbi

# E-values depend on the number of proteins searched. A fixed number makes them comparable between batches.
DATABASE_SIZE = 10000000

Hit = collections.namedtuple("Hit", "protein gene evalue score coverage motifs match reason")
Model = collections.namedtuple("Model", "gene reference_score cutoff motifs")
NO_HIT = ("NA", "0", "0", "NA", "no", "no similarity to the model")


def read_models(path, genes):
    """
    The table that build_hmm.py wrote (gene, lowest score of the reference proteins, cutoff of a ready-made
    model), with the motifs of the gene list. genes: the list from read_genes()
    """
    motifs = {gene.name: gene.motifs for gene in genes if gene.references}
    models = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            gene, score, cutoff = line.rstrip("\n").split("\t")
            models[gene] = Model(gene, float(score), float(cutoff), motifs[gene])
    return models


def find_motifs(motifs, sequence):
    return [bool(re.search(motif.replace("X", "."), sequence)) for motif in motifs]


def covered(intervals):
    """Number of positions covered by at least one of the (start, end) intervals"""
    total, last = 0, 0
    for start, end in sorted(intervals):
        total += max(0, end - max(start, last + 1) + 1)
        last = max(last, end)
    return total


def search(hmm_file, proteins, evalue, cpus=1):
    """
    proteins: {name: sequence}. Yield (protein, gene, evalue, score, share of model, share of protein).
    $hmmer_prefix is put before the command, to run it from a container.
    """
    with tempfile.TemporaryDirectory(dir=os.environ.get("hmm_tmp")) as folder:
        fasta, table = os.path.join(folder, "proteins.faa"), os.path.join(folder, "hits.txt")
        with open(fasta, "w") as fh:
            for name, sequence in proteins.items():
                fh.write(">%s\n%s\n" % (name, sequence.replace("*", "")))
        command = shlex.split(os.environ.get("hmmer_prefix", "")) + [
            "hmmsearch", "--noali", "--cpu", str(cpus), "-Z", str(DATABASE_SIZE), "-E", str(evalue),
            "--domE", "10", "--domtblout", table, "-o", os.devnull, hmm_file, fasta]
        done = subprocess.run(command, stderr=subprocess.PIPE)
        if done.returncode:
            ncbi.stop("hmmsearch failed: " + done.stderr.decode(errors="replace")[-500:])

        hits = {}
        with open(table) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split()
                hit = hits.setdefault((f[0], f[3]), {"length": int(f[2]), "model": int(f[5]), "evalue": float(f[6]),
                                                     "score": float(f[7]), "on_model": [], "on_protein": []})
                if float(f[12]) <= 0.01:        # leave out chance matches of single domains
                    hit["on_model"].append((int(f[15]), int(f[16])))
                    hit["on_protein"].append((int(f[17]), int(f[18])))
    for (protein, gene), h in hits.items():
        yield (protein, gene, h["evalue"], h["score"],
               covered(h["on_model"]) / h["model"], covered(h["on_protein"]) / h["length"])


def judge(result, model, sequence, partial, min_score, min_coverage):
    """Turn one result of search() into a Hit. match is yes, partial or no."""
    protein, gene, evalue, score, on_model, on_protein = result
    present = find_motifs(model.motifs, sequence)
    motifs = "%d/%d" % (sum(present), len(present)) if present else "NA"
    needed = model.cutoff or min_score * model.reference_score
    if partial:
        needed *= on_model
    coverage = on_protein if partial else on_model

    if score < needed:
        match, reason = "no", "score below %.0f" % needed
    elif coverage < min_coverage:
        match, reason = "no", "only %.0f%% of the %s fits" % (100 * coverage, "protein" if partial else "model")
    elif not partial and not all(present):
        match = "no"
        reason = "without motif " + ", ".join(m for m, found in zip(model.motifs, present) if not found)
    else:
        match, reason = "partial" if partial else "yes", ""
    return Hit(protein, gene, "%.2g" % evalue, "%.1f" % score, "%.2f" % on_model, motifs, match, reason)
