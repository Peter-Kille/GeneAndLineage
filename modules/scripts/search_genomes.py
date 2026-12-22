#!/usr/bin/env python3
"""
search_genomes.py - search the proteins of many genomes with the HMMs, and get the genes of the hits.

The genomes are not stored: for a batch of genomes the proteins are downloaded, searched and dropped again.
Only for genomes with a hit, the coding sequences are downloaded as well, to take the nucleotide sequence.
All similar proteins are written down. Step 2B decides which of them match, so other limits do not need a new search.
Several Slurm array tasks share the work: task 1 of 8 takes batches 1, 9, 17, ...

Output (in --output folder): one table per batch. A batch that has its table is skipped, so an interrupted
search carries on where it stopped.
"""
import argparse
import concurrent.futures
import csv
import gzip
import http.client
import os
import re
import time
import urllib.error
import urllib.request

import hmm
import ncbi

GENOMES_PER_BATCH = 50
COLUMNS = ["id", "gene", "taxid", "organism", "partial", "nucleotide", "location", "protein", "description",
           "evalue", "score", "on_model", "on_protein", "protein_sequence", "sequence"]


def download(genome, name):
    """Return {ID: (header, sequence)} of one of the files of a genome, or None if the genome does not have it"""
    url = "%s/%s_%s.gz" % (genome["url"], genome["url"].rsplit("/", 1)[1], name)
    problem = ""
    for attempt in range(1, 7):
        try:
            with urllib.request.urlopen(url, timeout=120) as response:
                text = gzip.decompress(response.read()).decode("utf-8", errors="replace")
            return [(header, sequence) for header, sequence in ncbi.read_fasta(text)]
        except urllib.error.HTTPError as error:
            if error.code == 404:
                return None
            problem = "HTTP %d" % error.code
        except (urllib.error.URLError, http.client.HTTPException, OSError, EOFError) as error:
            problem = "%s: %s" % (type(error).__name__, error)
        time.sleep(2 ** attempt)
    ncbi.stop("could not download %s (%s)" % (url, problem))


def field(header, name):
    match = re.search(r"\[%s=(.*?)\](?= \[|$)" % name, header)
    return match.group(1) if match else ""


def search_batch(genomes, args):
    """Return the table rows for all hits in these genomes, and the genomes that have no protein file"""
    with concurrent.futures.ThreadPoolExecutor(args.downloads) as pool:
        files = list(pool.map(lambda genome: download(genome, "protein.faa"), genomes))
    absent = [g["assembly"] for g, records in zip(genomes, files) if records is None]
    proteins = {"%d|%s" % (number, header.split()[0]): sequence
                for number, records in enumerate(files) for header, sequence in records or []}
    if not proteins:
        return [], absent

    hits = {}                                   # genome number: {protein: [results]}
    for result in hmm.search(args.models + "/models.hmm", proteins, args.evalue, args.cpus):
        number, accession = result[0].split("|", 1)
        hits.setdefault(int(number), {}).setdefault(accession, []).append(result)

    rows = []
    for number, found in sorted(hits.items()):
        genome = genomes[number]
        for header, sequence in download(genome, "cds_from_genomic.fna") or []:
            accession = field(header, "protein_id")
            if accession not in found:
                continue
            location = field(header, "location")
            partial = "<" in location or ">" in location
            seq_id = header.split()[0].replace("lcl|", "")
            protein = proteins["%d|%s" % (number, accession)]
            # If several models find the same protein, it belongs to the one with the highest score
            best = max(found[accession], key=lambda result: result[3])
            rows.append([seq_id, best[1], genome["taxid"], genome["organism"], "yes" if partial else "no",
                         seq_id.split("_cds_")[0], location, accession, field(header, "protein") or "NA",
                         "%.2g" % best[2], "%.1f" % best[3], "%.3f" % best[4], "%.3f" % best[5], protein, sequence])
    return rows, absent


def main():
    parser = argparse.ArgumentParser(description="Search genomes with HMMs")
    parser.add_argument("--genomes", required=True, help="table from list_genomes.py")
    parser.add_argument("--models", required=True, help="folder from build_hmm.py")
    parser.add_argument("--evalue", type=float, required=True)
    parser.add_argument("--task", type=int, default=1)
    parser.add_argument("--tasks", type=int, default=1)
    parser.add_argument("--cpus", type=int, default=1)
    parser.add_argument("--downloads", type=int, default=3, help="downloads at the same time")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    with open(args.genomes, newline="") as fh:
        genomes = list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))
    batches = list(enumerate(ncbi.chunks(genomes, GENOMES_PER_BATCH), start=1))[args.task - 1::args.tasks]

    for done, (number, batch) in enumerate(batches, start=1):
        path = os.path.join(args.output, "batch_%05d.tsv" % number)
        if not os.path.exists(path):
            rows, absent = search_batch(batch, args)
            with open(path + ".part", "w") as fh:
                fh.write("\t".join(COLUMNS) + "\n")
                fh.writelines("\t".join(row) + "\n" for row in rows)
            os.rename(path + ".part", path)
            ncbi.log("batch %d (%d of %d for this task): %d genomes, %d similar proteins%s" % (
                number, done, len(batches), len(batch), len(rows),
                ", %d without proteins: %s" % (len(absent), " ".join(absent)) if absent else ""))


if __name__ == "__main__":
    main()
