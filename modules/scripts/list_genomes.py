#!/usr/bin/env python3
"""
list_genomes.py - list the RefSeq genomes of a taxonomic group, for the HMM search.

  reference  one genome per species, chosen by NCBI (Bacteria: about 23,000)
  all        every RefSeq genome (Bacteria: more than 500,000, so only for small groups)

Output: assembly, taxid, organism, address of the genome's folder at NCBI
"""
import argparse

import ncbi


def main():
    parser = argparse.ArgumentParser(description="List the RefSeq genomes of a taxonomic group")
    parser.add_argument("--taxid", required=True)
    parser.add_argument("--genomes", choices=["reference", "all"], default="reference")
    parser.add_argument("--max-genomes", type=int, required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    term = '(%s) AND "latest refseq"[filter]' % " OR ".join("txid%s[Organism:exp]" % t for t in args.taxid.split(","))
    if args.genomes == "reference":
        term += ' AND "reference genome"[filter]'
    count = int(ncbi.search("assembly", term)["count"])
    ncbi.log("RefSeq genomes to search (%s): %d" % (args.genomes, count))
    if not count:
        ncbi.stop("there are no RefSeq genomes for taxid %s" % args.taxid)
    if count > args.max_genomes:
        ncbi.stop("that is more than the limit of %d genomes. Use a smaller taxonomic group, --genomes reference, "
                  "or raise max_genomes in config/arguments." % args.max_genomes)

    ids = []
    for start in range(0, count, 10000):
        ids += ncbi.search("assembly", term, retstart=start, retmax=10000)["idlist"]
    written = 0
    with open(args.output, "w") as fh:
        fh.write("assembly\ttaxid\torganism\turl\n")
        for item in ncbi.summaries("assembly", ids, key="assemblyaccession"):
            path = item.get("ftppath_refseq", "")
            if path:
                url = "https://ftp.ncbi.nih.gov/" + path.split("/", 3)[3]
                organism = item["organism"].rsplit(" (", 1)[0]      # drop "(high G+C Gram-positive bacteria)"
                fh.write("\t".join([item["assemblyaccession"], str(item["taxid"]), organism, url]) + "\n")
                written += 1
    ncbi.log("Genomes listed: %d" % written)


if __name__ == "__main__":
    main()
