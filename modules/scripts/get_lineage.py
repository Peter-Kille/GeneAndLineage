#!/usr/bin/env python3
"""
get_lineage.py - look up the lineage of every taxid at NCBI Taxonomy.

This replaces the accession2taxid files (tens of GB) and taxonkit: step 1 already knows the taxid of each
record, and NCBI returns the lineage of 200 taxids per request.

Output: taxid, domain, phylum, class, order, family, genus, species, lineage (all names, also between ranks)
"""
import argparse
import csv
import xml.etree.ElementTree as ElementTree

import ncbi

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
# NCBI used "superkingdom" until 2025; viruses have no domain, so their top level is used instead
SAME_AS_DOMAIN = {"superkingdom", "acellular root"}


def read_taxa(response):
    try:
        return ElementTree.fromstring(response.read()).findall("Taxon")
    except ElementTree.ParseError as error:
        raise ValueError("unreadable taxonomy answer: %s" % error)


def main():
    parser = argparse.ArgumentParser(description="Get the lineage of each taxid from NCBI Taxonomy")
    parser.add_argument("--records", required=True, help="table with a taxid column")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    with open(args.records, newline="") as fh:
        rows = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        wanted = sorted({row["taxid"] for row in rows}, key=int)
    ncbi.log("Looking up %d taxids" % len(wanted))

    lines = {}
    for batch in ncbi.chunks(wanted, 200):
        for taxon in ncbi.ask("efetch", read_taxa, db="taxonomy", id=",".join(batch), retmode="xml"):
            path = [(t.findtext("Rank"), t.findtext("ScientificName")) for t in taxon.findall("LineageEx/Taxon")]
            path.append((taxon.findtext("Rank"), taxon.findtext("ScientificName")))
            names = {"domain" if rank in SAME_AS_DOMAIN else rank: name for rank, name in path}
            line = [names.get(rank, "NA") for rank in RANKS] + ["; ".join(name for _, name in path)]
            # A taxid that was merged into another one is listed under the new number, with the old as an alias
            aliases = [alias.text for alias in taxon.findall("AkaTaxIds/TaxId")]
            for taxid in [taxon.findtext("TaxId")] + aliases:
                lines[taxid] = line

    missing = [taxid for taxid in wanted if taxid not in lines]
    if missing:
        ncbi.log("WARNING: %d taxid(s) are unknown to NCBI Taxonomy, their lineage is NA: %s"
                 % (len(missing), ", ".join(missing[:10])))
    with open(args.output, "w") as fh:
        fh.write("\t".join(["taxid"] + RANKS + ["lineage"]) + "\n")
        for taxid in wanted:
            fh.write("\t".join([taxid] + lines.get(taxid, ["NA"] * (len(RANKS) + 1))) + "\n")
    ncbi.log("Lineages found: %d of %d" % (len(wanted) - len(missing), len(wanted)))


if __name__ == "__main__":
    main()
