#!/usr/bin/env python3
"""
search_ncbi.py - find the records of each gene at NCBI, within one or more taxonomic groups.

Two ways of searching (--mode):
  cds         Search the PROTEIN database, because every annotated coding sequence has its own record there,
              also those inside whole genomes. Step 2 then downloads only the coding sequence, not the genome.
  nucleotide  Search the NUCLEOTIDE database and take whole records. For genes without a protein, e.g. 16S rRNA.

RefSeq bacterial proteins (WP_...) stand for all identical proteins and have no nucleotide sequence of
their own. For those, the "identical protein" report gives the GenBank copies: one per species is used.

Output (in --output folder)
  records.tsv   accession, gene, taxid, organism, description: everything to download
  search.txt    number of records per search term
"""
import argparse
import os
import re

import ncbi


def read_genes(path):
    """Gene list: name <tab> symbols <tab> keywords (several separated by ;). Return [(name, [symbols], [keywords])]"""
    genes = []
    with open(path, encoding="utf-8-sig") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            columns = [column.strip() for column in line.rstrip("\r\n").split("\t")] + ["", ""]
            symbols, keywords = [[t.strip().strip('"') for t in column.split(";") if t.strip()] for column in columns[1:3]]
            if not symbols and not keywords:
                symbols = [columns[0]]          # only a name: it is the gene symbol
            name = re.sub(r"[^A-Za-z0-9_.()'-]+", "_", columns[0]).strip("_")
            if not name:
                ncbi.stop("a line of the gene list has no name in its first column: %r" % line)
            genes.append((name, symbols, keywords))
    if not genes:
        ncbi.stop("the gene list %s is empty" % path)
    return genes


def phrase(text, field):
    # Quotes keep the words together; Entrez does not accept them around a wildcard (geo*)
    return "%s[%s]" % (text, field) if "*" in text else '"%s"[%s]' % (text, field)


def term_queries(symbols, keywords, mode):
    """[(label, Entrez query)], one per symbol or keyword"""
    queries = [("symbol " + s, phrase(s, "Gene Name")) for s in symbols]
    for keyword in keywords:
        query = phrase(keyword, "Title")
        if mode == "cds":
            query = "(%s OR %s)" % (query, phrase(keyword, "Protein Name"))
        queries.append(("keyword " + keyword, query))
    return queries


def restriction(args):
    """The part of the query that is the same for every gene: taxonomy, length, extras"""
    taxa = " OR ".join("txid%s[Organism:exp]" % t for t in args.taxid.split(","))
    shortest, longest = args.min_length, args.max_length
    if args.mode == "cds":                      # protein lengths are in amino acids
        shortest, longest = max(1, shortest // 3 - 1), longest // 3 + 1
    query = " AND (%s) AND %d:%d[SLEN]" % (taxa, shortest, longest)
    if args.no_uncultured:
        query += " NOT environmental samples[Organism:exp]"
    if args.extra:
        query += " " + args.extra
    return query


def genbank_copies(accessions):
    """
    For RefSeq proteins, return the accessions of identical GenBank proteins, one per species.
    The reports can be very long (hundreds of thousands of lines for a common protein), so they are
    read line by line.
    """
    copies = {}         # used as a list without repeats, that keeps the order

    def read(response):
        found, header = {}, response.readline().decode()
        if not header.startswith("Id\t"):
            raise ValueError("unexpected identical protein report: " + header[:100])
        column = {name: i for i, name in enumerate(header.rstrip("\n").split("\t"))}
        for line in response:
            row = line.decode("utf-8", errors="replace").rstrip("\n").split("\t")
            if len(row) <= column["Organism"] or row[column["Source"]] != "INSDC":
                continue
            words = row[column["Organism"]].split()
            species = " ".join(words) if "sp." in words else " ".join(words[:2])
            found.setdefault((row[column["Id"]], species), row[column["Protein"]])
        return found

    done = 0
    for batch in ncbi.chunks(accessions, 50):
        for protein in ncbi.ask("efetch", read, db="protein", id=",".join(batch), rettype="ipg", retmode="text").values():
            copies[protein] = True
        done += len(batch)
        if done % 1000 == 0 or done == len(accessions):
            ncbi.log("  GenBank copies of RefSeq proteins: %d of %d" % (done, len(accessions)))
    return list(copies)


def main():
    parser = argparse.ArgumentParser(description="Search NCBI for genes within taxonomic groups")
    parser.add_argument("--genes", required=True)
    parser.add_argument("--taxid", required=True, help="one or more NCBI taxonomy IDs, comma-separated")
    parser.add_argument("--mode", choices=["cds", "nucleotide"], default="cds")
    parser.add_argument("--min-length", type=int, required=True)
    parser.add_argument("--max-length", type=int, required=True)
    parser.add_argument("--max-records", type=int, required=True)
    parser.add_argument("--no-uncultured", action="store_true")
    parser.add_argument("--extra", default="", help='extra Entrez terms, e.g. \'NOT "partial"[Title]\'')
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    db = "protein" if args.mode == "cds" else "nuccore"
    genes, limits = read_genes(args.genes), restriction(args)

    # 1. How many records does each term find? Asked first, so a search that is too wide stops early.
    ncbi.log("Searching the NCBI %s database" % db)
    searches, report, total = [], ["gene\tsearch term\trecords\tquery"], 0
    for name, symbols, keywords in genes:
        for label, query in term_queries(symbols, keywords, args.mode):
            count = int(ncbi.search(db, query + limits)["count"])
            report.append("%s\t%s\t%d\t%s" % (name, label, count, query + limits))
            ncbi.log("  %s, %s: %d records%s" % (name, label, count, "" if count else "  <-- NOTHING FOUND, check the spelling"))
            searches.append((name, query + limits, count))
            total += count
    with open(os.path.join(args.output, "search.txt"), "w") as fh:
        fh.write("\n".join(report) + "\n")
    if not total:
        ncbi.stop("nothing was found for any of the search terms.")
    if total > args.max_records:
        ncbi.stop("the search finds %d records, more than the limit of %d. Make it narrower (a smaller taxonomic "
                  "group, --no-uncultured, --min-length, fewer keywords), or raise the limit with --max-records."
                  % (total, args.max_records))

    # 2. Collect the record IDs. A record found by several genes belongs to the first in the list.
    gene_of = {}
    for name, query, count in searches:
        for start in range(0, count, 10000):    # NCBI returns at most 10,000 at a time
            for uid in ncbi.search(db, query, retstart=start, retmax=10000)["idlist"]:
                gene_of.setdefault(uid, name)
    ncbi.log("Different records: %d" % len(gene_of))

    # 3. Look up the accession, taxid and organism of each record
    records, refseq = {}, {}
    for item in ncbi.summaries(db, list(gene_of)):
        accession, gene = item["accessionversion"], gene_of[item["uid"]]
        if accession.startswith("WP_"):
            refseq.setdefault(gene, []).append(accession)
        else:
            records[accession] = (gene, item)

    # 4. Replace RefSeq WP_ proteins by their GenBank copies
    from_refseq = 0
    for gene, accessions in refseq.items():
        ncbi.log("%s: %d RefSeq (WP_) proteins" % (gene, len(accessions)))
        new = [a for a in genbank_copies(accessions) if a not in records]
        for item in ncbi.summaries(db, new):
            if item["accessionversion"] not in records:
                records[item["accessionversion"]] = (gene, item)
                from_refseq += 1
    if from_refseq:
        ncbi.log("Records added through RefSeq proteins: %d" % from_refseq)

    def clean(text):
        return re.sub(r"\s+", " ", str(text)).strip()

    with open(os.path.join(args.output, "records.tsv"), "w") as fh:
        fh.write("accession\tgene\ttaxid\torganism\tdescription\n")
        for accession, (gene, item) in records.items():
            title = clean(item["title"])
            if args.mode == "cds":
                title = re.sub(r"\s*\[[^\[\]]*(\[[^\[\]]*\][^\[\]]*)*\]$", "", title)      # drop "[organism]"
            fh.write("\t".join([accession, gene, str(item["taxid"]), clean(item["organism"]), title]) + "\n")
    ncbi.log("Records to download: %d" % len(records))


if __name__ == "__main__":
    main()
