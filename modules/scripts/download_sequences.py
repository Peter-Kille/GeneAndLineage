#!/usr/bin/env python3
"""
download_sequences.py - download the nucleotide sequence of every record found in step 1.

  cds mode         the coding sequence of each protein, in the reading direction, cut out of its genome by NCBI
  nucleotide mode  the whole record

The sequences arrive in batches that are kept in the batches/ folder. If the job stops half way, the same
command carries on with the batches that are missing.

Output (in --output folder)
  sequences.fasta   all sequences. ID: <nucleotide accession>_cds_<protein accession>_<n>, or the accession
  sequences.tsv     one line per sequence: gene, taxid, organism, location, ...
  not_available.txt records without a nucleotide sequence (e.g. protein-only entries of Swiss-Prot or PDB)
"""
import argparse
import csv
import hashlib
import os
import re

import ncbi

BATCH = 200
COLUMNS = ["id", "gene", "taxid", "organism", "partial", "nucleotide", "location", "protein", "description"]
CDS_ID = re.compile(r"^lcl\|(.+?)_cds_(?:(.+)_)?(\d+)$")


def read_fasta(text):
    # Only a > at the start of a line begins a sequence: partial genes also have one in their location (<1..>794)
    for entry in re.split(r"^>", text, flags=re.MULTILINE)[1:]:
        header, _, sequence = entry.partition("\n")
        yield header.strip(), "".join(sequence.split()).upper()


def accession_of(header, mode):
    """The accession a downloaded sequence belongs to"""
    if mode == "nucleotide":
        return header.split()[0]
    match = re.search(r"\[protein_id=([^\]]+)\]", header)
    return match.group(1) if match else ""


def download(accessions, mode):
    def read(response):
        text = ncbi.read_text(response)
        if text.strip() and not text.lstrip().startswith(">"):
            raise ValueError("not a FASTA file: " + text.strip()[:100])
        # NCBI does not always end a sequence with a new line
        return re.sub(r"(?<=[A-Za-z])>lcl\|", "\n>lcl|", text)
    db, rettype = ("protein", "fasta_cds_na") if mode == "cds" else ("nuccore", "fasta")
    return ncbi.ask("efetch", read, db=db, id=",".join(accessions), rettype=rettype, retmode="text")


def main():
    parser = argparse.ArgumentParser(description="Download the sequences found by search_ncbi.py")
    parser.add_argument("--records", required=True)
    parser.add_argument("--mode", choices=["cds", "nucleotide"], default="cds")
    parser.add_argument("--min-length", type=int, required=True)
    parser.add_argument("--max-length", type=int, required=True)
    parser.add_argument("--complete-only", action="store_true")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    with open(args.records, newline="") as fh:
        records = {row["accession"]: row for row in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)}
    folder = os.path.join(args.output, "batches")
    os.makedirs(folder, exist_ok=True)

    written, available, dropped = set(), set(), {"length": 0, "partial": 0}
    with open(os.path.join(args.output, "sequences.fasta"), "w") as fasta, \
            open(os.path.join(args.output, "sequences.tsv"), "w") as table:
        table.write("\t".join(COLUMNS) + "\n")

        for number, batch in enumerate(ncbi.chunks(list(records), BATCH), start=1):
            # The file name depends on the accessions, so an old batch is never used for a different search
            name = hashlib.md5((args.mode + ",".join(batch)).encode()).hexdigest()[:16] + ".fasta"
            path = os.path.join(folder, name)
            if not os.path.exists(path):
                text = download(batch, args.mode)
                # NCBI sometimes leaves records out of a large batch: ask for those once more
                got = {accession_of(header, args.mode) for header, _ in read_fasta(text)}
                missing = [a for a in batch if a not in got]
                if missing:
                    text = text.rstrip("\n") + "\n" + download(missing, args.mode)
                with open(path + ".part", "w") as fh:
                    fh.write(text)
                os.rename(path + ".part", path)
            with open(path) as fh:
                text = fh.read()

            for header, sequence in read_fasta(text):
                accession = accession_of(header, args.mode)
                if accession not in records or not sequence:
                    continue
                available.add(accession)
                record = records[accession]
                if args.mode == "cds":
                    nucleotide, _, copy = CDS_ID.match(header.split()[0]).groups()
                    location = re.search(r"\[location=([^\]]+)\]", header).group(1)
                    protein, partial = accession, "yes" if "<" in location or ">" in location else "no"
                    seq_id = "%s_cds_%s_%s" % (nucleotide, protein, copy)
                else:
                    nucleotide, location, protein = accession, "1..%d" % len(sequence), "NA"
                    seq_id, partial = accession, "yes" if "partial" in record["description"] else "no"
                if seq_id in written:
                    continue
                if not args.min_length <= len(sequence) <= args.max_length:
                    dropped["length"] += 1
                    continue
                if args.complete_only and partial == "yes":
                    dropped["partial"] += 1
                    continue
                written.add(seq_id)
                fasta.write(">%s\n%s\n" % (seq_id, sequence))
                table.write("\t".join([seq_id, record["gene"], record["taxid"], record["organism"], partial,
                                       nucleotide, location, protein, record["description"]]) + "\n")
            if number % 10 == 0 or number * BATCH >= len(records):
                ncbi.log("  downloaded %d of %d records" % (min(number * BATCH, len(records)), len(records)))

    absent = [a for a in records if a not in available]
    with open(os.path.join(args.output, "not_available.txt"), "w") as fh:
        fh.writelines("%s\t%s\t%s\n" % (a, records[a]["organism"], records[a]["description"]) for a in absent)
    ncbi.log("Sequences: %d. Left out: %d by length, %d partial, %d without a nucleotide sequence"
             % (len(written), dropped["length"], dropped["partial"], len(absent)))
    if not written:
        ncbi.stop("no sequences are left. Check the length limits.")


if __name__ == "__main__":
    main()
