#!/usr/bin/env python3
"""
write_proteins.py - write protein FASTA files for a protein search of metagenomes (e.g. with DIAMOND blastx).

Input
  --fasta       the nucleotide sequences that were kept (step 4)
  --sequences   folder of step 2, with sequences.fasta and, after an HMM search, rejected.tsv
  --hits        folder with the tables of the HMM search (step 1C)

Output (PREFIX is given with --output)
  PREFIX.faa              the kept genes as protein, with the same IDs as PREFIX.fasta
  PREFIX.lookalikes.faa   after an HMM search: related proteins that score too low to be the gene. A read that
                          fits one of these better than the gene is probably not from the gene
Genes that were rejected for another reason (no motif, too short, partial) may be real, so they are in neither file.

Only the Python standard library is used.
"""
import argparse
import csv
import glob
import os

import ncbi

BASES = "TCAG"
AMINO_ACIDS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = dict(zip((a + b + c for a in BASES for b in BASES for c in BASES), AMINO_ACIDS))


def translate(sequence):
    """
    The protein of a coding sequence. A partial gene can start in the middle of a codon, so the reading frame
    with the fewest stop codons is used (the first one, if equal). Other stops inside the protein become X.
    """
    frames = []
    for start in range(3):
        codons = (sequence[i:i + 3] for i in range(start, len(sequence) - 2, 3))
        protein = "".join(CODONS.get(codon, "X") for codon in codons)
        frames.append(protein[:-1] if protein.endswith("*") else protein)
    return min(frames, key=lambda protein: protein.count("*")).replace("*", "X")


def read_fasta(path):
    """Return a list of (header, sequence)"""
    with open(path) as fh:
        return [(header, sequence.upper()) for header, sequence in ncbi.read_fasta(fh.read())]


def write_fasta(path, records):
    with open(path, "w") as out:
        for header, sequence in records:
            out.write(">%s\n" % header)
            for start in range(0, len(sequence), 80):
                out.write(sequence[start:start + 80] + "\n")


def read_table(path):
    csv.field_size_limit(10 ** 8)
    with open(path, newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)


def main():
    parser = argparse.ArgumentParser(description="Write the genes, and their look-alikes, as proteins")
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--sequences", required=True)
    parser.add_argument("--hits", help="only after an HMM search")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    genes = [(header, translate(sequence)) for header, sequence in read_fasta(args.fasta)]
    write_fasta(args.output + ".faa", genes)
    print("Protein sequences: %d (%s.faa)" % (len(genes), os.path.basename(args.output)))
    if not args.hits:
        return

    rejected = {row["id"]: row for row in read_table(os.path.join(args.sequences, "rejected.tsv"))
                if row["reason"].startswith("score below")}
    proteins = {}
    for path in sorted(glob.glob(os.path.join(args.hits, "batch_*.tsv"))):
        proteins.update((row["id"], row["protein_sequence"].replace("*", "X")) for row in read_table(path)
                        if row["id"] in rejected)
    # Genes that were found by name are not in those tables
    for header, sequence in read_fasta(os.path.join(args.sequences, "sequences.fasta")):
        name = header.split()[0]
        if name in rejected and name not in proteins:
            proteins[name] = translate(sequence)

    seen = {protein for _, protein in genes}        # the same protein twice adds nothing
    lookalikes = []
    for name, protein in sorted(proteins.items()):
        if protein not in seen:
            seen.add(protein)
            lookalikes.append(("%s %s [%s]" % (name, rejected[name]["description"], rejected[name]["organism"]), protein))
    write_fasta(args.output + ".lookalikes.faa", lookalikes)
    print("Look-alike proteins: %d (%s.lookalikes.faa)" % (len(lookalikes), os.path.basename(args.output)))


if __name__ == "__main__":
    main()
