#!/usr/bin/env python3
"""
dedupe.py - remove redundant sequences, keep the longest, and write the final FASTA and taxonomy table.

A sequence is redundant if it is identical to another one, or lies completely inside a longer one
(on either strand, without any mismatch). Sequences that differ by a single base are both kept.
Of several identical sequences, the one with the most complete lineage is kept.

Input
  --fasta     all downloaded sequences (step 2)
  --records   one line per sequence: id, gene, taxid, organism, ... (step 2), and the HMM check if there was one
  --lineage   one line per taxid: domain to species, and the full lineage (step 3)

Output (PREFIX is given with --output)
  PREFIX.fasta            the sequences that were kept
  PREFIX.taxonomy.tsv     id, gene, domain ... species, taxid
  PREFIX.metadata.tsv     where each kept sequence comes from, and how many it stands for
  PREFIX.redundant.tsv    each removed sequence, and the one that was kept instead
  PREFIX.report.txt       summary

Only the Python standard library is used.
"""
import argparse
import csv
import sys
from collections import Counter, defaultdict

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
COMPLEMENT = str.maketrans("ACGTNRYSWKMBDHV", "TGCANYRSWMKVHDB")


def read_fasta(path):
    sequences, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                sequences[name] = []
            elif line:
                sequences[name].append(line)
    return {name: "".join(parts).upper() for name, parts in sequences.items()}


def read_table(path, key):
    with open(path, newline="") as fh:
        return {row[key]: row for row in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)}


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def find_redundant(sequences, order):
    """
    order: sequence IDs, longest first, and the preferred one first among equals.
    Return {removed id: (kept id, "identical" or "contained")}.
    """
    removed = {}

    # 1. Identical sequences (on either strand): keep the first
    first = {}
    for name in order:
        sequence = sequences[name]
        key = min(sequence, reverse_complement(sequence))
        if key in first:
            removed[name] = (first[key], "identical")
        else:
            first[key] = name
    unique = [name for name in order if name not in removed]
    if not unique:
        return removed

    # 2. Sequences inside a longer one. Index every sequence by its first letters (a "word"), then slide
    #    along the longer sequences: only where a word matches is the whole sequence compared.
    size = min(31, min(len(sequences[name]) for name in unique))
    index = defaultdict(list)
    for name in unique:
        forward = sequences[name]
        for query in {forward, reverse_complement(forward)}:
            index[query[:size]].append((name, query))

    for longer in unique:                      # longest first, so a chain of fragments ends at the longest
        if longer in removed:
            continue
        target = sequences[longer]
        for start in range(len(target) - size + 1):
            for name, query in index.get(target[start:start + size], ()):
                if len(query) < len(target) and name not in removed and target.startswith(query, start):
                    removed[name] = (longer, "contained")
    return removed


def shared_lineage(lineages):
    """The ranks on which all lineages agree. Missing names are ignored; below a disagreement all is NA."""
    shared, agree = {}, True
    for rank in RANKS:
        names = {lineage[rank] for lineage in lineages if lineage[rank] != "NA"}
        agree = agree and len(names) <= 1
        shared[rank] = names.pop() if agree and names else "NA"
    return shared


def main():
    parser = argparse.ArgumentParser(description="Remove redundant sequences and write the taxonomy table")
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--records", required=True)
    parser.add_argument("--lineage", required=True)
    parser.add_argument("--output", required=True, help="prefix of the output files")
    parser.add_argument("--shared", choices=["own", "lca"], default="own",
                        help="lineage of a sequence that is identical in several organisms: "
                             "own = that of the sequence kept, lca = only the ranks they share")
    args = parser.parse_args()

    sequences = read_fasta(args.fasta)
    records = read_table(args.records, "id")
    lineages = read_table(args.lineage, "taxid")
    if not sequences:
        sys.exit("[dedupe] ERROR: there are no sequences in %s" % args.fasta)
    unknown = {rank: "NA" for rank in RANKS + ["lineage"]}

    def lineage_of(name):
        return lineages.get(records[name]["taxid"], unknown)

    def preference(name):
        lineage = lineage_of(name)
        missing = sum(lineage[rank] == "NA" for rank in RANKS)
        # "uncultured bacterium" and "Streptomyces sp. X" are less informative than a named species
        vague = not lineage["species"].split(" ")[-1].isalpha() or lineage["species"].startswith("uncultured")
        return (-len(sequences[name]), missing, vague or " sp. " in lineage["species"], name)

    order = sorted(sequences, key=preference)
    removed = find_redundant(sequences, order)
    # A sequence identical to one that was itself found inside a longer one stands behind the longest
    for name, (kept, reason) in list(removed.items()):
        if kept in removed:
            removed[name] = (removed[kept][0], "contained")

    members = defaultdict(list)                # kept id: all sequences it is identical to, itself included
    contained = Counter()
    for name in order:
        if name not in removed:
            members[name].append(name)
        elif removed[name][1] == "identical":
            members[removed[name][0]].append(name)
        else:
            contained[removed[name][0]] += 1

    def found_by(name):
        """name, hmm or name+hmm: how this sequence, or one identical to it, was found"""
        return "+".join(sorted({records[member].get("found_by") or "name" for member in members[name]}, reverse=True))

    kept = sorted((name for name in order if name not in removed), key=lambda n: (records[n]["gene"], n))
    several_species = 0
    with open(args.output + ".fasta", "w") as fasta, \
            open(args.output + ".taxonomy.tsv", "w") as taxonomy, \
            open(args.output + ".metadata.tsv", "w") as metadata:
        taxonomy.write("\t".join(["id", "gene"] + RANKS + ["taxid"]) + "\n")
        metadata.write("\t".join(["id", "gene", "organism", "taxid", "length", "partial", "nucleotide", "location",
                                  "protein", "description", "identical_sequences", "contained_sequences",
                                  "species_with_this_sequence", "shared_lineage", "full_lineage",
                                  "found_by", "hmm_evalue", "hmm_score", "hmm_coverage", "motifs", "hmm_match",
                                  "hmm_note"]) + "\n")
        for name in kept:
            record, sequence = records[name], sequences[name]
            group = [lineage_of(member) for member in members[name]]
            shared = shared_lineage(group)
            species = sorted({lineage["species"] for lineage in group} - {"NA"})
            several_species += len(species) > 1
            lineage = shared if args.shared == "lca" else lineage_of(name)

            fasta.write(">%s %s [%s]\n" % (name, record["description"], record["organism"]))
            for start in range(0, len(sequence), 80):
                fasta.write(sequence[start:start + 80] + "\n")
            taxonomy.write("\t".join([name, record["gene"]] + [lineage[r] for r in RANKS] + [record["taxid"]]) + "\n")
            metadata.write("\t".join([
                name, record["gene"], record["organism"], record["taxid"], str(len(sequence)), record["partial"],
                record["nucleotide"], record["location"], record["protein"], record["description"],
                str(len(members[name]) - 1), str(contained[name]), "; ".join(species) or "NA",
                ";".join(shared[r] for r in RANKS), lineage_of(name)["lineage"],
                found_by(name)] + [record.get(column) or "NA" for column in
                                   ("hmm_evalue", "hmm_score", "hmm_coverage", "motifs", "hmm_match", "reason")]) + "\n")

    with open(args.output + ".redundant.tsv", "w") as fh:
        fh.write("removed_id\tremoved_gene\tremoved_organism\tremoved_length\treason\tkept_id\tkept_gene\tkept_organism\n")
        for name in order:
            if name in removed:
                keeper, reason = removed[name]
                fh.write("\t".join([name, records[name]["gene"], records[name]["organism"], str(len(sequences[name])),
                                    reason, keeper, records[keeper]["gene"], records[keeper]["organism"]]) + "\n")

    found = Counter(records[name]["gene"] for name in sequences)
    final = Counter(records[name]["gene"] for name in kept)
    reasons = Counter(reason for _, reason in removed.values())
    across = sum(records[name]["gene"] != records[keeper]["gene"] for name, (keeper, _) in removed.items())
    lines = ["Sequences downloaded:            %d" % len(sequences),
             "  identical to another one:      %d" % reasons["identical"],
             "  inside a longer one:           %d" % reasons["contained"],
             "Sequences kept:                  %d" % len(kept),
             "  partial genes:                 %d" % sum(records[name]["partial"] != "no" for name in kept),
             "  the same in several species:   %d (lineage used: %s)" % (
                 several_species, "ranks they share" if args.shared == "lca" else "that of the sequence kept"),
             "  without a species name:        %d" % sum(lineage_of(name)["species"] == "NA" for name in kept),
             "", "gene\tdownloaded\tkept\tspecies"]
    for gene in sorted(found):
        species = {lineage_of(name)["species"] for name in kept if records[name]["gene"] == gene} - {"NA"}
        lines.append("%s\t%d\t%d\t%d" % (gene, found[gene], final[gene], len(species)))
    checked = [name for name in kept if records[name].get("hmm_match", "NA") != "NA"]
    if checked:
        ways = Counter(found_by(name) for name in kept)
        matches = Counter(records[name]["hmm_match"] for name in checked)
        lines += ["", "HMM search (of the sequences kept):",
                  "  found by name only:            %d" % ways["name"],
                  "  found by HMM only:             %d" % ways["hmm"],
                  "  found by both:                 %d" % ways["name+hmm"],
                  "  match the HMM:                 %d" % matches["yes"],
                  "  partial genes that match it:   %d" % matches["partial"],
                  "  do NOT match the HMM:          %d%s" % (
                      matches["no"], " (hmm_match = no in the metadata; --strict leaves them out)" if matches["no"] else "")]
    if across:
        lines += ["", "NOTE: %d removed sequence(s) were found under a different gene name than the one kept "
                      "(see the redundant table)." % across]
    with open(args.output + ".report.txt", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
