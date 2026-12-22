"""
genelist.py - read the gene list (used by the other scripts).

One gene per line, tab-separated. Several entries in one column are separated by ;
  1 name        the name in the results
  2 symbols     gene symbols to search for
  3 keywords    words in the protein name or title to search for
  4 references  for the HMM search: NCBI protein accessions, or one protein FASTA file, or one .hmm file
  5 motifs      for the HMM search: short patterns that a complete protein must have, e.g. ND[LIV]FSYQ[RK]E
                (X = any amino acid, [LIV] = one of these)
"""
import re

import ncbi


class Gene:
    def __init__(self, name, symbols, keywords, references, motifs):
        self.name, self.symbols, self.keywords = name, symbols, keywords
        self.references, self.motifs = references, motifs


def read_genes(path):
    genes = []
    with open(path, encoding="utf-8-sig") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            columns = [column.strip() for column in line.rstrip("\r\n").split("\t")] + [""] * 4
            symbols, keywords, references, motifs = [
                [t.strip().strip('"') for t in column.split(";") if t.strip()] for column in columns[1:5]]
            if not symbols and not keywords and not references:
                symbols = [columns[0]]          # only a name: it is the gene symbol
            name = re.sub(r"[^A-Za-z0-9_.()'-]+", "_", columns[0]).strip("_")
            if not name:
                ncbi.stop("a line of the gene list has no name in its first column: %r" % line)
            motifs = [motif.upper() for motif in motifs]
            for motif in motifs:
                if not re.match(r"^([A-Z]|\[[A-Z]+\])+$", motif):
                    ncbi.stop("motif '%s' of %s may only contain letters and [ ], e.g. ND[LIV]FSYQXE" % (motif, name))
            if motifs and not references:
                ncbi.stop("%s has motifs but no reference proteins (column 4)" % name)
            genes.append(Gene(name, symbols, keywords, references, motifs))
    if not genes:
        ncbi.stop("the gene list %s is empty" % path)
    with_model = [gene.name for gene in genes if gene.references]
    if len(set(with_model)) < len(with_model):
        ncbi.stop("two genes with reference proteins have the same name")
    return genes
