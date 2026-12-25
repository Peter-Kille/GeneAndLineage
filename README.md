# GeneAndLineage

A Slurm pipeline that collects the nucleotide sequences of chosen genes from NCBI, within a chosen taxonomic group, and builds the taxonomy table that goes with them.

1. **Search** NCBI by gene symbol and/or keyword, restricted by taxonomic ID (2 = Bacteria). Optionally also **search genomes with an HMM**, to find genes that are not named, and to check those that are
2. **Download** the coding sequences, cut out of their genomes and in the reading direction
3. **Look up the lineage** of every organism, domain to species
4. **Remove redundancy**, keeping the longest of the sequences that are the same

The FASTA and taxonomy files go straight into [Metagenomic-Targeted-gene-mapping](https://github.com/Peter-Kille/Metagenomic-Targeted-gene-mapping) as `-g` and `-x`.

A search by name needs only `python3` and internet access. The HMM search also needs MAFFT (a module on skomer) and HMMER (a small container, downloaded once). No databases have to be installed. It uses the same design as [metagenomic_slurm](https://github.com/Peter-Kille/metagenomic_slurm), whose [PIPELINE_GUIDE.md](https://github.com/Peter-Kille/metagenomic_slurm/blob/main/PIPELINE_GUIDE.md) explains the driver job, `run()` and the done markers.

## Quick start

```bash
git clone https://github.com/Peter-Kille/GeneAndLineage.git
cd GeneAndLineage

# one gene symbol, all Bacteria
./deploy.sh -n geoA -p epyc -t 2 -g geoA

# a list of genes with their synonyms, Bacteria and Archaea, complete genes only
./deploy.sh -n mygenes -p epyc -t 2,2157 -f examples/genes.tsv -c

# by name and by HMM: geosmin synthase in all Bacteria
./deploy.sh -n geosmin -p epyc -t 2 -f examples/geosmin.tsv

# compute nodes without internet: run on the login node, no Slurm (use tmux or screen)
./deploy.sh -n geoA -t 2 -g geoA --local
```

Then map metagenomes against the result:

```bash
./deploy.sh -n run1 -p epyc -t /path/to/trimmed -G \
    -g /path/to/GeneAndLineage/outdir/mygenes/mygenes.fasta \
    -x /path/to/GeneAndLineage/outdir/mygenes/mygenes.taxonomy.tsv
```

Follow a run with `tail -f work/<name>/0-log/0_driver_<jobid>.out`. If a stage fails, fix the cause and give the same command again: finished stages, and sequences already downloaded, are not repeated. `./deploy.sh -h` lists all options.

### NCBI API key (optional)

NCBI allows 3 requests per second, or 10 with a free key. Create one in your NCBI account (Account settings > API Key Management), and save it once in a file that only you can read:

```bash
(umask 077; read -rsp "NCBI API key: " key && echo "$key" > ~/.ncbi_api_key)
```

The pipeline finds `~/.ncbi_api_key` by itself. For a key in another file, use `-K /path/to/file`. A key in `$NCBI_API_KEY` also works. The first lines of the output say which one is used.

The key is personal: keep it out of this repository. It is not written to the logs, the results or the job commands. It speeds up the search by name and the lineages; the genome downloads of the HMM search do not use it.

## Choosing search terms

With `-g` and `-k`, every symbol and keyword counts as a gene of its own. To give synonyms one name, use a gene list (`-f`), tab-separated, with several terms separated by `;`:

```text
geosmin_synthase          geosmin*;germacradienol*
amoA               amoA   ammonia monooxygenase subunit A
```

The columns are: name, symbols, keywords. Leave symbols or keywords empty if you don't need them, but keep both tabs. The name goes in the `gene` column of the taxonomy file. A record found by two genes belongs to the first in the list.

- **Symbols** are matched to the gene name of the record, **keywords** to the protein name and title. `*` at the end of a word works as a wildcard.
- **Write a keyword as NCBI holds it, from its first character.** NCBI makes one word of a name with a slash or a hyphen in it, and a `*` only matches the end of a word. So `geosmin` misses "germacradienol/geosmin synthase" while `germacradienol*` finds it, and `2-methylisoborneol*` finds about 1,250 records where `methylisoborneol*` finds 1. Keep the part before the `*` long: NCBI only uses the first 600 variations, so a short one such as `geo*` misses records without a warning.
- **Look at `<name>.search.tsv`** for the number of records per term. If it is much lower than you expect, the gene probably has other names.
- **The search trusts NCBI's annotation.** Wrongly named genes are included, and genes with another name are missed.
- **Common genes** have very many records (`recA` in Bacteria: about 300,000). The pipeline stops above 100,000 (`-M`). Narrow the search with a smaller taxonomic group or a higher `-l`. `-u` leaves out environmental sequences: for bacterial `amoA` that is 1,700 instead of 68,000 records.
- **Genes without a protein**, such as 16S rRNA, need `-m nucleotide`. This takes whole records, so the length limits keep genomes out:
  `./deploy.sh -n strep16S -p epyc -t 1883 -m nucleotide -k "16S ribosomal RNA" -l 1000 -L 2000`

### Example: geosmin synthase

This gene has several symbols (`geoA`, `cyc2`, `gsy1`) and descriptions ("geosmin synthase", "germacradienol/geosmin synthase"). In Bacteria, December 2026:

| Search | Records |
|---|---|
| symbol `geoA` | about 850 |
| keywords `geosmin synthase` and `germacradienol synthase` | about 1,400 |
| keywords `geosmin*` and `germacradienol*` | about 8,000 |

The last search already includes nearly all records with the three symbols. The symbols would add fewer than 100, and some of those are other enzymes. The list is in `examples/geosmin.tsv`, which also has the reference proteins for an HMM search.

## Searching with an HMM

Names miss genes that are called "terpene synthase family protein" or "hypothetical protein", and include some that are named wrongly. An HMM (a profile of which amino acids occur at each position) finds a gene by its sequence. To use it for any gene, add **reference proteins** to the gene list:

| Column | Contents |
|---|---|
| 1 name | the name in the results |
| 2 symbols | optional |
| 3 keywords | optional |
| 4 references | NCBI protein accessions separated by `;`, or one protein FASTA file, or one ready-made `.hmm` file (Pfam, NCBIfam). File names are relative to the gene list |
| 5 motifs | optional: patterns that every complete protein must have, separated by `;`. `X` is any amino acid, `[LIV]` one of these |

```text
geosmin_synthase      geosmin*;germacradienol*   Q9X839;WP_063873980.1;QDF07690.1   [ND]D[LIV]X[ST]XXXE
```

Genes without references are only searched by name, so both kinds can be in one list. Leave columns 2 and 3 empty to search by HMM only.

**What is searched.** The proteins of NCBI's reference genomes in your taxonomic group, one genome per species (Bacteria: about 23,000). They are downloaded, searched and dropped again in batches, so no disk space is needed. `-G all` searches every RefSeq genome instead, which is for small groups such as one genus. Genes that are only in other strains, metagenomes or single-gene records are not found by the HMM, but the search by name still covers those.

**What counts as a match**
- a **score** of at least half that of the lowest-scoring reference protein (`-S 0.5`). A ready-made model uses its own cutoff, if it has one
- at least 70% of the model **covered** (`-C 0.7`)
- all **motifs**, if you gave any
- **partial genes** are judged on the part that is there, and marked `partial`

**What `-x` does, and does not do.** A protein that only the genome search found is kept only if it matches, whether or not you use `-x`: all that is known about it is its similarity to the model. A gene found **by name** is kept even if it does not match, and marked `hmm_match = no`; `-x` leaves those out as well. So the rejected table is usually long without `-x`.

**Read the report.** It says how many proteins were left out and why, with the highest score among them. A long list of "without motif" means the motif is too strict, and a limit just above a group of good hits means `-S` is too high.

**Choosing references**
- Take 3 or more proteins with a proven function, from groups as different as the gene occurs in. The score of the most unusual one sets the limit.
- Related genes with another function are the main risk. With references from *Nitrosomonas* and *Nitrosospira*, true `amoA` scores about 600 and its relative `pmoA` (methane monooxygenase) about 270, so 0.5 separates them. Look at the scores in `<name>.metadata.tsv` and `<name>.hmm_rejected.tsv`: there is usually a gap between the gene and its relatives, and `-S` should be in it.
- Use motifs sparingly, and as general as the literature allows. A motif copied from one protein (`NDLFSYQRE`) rejects a third of the likely geosmin synthases.
- **A gene with two distant forms** needs references from both, or it finds only one of them. MIB synthase is about 44% identical between actinomycetes and cyanobacteria: with cyanobacterial references alone, every *Streptomyces* MIB synthase scores far below the limit and is left out. `examples/mib.tsv` covers both forms in one model. If one model cannot cover both, give each form a line of its own, with a name of its own.
- Changing `-S`, `-C`, `-x` or the motifs takes a minute, because the genomes are not searched again.

**Example: geosmin synthase in all Bacteria** (`examples/geosmin.tsv`, December 2026)

| | Sequences kept | Species |
|---|---|---|
| by name only | 3,170 | 1,961 |
| by name and HMM | 4,159 | 2,811 |
| by name and HMM, with `-x` | 4,077 | 2,803 |

Most of the genes that only the HMM found are called "terpene synthase family protein". 82 of the sequences found by name do not match the model. Searching 22,957 genomes took 18 minutes with 4 tasks at a time.

**Is the limit right?** For MIB synthase (`examples/mib.tsv`), 90% of the proteins kept at `-S 0.5` have the GPP methyltransferase of the MIB gene cluster as a neighbour in the genome, against 10% of those just below the limit. A gene of a known cluster can be checked that way; otherwise the scores themselves usually show where the gap is.

## Results

In `outdir/<name>/`:

| File | Contents |
|---|---|
| `<name>.fasta` | The sequences that were kept |
| `<name>.faa` | The same sequences as protein, with the same IDs |
| `<name>.lookalikes.faa` | HMM search: related proteins that are not the gene (see [Proteins for a DIAMOND search](#proteins-for-a-diamond-search)) |
| `<name>.taxonomy.tsv` | `id`, `gene`, domain, phylum, class, order, family, genus, species, `taxid` |
| `<name>.metadata.tsv` | Origin of each sequence (organism, accession, position, protein), complete or partial, how many sequences it stands for, the species that have it, the full NCBI lineage, how it was found, and the result of the HMM check |
| `<name>.redundant.tsv` | Every sequence that was removed, and the one kept instead |
| `<name>.search.tsv` | Records found per search term |
| `<name>.report.txt` | Summary |
| `<name>.hmm_rejected.tsv` | HMM search: similar proteins that do not match, and why |
| `<name>.models.hmm` | HMM search: the models |

The sequence ID holds both accessions: `LC951420.1_cds_BIO40655.1_1` is protein BIO40655.1 in nucleotide record LC951420.1. Ranks that NCBI does not give are `NA`.

## Proteins for a DIAMOND search

A protein search finds more distant relatives of a gene than a nucleotide search. [Metagenomic-Targeted-gene-mapping](https://github.com/Peter-Kille/Metagenomic-Targeted-gene-mapping) does one if you add the two protein files:

```bash
./deploy.sh -n run1 -p epyc -t /path/to/trimmed -G -i 0.8 -q 0.5 \
    -g mygenes.fasta -x mygenes.taxonomy.tsv -P mygenes.faa -L mygenes.lookalikes.faa
```

- **`<name>.faa`** holds the kept genes, translated from `<name>.fasta`.
- **`<name>.lookalikes.faa`** holds the related proteins whose HMM score was too low. A read that fits one of these better than the gene is not counted. Genes that were rejected for another reason, such as a missing motif, may be real, so they are left out of both files.
- **Use `-x` for this.** Without it, wrongly named genes stay among the targets.
- **Check the score limit first.** A real gene that scores below the limit becomes a look-alike and takes reads away from your gene. This happens if the reference proteins do not cover all forms of the gene. Look in `<name>.hmm_rejected.tsv` for organisms that you expect to have the gene.

To add these files to a run that has already finished, give the same command again after `rm -f work/<name>/.done_{2B-check_hits,4-dedupe}`. The genomes are not searched again.

## What counts as redundant

A sequence is removed if it is **identical** to another, or lies **completely inside a longer one**, on either strand. There is no similarity threshold: sequences that differ by one base are both kept.

Identical sequences can come from different organisms, and only one of them is kept. Reads from such a gene cannot be told apart by species, so there is a choice (`-s`):

- `own` (default): the lineage of the sequence that is kept. The one with the most complete lineage and a named species is preferred.
- `lca`: only the ranks that all organisms with the identical sequence share, and `NA` below that. This is the cautious choice for counting reads per species. Fragments inside a longer sequence are not considered.

Either way, `metadata.tsv` lists all species with that sequence, and their shared lineage.

## How it works

- **The protein database is searched**, because each annotated coding sequence has its own record there, also when it lies in a genome. NCBI then returns only the coding sequence. A search of the nucleotide database would return whole genomes.
- **RefSeq `WP_` proteins** have no nucleotide sequence of their own. The pipeline looks up the identical GenBank proteins and takes one per species, so a gene variant that differs only in silent mutations within a species can be missed.
- **Taxids come with the records**, and lineages from NCBI Taxonomy, so the `accession2taxid` files (tens of GB) are not needed.
- Records without a nucleotide sequence, such as Swiss-Prot entries, are listed in `work/<name>/2-sequences/not_available.txt`.
- **The HMM** is made with MAFFT and `hmmbuild`, and searched with `hmmsearch`. The genomes are shared by up to 8 array tasks, 50 genomes at a time. An interrupted search carries on with the batches that are missing.
- **Changed settings.** Give the same command with the new setting: only the stages that depend on it run again. To repeat a search later, for new NCBI records, use a new `-n`.

Prof Peter Kille - kille@cardiff.cf.ac.uk
