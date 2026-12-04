# Cell populations and cell-population-specific RNA editing

scVarSim models each cell population separately: the expression model is fitted to each
population, each population receives its own clonal phylogeny, and RNA editing can be
restricted to a single population. This tutorial describes how to supply predefined
cell-population labels and how to designate cell-population-specific RNA editing sites. It
uses the example data and the `example_inputs` directory created in the
[simulation tutorial](simulation.md).

**Contents**

1. [User-defined cell populations](#user-defined-cell-populations)
2. [Cell-population-specific RNA editing sites](#cell-population-specific-rna-editing-sites)
3. [Randomly designated cell-population-specific sites](#randomly-designated-cell-population-specific-sites)
4. [Output](#output)

## User-defined cell populations

By default, cells are partitioned into populations by Louvain clustering of the
gene-by-cell UMI count matrix (Seurat). Predefined cell-population labels, such as annotated
cell types, can instead be supplied with `--cell-labels`, as a table assigning each cell
barcode to a population (template `my_cell_labels.tsv`):

```
barcode            cell_population
AAACCTGAGACCCACC   pop11
AAACCTGAGAGGTAGA   pop5
```

Every barcode listed in `--barcodes` must be labeled; the Cell Ranger GEM-well suffix (`-1`)
is permitted. The labels are used to fit the expression model of each population, to
construct one clonal phylogeny per population and to define cell-population-specific RNA
editing.

## Cell-population-specific RNA editing sites

RNA editing sites are modeled as ubiquitous by default. When labels are supplied, individual
RNA editing sites can be designated as cell-population-specific by adding a
`cell_population` column to the editing table (template `my_editing_by_population.tsv`):

```
chrom   pos       strand   level   cell_population
chr19   45703832  +                pop1
chr19   45694258  +
chr19   45636729  -        0.30    pop2
chr19   45680406  +        0.40
```

Editing at a designated site is restricted to reads from cells of the specified population;
sites without a population are modeled as ubiquitous. The labels and the editing table are
supplied to `scvarsim prepare`:

```bash
scvarsim prepare \
  --bam                       scvarsim_example/GM12878_chr19_example.bam \
  --barcodes                  scvarsim_example/barcodes.tsv.gz \
  --ref                       scvarsim_example/chr19.fa \
  --annotation                scvarsim_example/gencode.v42.basic.chr19_example.gff3.gz \
  --chrom                     chr19 \
  --allelic-ratios            scvarsim_resources/allelic_ratio_all_pooled.rds \
  --genetic-variants-database scvarsim_example/dbsnp_b151_common_chr19_example.vcf.gz \
  --cell-labels               scvarsim_example/my_cell_labels.tsv \
  --editing                   scvarsim_example/my_editing_by_population.tsv \
  --no-somatic \
  --out                       labels_inputs \
  --threads                   4
```

The simulation is run as usual:

```bash
scvarsim simulate --inputs labels_inputs --out labels_output --threads 4
```

## Randomly designated cell-population-specific sites

Alternatively, a fraction of the RNA editing sites can be designated as
cell-population-specific at random, each site being assigned to a randomly selected
population, as in the scVarSim 20261110 datasets (10% of sites). This option cannot be
combined with user-specified assignments:

```bash
scvarsim simulate --inputs example_inputs --out example_output_cts --cts-fraction 0.1 --threads 4
```

## Output

The cell population of each simulated cell is listed in `cells.tsv`, and the population of
each cell-population-specific editing site in the `cell_population` column of
`truth/rna_editing_sites.tsv` (`all` for ubiquitous sites). Cell-level read counts in
`truth/cell_allele_counts.tsv.gz` can be aggregated by cell population; the following code
summarizes the edited and total reads of a designated site in each population:

```python
import pandas as pd
cells = pd.read_csv("labels_output/cells.tsv", sep="\t", dtype=str)
counts = pd.read_csv("labels_output/truth/cell_allele_counts.tsv.gz", sep="\t", dtype={"cell": str})
site = counts[(counts["class"] == "RNA_editing") & (counts["pos"] == 45703832)]
site = site.merge(cells, left_on="cell", right_on="barcode")
print(site.groupby("cell_population")[["alt_reads", "total_reads"]].sum())
```

Edited reads are observed only in cells of the assigned population (`pop1`); reads from all
other populations remain unedited at this site.
