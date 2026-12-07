# Simulation with user-specified ground truth

By default, the ground-truth events are inferred from the input BAM file, as described in the
[default tutorial](default_simulation.md). Alternatively, germline SNPs and indels, RNA editing
sites, somatic mutations and cell-population labels can be specified by the user. Each
user-specified file replaces the corresponding inferred event class; classes that are not
specified are inferred from the input BAM file and require the corresponding database. When
all event classes are specified, no external database is required.

This tutorial uses the example data downloaded in the
[default tutorial](default_simulation.md#example-data); template files for all event classes
are provided in the `scvarsim_example` directory.

**Contents**

1. [File formats](#file-formats)
2. [Simulation](#simulation)
3. [Output](#output)
4. [Simulation of complete chromosomes](#simulation-of-complete-chromosomes)

## File formats

Tables are tab-delimited text files with a header line and may be gzip-compressed. Positions
are 1-based, column names are case-insensitive, and only records on the chromosome given by
`--chrom` are used.

### Germline SNPs and indels (`--snps`, `--indels`)

A table or a VCF file is accepted for both options; the templates are `my_snps.tsv` and
`my_indels.vcf`. A table has the following format:

```
chrom   pos       ref   alt   genotype
chr19   45005766  C     A     1|1
chr19   45007882  C     A     1|0
chr19   45010293  C     T     0|1
chr19   45013373  T     A     0/1
chr19   45011443  T     G
```

The optional `genotype` column specifies the haplotype carrying the alternative allele, in
VCF notation: `1|0` (haplotype 0), `0|1` (haplotype 1) or `1|1` (both haplotypes;
homozygous). Variants with unphased (`0/1`) or missing genotypes are assigned to one randomly
selected haplotype. For VCF input, the `GT` field of the first sample is interpreted in the
same way. A single file containing both variant types may be supplied to both options:
`--snps` retains single-nucleotide substitutions and `--indels` retains insertions and
deletions.

### RNA editing sites (`--editing`)

A table is accepted; the template is `my_editing_by_population.tsv`:

```
chrom   pos       strand   level   cell_population
chr19   45703832  +                pop1
chr19   45694258  +
chr19   45636729  -        0.30    pop2
chr19   45680406  +        0.40
```

The `strand` column specifies the transcribed strand of the edited RNA. Sites are modeled as
A-to-I editing (A>G on the plus strand and T>C on the minus strand, in genomic coordinates)
unless `ref` and `alt` columns specify other alleles on the genomic strand (for example, `C`,
`T` and strand `+` for C-to-U editing). The optional `level` column (0.01–0.99) specifies the
site-specific editing level; if it is omitted, the level is estimated from the input BAM file
as the number of edited reads divided by the total number of reads at the site.

The optional `cell_population` column designates a site as cell-population-specific: editing
is restricted to reads from cells of the specified population, which requires cell-population
labels (`--cell-labels`, below). Sites without a population are edited in all cell
populations (ubiquitous editing). The template `my_editing.tsv` lists ubiquitous sites only.

### Somatic mutations (`--somatic`)

A table or a VCF file is accepted; the template is `my_somatic.tsv`:

```
chrom   pos       ref   alt
chr19   45001658  C     T
chr19   45067567  C     T
chr19   45163192  T     C
chr19   45001686  G     A
chr19   45063610  C     T
chr19   45120212  T     C
```

Only single-nucleotide substitutions are supported. For each chromosome, up to 400 mutations
(`--somatic-mutations`) are sampled uniformly from the listed sites that are expressed in the
simulated data and placed on the clonal phylogeny of one cell population. Somatic mutations
can be omitted with `--no-somatic`.

### Cell-population labels (`--cell-labels`)

By default, cells are partitioned into populations by Louvain clustering of the gene-by-cell
UMI count matrix (Seurat). Predefined cell-population labels, such as annotated cell types,
can instead be supplied as a table assigning each cell barcode to a population (template
`my_cell_labels.tsv`):

```
barcode            cell_population
AAACCTGAGACCCACC   pop11
AAACCTGAGAGGTAGA   pop5
```

Every barcode listed in `--barcodes` must be labeled; the Cell Ranger GEM-well suffix (`-1`)
is permitted. The labels are used to fit the expression model of each population, to
construct one clonal phylogeny per population and to define cell-population-specific RNA
editing.

### Hierarchy of event classes

User-specified events are subject to the same hierarchy as inferred events: positions of
germline variants are excluded from the RNA editing and somatic sets, and positions of RNA
editing sites are excluded from the somatic set.

## Simulation

The user-specified files are supplied to `scvarsim prepare`:

```bash
scvarsim prepare \
  --bam                       scvarsim_example/GM12878_chr19_example.bam \
  --barcodes                  scvarsim_example/barcodes.tsv.gz \
  --ref                       scvarsim_example/chr19.fa \
  --annotation                scvarsim_example/gencode.v42.basic.chr19_example.gff3.gz \
  --chrom                     chr19 \
  --allelic-ratios            scvarsim_resources/allelic_ratio_all_pooled.rds \
  --snps                      scvarsim_example/my_snps.tsv \
  --indels                    scvarsim_example/my_indels.vcf \
  --editing                   scvarsim_example/my_editing_by_population.tsv \
  --somatic                   scvarsim_example/my_somatic.tsv \
  --cell-labels               scvarsim_example/my_cell_labels.tsv \
  --out                       user_inputs \
  --threads                   4
```

The simulation is run as with the default settings; the parameters of `scvarsim simulate` are
listed in the [default tutorial](default_simulation.md#stage-2-simulation):

```bash
scvarsim simulate --inputs user_inputs --out user_output --threads 4
```

## Output

The output files are described in the [default tutorial](default_simulation.md#output). The
cell population of each simulated cell is listed in `cells.tsv`, and the population of each
cell-population-specific editing site is given in the `cell_population` column of
`truth/rna_editing_sites.tsv` (`all` for ubiquitous sites). Cell-level read counts in
`truth/cell_allele_counts.tsv.gz` can be aggregated by cell population; the following code
summarizes the edited and total reads of a cell-population-specific site in each population:

```python
import pandas as pd
cells = pd.read_csv("user_output/cells.tsv", sep="\t", dtype=str)
counts = pd.read_csv("user_output/truth/cell_allele_counts.tsv.gz", sep="\t", dtype={"cell": str})
site = counts[(counts["class"] == "RNA_editing") & (counts["pos"] == 45703832)]
site = site.merge(cells, left_on="cell", right_on="barcode")
print(site.groupby("cell_population")[["alt_reads", "total_reads"]].sum())
```

Edited reads are observed only in cells of the assigned population (`pop1`); reads from all
other populations remain unedited at this site.

## Simulation of complete chromosomes

The reference sequence and annotation of each GRCh38 chromosome are provided as a separate
download, as listed in the
[default tutorial](default_simulation.md#simulation-of-complete-chromosomes):

```bash
CHROM=chr1
wget https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_${CHROM}.tar.gz
tar -xzf scvarsim_GRCh38_${CHROM}.tar.gz
```

The user-specified files are supplied together with the files of the download; databases are
required only for event classes that are not specified by the user (dbSNP common variants are
included in the download; the COSMIC catalog is obtained as described in the
[default tutorial](default_simulation.md#simulation-of-complete-chromosomes)):

```bash
scvarsim prepare \
  --bam                       possorted_genome_bam.bam \
  --barcodes                  barcodes.tsv.gz \
  --ref                       scvarsim_GRCh38_chr1/chr1.fa \
  --annotation                scvarsim_GRCh38_chr1/gencode.v42.basic.chr1.gff3.gz \
  --chrom                     chr1 \
  --allelic-ratios            scvarsim_resources/allelic_ratio_all_pooled.rds \
  --snps                      my_snps.tsv \
  --indels                    my_indels.vcf \
  --editing                   my_editing.tsv \
  --somatic                   my_somatic.tsv \
  --cell-labels               my_cell_labels.tsv \
  --out                       chr1_inputs \
  --threads                   16
scvarsim simulate --inputs chr1_inputs --out chr1_output --threads 16
```
