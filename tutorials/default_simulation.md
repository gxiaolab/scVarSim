# Simulation with default settings

This tutorial describes a complete simulation with scVarSim using the default settings. It
covers the inference of ground-truth events from a BAM file, the generation of synthetic
reads and the output files. Installation is described in the
[README](../README.md#installation), and commands are run from the directory into which the
data are downloaded. The specification of ground-truth events by the user is described in the
[user-specified ground truth tutorial](user_specified_ground_truth.md).

The input is a BAM file of 10x Genomics Chromium 3′ scRNA-seq data together with the
reference genome to which it was aligned. A simulation comprises two stages:

| stage | command | output |
|:---|:---|:---|
| 1. Preprocessing and inference of ground-truth events | `scvarsim prepare` | filtered reads and the SNPs, indels, RNA editing sites and somatic mutation candidates to be simulated |
| 2. Simulation | `scvarsim simulate` | synthetic FASTQ files, UMI count matrices and ground-truth annotations |

Simulations are performed per chromosome. The example dataset is simulated in approximately
5 min on four CPU cores; a complete chromosome requires several hours on a compute node (see
[Troubleshooting](#troubleshooting)).

**Contents**

1. [Example data](#example-data)
2. [Stage 1: Preprocessing and inference of ground-truth events](#stage-1-preprocessing-and-inference-of-ground-truth-events)
3. [Stage 2: Simulation](#stage-2-simulation)
4. [Output](#output)
5. [Simulation of complete chromosomes](#simulation-of-complete-chromosomes)
6. [Troubleshooting](#troubleshooting)

## Example data

The resource files comprise the empirical distribution of allelic ratios used to model
allele-specific expression (`allelic_ratio_all_pooled.rds`; King et al., 2026) and the DARNED
RNA editing database (`DARNED_hg38.txt.gz`; Kiran and Baranov, 2010) converted from hg19 to
GRCh38 coordinates. Download them together with the example dataset:

```bash
wget https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_resources.tar.gz
wget https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_example.tar.gz
tar -xzf scvarsim_resources.tar.gz
tar -xzf scvarsim_example.tar.gz
```

The example dataset comprises 10x Genomics Chromium 3′ v2 scRNA-seq reads of the human
lymphoblastoid cell line GM12878 (Osorio et al., 2019; 7,238 cells), restricted to a 1-Mb
region of chromosome 19 (45.0–46.0 Mb), together with the corresponding GRCh38 sequence,
GENCODE v42 annotation and dbSNP (build 151) common variants, and a demonstration somatic
mutation database (`somatic_database_demo_chr19_example.vcf.gz`). The demonstration database
lists seven single-nucleotide variant calls of the example dataset; it serves to illustrate
the workflow and is not a catalog of somatic mutations.

## Stage 1: Preprocessing and inference of ground-truth events

Ground-truth events are inferred from the input BAM file with `scvarsim prepare`:

```bash
scvarsim prepare \
  --bam                       scvarsim_example/GM12878_chr19_example.bam \
  --barcodes                  scvarsim_example/barcodes.tsv.gz \
  --ref                       scvarsim_example/chr19.fa \
  --annotation                scvarsim_example/gencode.v42.basic.chr19_example.gff3.gz \
  --chrom                     chr19 \
  --allelic-ratios            scvarsim_resources/allelic_ratio_all_pooled.rds \
  --genetic-variants-database scvarsim_example/dbsnp_b151_common_chr19_example.vcf.gz \
  --rna-editing-database      scvarsim_resources/DARNED_hg38.txt.gz \
  --somatic-database          scvarsim_example/somatic_database_demo_chr19_example.vcf.gz \
  --out                       example_inputs \
  --threads                   4
```

`scvarsim prepare` processes the input BAM file in three steps.

1. **Reads are filtered.** Reads lacking a cell barcode (`CB`) or UMI (`UB`) tag are removed, and
   PCR duplicates are collapsed within each cell (`umi_tools dedup`, exact UMI matching). Two
   classes of reads that produce systematic artifacts during read reconstruction are
   excluded: reads that are both soft-clipped and spliced, and reads spanning an intron
   longer than 10 kb.
2. **Candidate events are detected.** Reads are aggregated across all cells. Candidate germline
   variants and somatic mutations are called with `bcftools mpileup` and `bcftools call -mv`
   (minimum mapping and base quality 20; variant quality ≥ 20). Candidate RNA editing sites
   are identified at the positions listed in the RNA editing database with `samtools mpileup`
   (minimum mapping and base quality 20) and retained if supported by at least three reads
   carrying the reference allele and three reads carrying the edited allele.
3. **Candidates are assigned to event classes.** Candidates are matched to the reference
   databases (dbSNP, DARNED and the demonstration somatic mutation database in the example)
   by genomic position and by reference and alternative alleles, according to the following
   criteria:

| event class | candidates | inclusion criterion |
|:---|:---|:---|
| Germline SNP or indel | variant calls | listed in the genetic-variant database (`--genetic-variants-database`) |
| RNA editing site | positions of the RNA editing database (`--rna-editing-database`) with ≥ 3 reference-allele and ≥ 3 edited-allele reads | ≥ 3 reads from the annotated (transcribed) strand, the only reads that can be edited |
| Somatic mutation | variant calls | listed in the somatic mutation database (`--somatic-database`) |

The event classes are mutually exclusive and are assigned hierarchically: positions of
germline variants are excluded from the RNA editing and somatic sets, and positions of RNA
editing sites are excluded from the somatic set.

On completion, `scvarsim prepare` reports the number of events in each class:

```
  variant list                        sites   source
  germline SNPs                         187   variant calls in the genetic-variant database (...)
  germline indels                         4   variant calls in the genetic-variant database (...)
  RNA editing sites                     127   database sites with >= 3 reference and >= 3 edited reads (...)
  somatic mutation candidates             7   variant calls in the somatic mutation database (...)
```

Editing sites with an estimated editing level outside 0.01–0.99 are excluded from the
simulation.

### Input data

Cell Ranger and STARsolo outputs are supported, together with the reference genome and
annotation used for alignment:

| option | Cell Ranger | STARsolo |
|:---|:---|:---|
| `--bam` | `outs/possorted_genome_bam.bam` | `Aligned.sortedByCoord.out.bam` (generated with `--outSAMattributes CB UB`) |
| `--barcodes` | `outs/filtered_feature_bc_matrix/barcodes.tsv.gz` | `Solo.out/Gene/filtered/barcodes.tsv` |
| `--ref` | `refdata-*/fasta/genome.fa` | FASTA file used to build the index |
| `--annotation` | `refdata-*/genes/genes.gtf(.gz)` | GTF or GFF3 file used to build the index |

Reference sequences, annotations and dbSNP common variants of complete GRCh38 chromosomes
are provided as described in
[Simulation of complete chromosomes](#simulation-of-complete-chromosomes). Chromosome names
must follow the `chr1`, `chr2`, … convention used by GENCODE, UCSC and 10x Genomics
references. Stages 1 and 2 are run separately for each chromosome.

### Reference resources

Each resource is specified as a file and can be replaced by a user-specified file in the
same format:

| option | content | format |
|:---|:---|:---|
| `--allelic-ratios` | empirical distribution of allelic expression ratios; one ratio is sampled per gene or intergene | R data file (`.rds`) containing a numeric vector, or a text file with one ratio (0–1) per line |
| `--genetic-variants-database` | known germline variants (dbSNP in the example) | bgzip-compressed, tabix-indexed VCF file |
| `--rna-editing-database` | known RNA editing sites (DARNED in the example) | table with the columns `chrom`, `coordinate`, `strand`, `inchr` and `inrna` (DARNED format: bases on the transcribed strand, `I` for inosine) |
| `--somatic-database` | known somatic mutations (demonstration database in the example) | one or more VCF files (plain or bgzip-compressed) |

`--allelic-ratios` is always required; the genetic-variant, RNA editing and somatic mutation
databases are required only for the event classes that are inferred from the input BAM file
and not specified by the user. Other databases, such as REDIportal for RNA editing, can be
used after conversion to these formats, and catalogs of somatic mutations, such as COSMIC
(Tate et al., 2019; see [Simulation of complete chromosomes](#simulation-of-complete-chromosomes)),
can be supplied to `--somatic-database` as VCF files.

## Stage 2: Simulation

Synthetic reads and ground-truth annotations are generated with `scvarsim simulate`:

```bash
scvarsim simulate --inputs example_inputs --out example_output --threads 4
```

On completion, a summary is reported; values vary slightly between runs owing to stochastic
sampling:

```
[scvarsim] done in 5.4 min. Output: example_output
  cells                                      7238
  read pairs                                 324446
  germline SNPs (with >=1 ALT read)          185
  germline indels (with >=1 ALT read)        4
  RNA editing sites (with >=1 edited read)   119
  somatic mutations                          6
```

The synthetic dataset contains the same number of cells as the input. The following
parameters can be changed:

| parameter | default | description | affected output |
|:---|:---|:---|:---|
| `--replicate` *r* | `1` | independent simulation replicate; random seeds are offset by 1,000 × (*r* − 1) | all outputs |
| `--cts-fraction` *f* | `0` | fraction of RNA editing sites designated as cell-population-specific, each assigned to a randomly selected population | `cell_population` column of `truth/rna_editing_sites.tsv`; edited reads |
| `--error-profile` *file* | estimated from the input BAM | position-specific substitution profile in the format written by fgbio `ErrorRateByReadPosition` (columns `position`, `error_rate` and the twelve substitution rates `a_to_c_error_rate` to `t_to_g_error_rate`); profiles of previous simulations (`truth/sequencing_error_rates.txt`) can be reused | sequencing errors in `reads/`; `truth/sequencing_error_rates.txt` |
| `--allelic-ratios` *file* | file given to `scvarsim prepare` | distribution from which the allelic expression ratio of each gene and intergene is sampled | `truth/allelic_ratios.tsv`; allelic balance of reads |
| `--somatic-mutations` *n* | `400` | maximum number of somatic mutations per chromosome, sampled uniformly from the candidate sites that are expressed in the simulated data | `truth/somatic_mutations.tsv` |
| `--somatic-min-alt-reads` *n* | `1` | minimum number of alternative-allele reads from the carrier cells of each somatic mutation; `0` admits mutations not represented in the reads | `truth/somatic_mutations.tsv` |
| `--clone-beta` *β* | `0` | Aldous beta-splitting parameter of the clonal phylogenies: `0`, Yule model; `-1.5`, PDA model; larger values, more balanced trees | `truth/clone_tree.tsv` |
| `--clone-alpha` *α* | `1` | concentration of the symmetric Dirichlet distribution of clone proportions; smaller values give more unequal clone sizes | `truth/cell_clones.tsv` |
| `--clone-leaves` *min max* | `3 8` | bounds on the number of terminal clones per cell population | `truth/clone_tree.tsv` |
| `--clone-leaves-scale` *s* | `20` | number of terminal clones per population, round(√(cells / *s*)), within the bounds above | `truth/clone_tree.tsv` |
| `--threads` *n* | `4` | number of CPU cores | — |
| `--keep-work` | off | retains the intermediate files in `work/` | `work/` |

## Output

The output directory contains the synthetic reads, the synthetic UMI count matrices and the
ground-truth annotations.

The directory `reads/` contains the synthetic reads, which are named according to the Cell
Ranger convention:

| file | content |
|:---|:---|
| `GM12878_chr19_example_S1_L001_R1_001.fastq.gz` | read 1: cell barcode (16 nt) and UMI (10 nt) |
| `GM12878_chr19_example_S1_L001_R2_001.fastq.gz` | read 2: cDNA |

The file `cells.tsv` lists the synthetic cell barcodes and their cell-population labels.

The directory `expression/` contains the synthetic UMI count matrices:

| file | content |
|:---|:---|
| `gene_counts.tsv.gz` | synthetic gene-by-cell UMI count matrix |
| `intergene_counts.tsv.gz` | synthetic intergene-by-cell UMI count matrix |

The directory `truth/` contains the ground-truth annotations:

| file | content |
|:---|:---|
| `germline_snps.tsv` | SNPs: haplotype, reference- and alternative-allele read counts |
| `germline_indels.tsv` | indels: haplotype, alternative-allele and total read counts |
| `germline_variants.vcf.gz` | SNPs and indels supported by at least one read (VCF) |
| `rna_editing_sites.tsv` | editing sites: strand, editing level, edited and unedited read counts, cell population |
| `somatic_mutations.tsv` | somatic mutations: clone, cell population, carrier cells, alternative-allele reads |
| `somatic_mutations.vcf` | somatic mutations (VCF) |
| `somatic_carrier_cells.tsv` | true carrier cells of each mutation; `has_alt_reads = 1` for observed carriers |
| `clone_tree.tsv` | clonal phylogenies (one per cell population) |
| `cell_clones.tsv` | clone assignment of each cell |
| `cell_allele_counts.tsv.gz` | single-cell ground truth: alternative-allele and total read counts per site and cell |
| `allelic_ratios.tsv` | allelic expression ratio of each gene and intergene |
| `read_haplotypes.tsv.gz` | allelic origin (haplotype) of each read |
| `sequencing_error_rates.txt` | position-specific substitution profile used for the simulation |

Read counts in the ground-truth annotations refer to the final synthetic reads, after the
introduction of sequencing errors. Because an event can be detected only if it is
represented in the reads, benchmarking ground truth should be restricted to sites with read
support, for example `alt_reads > 0` or `edited_reads > 0`.

The file `cell_allele_counts.tsv.gz` provides the single-cell ground truth. For each SNP,
indel, RNA editing site and somatic mutation, and for each cell with at least one covering
read, it reports the number of reads carrying the alternative (or edited) allele, the total
number of covering reads and their ratio (the allelic ratio, or the cell-level editing
level).

## Simulation of complete chromosomes

The example is restricted to a 1-Mb region. For complete chromosomes, the reference resources
of each GRCh38 chromosome are provided as a separate download:

[chr1](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr1.tar.gz) · [chr2](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr2.tar.gz) · [chr3](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr3.tar.gz) · [chr4](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr4.tar.gz) · [chr5](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr5.tar.gz) · [chr6](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr6.tar.gz) ·
[chr7](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr7.tar.gz) · [chr8](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr8.tar.gz) · [chr9](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr9.tar.gz) · [chr10](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr10.tar.gz) · [chr11](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr11.tar.gz) · [chr12](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr12.tar.gz) ·
[chr13](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr13.tar.gz) · [chr14](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr14.tar.gz) · [chr15](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr15.tar.gz) · [chr16](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr16.tar.gz) · [chr17](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr17.tar.gz) · [chr18](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr18.tar.gz) ·
[chr19](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr19.tar.gz) · [chr20](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr20.tar.gz) · [chr21](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr21.tar.gz) · [chr22](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chr22.tar.gz) · [chrX](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chrX.tar.gz) · [chrY](https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_chrY.tar.gz)

```bash
CHROM=chr1
wget https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_GRCh38_${CHROM}.tar.gz
tar -xzf scvarsim_GRCh38_${CHROM}.tar.gz
```

Each download contains the following files (shown for chromosome 1):

| file | content | option |
|:---|:---|:---|
| `chr1.fa` | GRCh38.p13 sequence (GENCODE release 42) | `--ref` |
| `gencode.v42.basic.chr1.gff3.gz` | GENCODE v42 basic gene annotation (primary assembly) | `--annotation` |
| `dbsnp_b151_common_chr1.vcf.gz` | dbSNP build 151 common variants | `--genetic-variants-database` |

The allelic-ratio distribution and the DARNED RNA editing database in
`scvarsim_resources.tar.gz` (see [Example data](#example-data)) apply to all chromosomes.

The COSMIC catalog of somatic mutations (Tate et al., 2019) cannot be redistributed and is
obtained from the COSMIC website:

1. Register at <https://cancer.sanger.ac.uk/cosmic/register> (free for academic use) and log
   in.
2. Download the GRCh38 files Genome Screens Mutant VCF (normalized) and Non Coding Variants
   VCF (normalized) from <https://cancer.sanger.ac.uk/cosmic/download/cosmic>. For release
   v104, the direct links are
   [Genome Screens Mutant](https://cancer.sanger.ac.uk/cosmic/download/cosmic/v104/genomescreensmutantvcfnormal)
   and
   [Non Coding Variants](https://cancer.sanger.ac.uk/cosmic/download/cosmic/v104/noncodingvariantsvcfnormal).
3. Extract the two archives:

```bash
mkdir cosmic
for f in Cosmic_*_VcfNormal_*_GRCh38.tar; do tar -xf "$f" -C cosmic; done
```

The genome-wide COSMIC files are supplied to `--somatic-database` for every chromosome;
records of other chromosomes are ignored. A complete chromosome is then simulated as follows,
with the BAM file and cell barcodes of a Cell Ranger or STARsolo alignment to GRCh38 (see
[Input data](#input-data)):

```bash
scvarsim prepare \
  --bam                       possorted_genome_bam.bam \
  --barcodes                  barcodes.tsv.gz \
  --ref                       scvarsim_GRCh38_chr1/chr1.fa \
  --annotation                scvarsim_GRCh38_chr1/gencode.v42.basic.chr1.gff3.gz \
  --chrom                     chr1 \
  --allelic-ratios            scvarsim_resources/allelic_ratio_all_pooled.rds \
  --genetic-variants-database scvarsim_GRCh38_chr1/dbsnp_b151_common_chr1.vcf.gz \
  --rna-editing-database      scvarsim_resources/DARNED_hg38.txt.gz \
  --somatic-database          cosmic/Cosmic_GenomeScreensMutant_Normal_v104_GRCh38.vcf.gz \
                              cosmic/Cosmic_NonCodingVariants_Normal_v104_GRCh38.vcf.gz \
  --out                       chr1_inputs \
  --threads                   16
scvarsim simulate --inputs chr1_inputs --out chr1_output --threads 16
```

If the reads were aligned with a different GRCh38 annotation, the reference sequence and
annotation used for alignment can be supplied instead of the files of the download. The
computational resources required for complete chromosomes are listed under
[Troubleshooting](#troubleshooting).

## Troubleshooting

| message or question | explanation |
|:---|:---|
| `cannot find …` | The conda environment is not active. Run `conda activate scvarsim` and then `scvarsim check`. |
| `WARNING: … quota(s) could not be filled` | This warning is reported when fewer somatic candidate sites are expressed than the number of somatic mutations to be simulated (`--somatic-mutations`). All available sites are used. |
| Intermediate files | Intermediate files are deleted on completion. The option `--keep-work` retains them in `example_output/work/` (approximately 100 GB per chromosome). |
| Computational resources | Stages 1 and 2 are run once per chromosome, for example as separate cluster jobs. The GM12878 simulations of chromosomes 1, 2, 3 and 19 required 16 CPU cores, 260–300 GB of memory and 4–10 h per chromosome. |
