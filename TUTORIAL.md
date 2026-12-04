<h1 align="center">scVarSim tutorial</h1>

<p align="center">
  <em>Nucleotide-resolution simulation of single-cell transcriptomes with ground truth for germline variants, somatic mutations and RNA editing</em>
</p>

<p align="center">
  <img alt="Platform: Linux" src="https://img.shields.io/badge/platform-Linux-informational">
  <img alt="Python 3.9" src="https://img.shields.io/badge/python-3.9-blue">
  <img alt="R 4.2" src="https://img.shields.io/badge/R-4.2-blue">
  <img alt="Reference: GRCh38" src="https://img.shields.io/badge/reference-GRCh38-lightgrey">
  <img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-green">
</p>

scVarSim is a reference data-driven framework for simulating single-cell RNA sequencing
(scRNA-seq) reads with ground truth for germline variants (single-nucleotide polymorphisms,
SNPs, and small insertions and deletions, indels), somatic mutations and RNA editing events
at single-cell and pseudobulk resolution. Using aligned reads from a 10x Genomics Chromium 3′
dataset as reference, scVarSim jointly models gene expression, genomic read coverage,
transcript splicing, allele-specific expression, somatic clonal structure and
sequencing-error profiles. The synthetic data enable systematic benchmarking of variant
calling, RNA editing detection and somatic mutation detection methods.

The input is a BAM file of 10x Genomics Chromium 3′ scRNA-seq data together with the
reference genome to which it was aligned. A simulation comprises three stages:

| stage | command | output |
|:---|:---|:---|
| **1. Preprocessing and inference of ground-truth events** | `scvarsim prepare` | filtered reads and the SNPs, indels, RNA editing sites and somatic mutation candidates to be simulated |
| **2. Simulation** | `scvarsim simulate` | synthetic FASTQ files and ground-truth annotations |
| **3. Benchmarking** | user-supplied tools | alignment of the synthetic reads, detection of variants or editing sites, and comparison with the ground truth |

```mermaid
flowchart LR
    subgraph IN["Input"]
        direction TB
        in1["10x scRNA-seq BAM<br/>and cell barcodes"]
        in2["Reference genome<br/>and annotation"]
        in3["Reference resources<br/>allelic ratios, genetic-variant,<br/>RNA editing and COSMIC databases"]
    end
    subgraph S1["Stage 1 · scvarsim prepare"]
        direction TB
        p1["Read filtering"] --> p2["Candidate detection"] --> p3["Assignment to<br/>event classes"]
    end
    subgraph S2["Stage 2 · scvarsim simulate"]
        direction TB
        s1["Synthetic FASTQ files"]
        s2["Ground truth at single-cell<br/>and pseudobulk resolution"]
    end
    subgraph S3["Stage 3 · benchmarking"]
        direction TB
        b1["Alignment, detection and<br/>comparison with the ground truth"]
    end
    IN --> S1 --> S2 --> S3
```

> [!NOTE]
> Simulations are performed per chromosome. The example dataset is simulated in approximately
> 5 min on four CPU cores; a complete chromosome requires several hours on a compute node
> (see [Troubleshooting](#troubleshooting)).

**Contents**

- [0. Installation](#0-installation)
- [1. Preprocessing and inference of ground-truth events](#1-preprocessing-and-inference-of-ground-truth-events)
  - [Input data](#input-data) · [Reference resources](#reference-resources) · [User-specified ground-truth events](#user-specified-ground-truth-events-optional) · [User-specified cell populations](#user-specified-cell-populations-optional)
- [2. Simulation](#2-simulation)
- [3. Output and benchmarking](#3-output-and-benchmarking)
- [Troubleshooting](#troubleshooting)

---

## 0. Installation

**Software.** scVarSim runs on Linux. The conda environment specifies the software versions
used to generate the scVarSim 20261110 datasets:

```bash
git clone https://github.com/gxiaolab/scVarSim.git
cd scVarSim
conda env create -f environment.yml          # 10-20 min
conda activate scvarsim
Rscript -e 'remotes::install_github("JSB-UCLA/scDesign2", ref = "f32cfe0ec4cbfb48af5781502c92cec0d7ef0552", upgrade = "never")'
pip install .
scvarsim check                               # the last line should read "All good."
```

**Resource files and example dataset.** The resource files comprise the empirical
distribution of allelic ratios used to model allele-specific expression
(`allelic_ratio_all_pooled.rds`; King et al., 2026) and the DARNED RNA editing database
(`DARNED_hg38.txt.gz`; Kiran and Baranov, 2010) converted from hg19 to GRCh38 coordinates.
Download them together with the example dataset:

```bash
wget https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_resources.tar.gz
wget https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_example.tar.gz
tar -xzf scvarsim_resources.tar.gz
tar -xzf scvarsim_example.tar.gz
```

The example dataset comprises 10x Genomics Chromium 3′ v2 scRNA-seq reads of the human
lymphoblastoid cell line GM12878 (Osorio et al., 2019; 7,238 cells), restricted to a 1-Mb
region of chromosome 19 (45.0–46.0 Mb), together with the corresponding GRCh38 sequence,
GENCODE v42 annotation and dbSNP (build 151) common variants.

**COSMIC.**

> [!IMPORTANT]
> Somatic mutation candidates are drawn from the COSMIC catalog (Tate et al., 2019), which
> cannot be redistributed. After registration (free for academic use), download the following
> GRCh38 files and extract them into a directory named `cosmic`:
>
> - Genome Screens Mutant VCF (normalized): <https://cancer.sanger.ac.uk/cosmic/download/cosmic/v104/genomescreensmutantvcfnormal>
> - Non Coding Variants VCF (normalized): <https://cancer.sanger.ac.uk/cosmic/download/cosmic/v104/noncodingvariantsvcfnormal>

```bash
mkdir cosmic
for f in Cosmic_*_VcfNormal_*_GRCh38.tar; do tar -xf "$f" -C cosmic; done
ls cosmic/*.vcf.gz      # Cosmic_GenomeScreensMutant_Normal_v104_GRCh38.vcf.gz, Cosmic_NonCodingVariants_Normal_v104_GRCh38.vcf.gz
```

COSMIC v104 was used for the scVarSim 20261110 datasets; later releases are supported.

---

## 1. Preprocessing and inference of ground-truth events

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
  --cosmic-coding             cosmic/Cosmic_GenomeScreensMutant_Normal_v104_GRCh38.vcf.gz \
  --cosmic-noncoding          cosmic/Cosmic_NonCodingVariants_Normal_v104_GRCh38.vcf.gz \
  --out                       example_inputs \
  --threads                   4
```

`scvarsim prepare` processes the input BAM file in three steps.

1. **Read filtering.** Reads lacking a cell barcode (`CB`) or UMI (`UB`) tag are removed, and
   PCR duplicates are collapsed within each cell (`umi_tools dedup`, exact UMI matching). Two
   classes of reads that produce systematic artifacts during read reconstruction are
   excluded: reads that are both soft-clipped and spliced, and reads spanning an intron
   longer than 10 kb.
2. **Candidate detection.** Reads are aggregated across all cells. Candidate germline
   variants and somatic mutations are called with `bcftools mpileup` and `bcftools call -mv`
   (minimum mapping and base quality 20; variant quality ≥ 20). Candidate RNA editing sites
   are identified at the positions listed in the RNA editing database with `samtools mpileup`
   (minimum mapping and base quality 20) and retained if supported by at least three reads
   carrying the reference allele and three reads carrying the edited allele.
3. **Assignment to event classes.** Candidates are matched to the reference databases by
   genomic position and reference and alternative alleles (dbSNP, DARNED and COSMIC in the
   example):

| event class | candidates | inclusion criterion | model |
|:---|:---|:---|:---|
| **Germline SNP or indel** | variant calls | listed in the genetic-variant database (`--genetic-variants-database`) | variants with an allele frequency (AF; alternative-allele reads divided by total reads, aggregated across cells) > 0.9 are modeled as homozygous and assigned to both haplotypes; all other variants are modeled as heterozygous and assigned to one randomly selected haplotype |
| **RNA editing site** | positions of the RNA editing database (`--rna-editing-database`) with ≥ 3 reference-allele and ≥ 3 edited-allele reads | ≥ 3 reads from the annotated (transcribed) strand, the only reads that can be edited | modeled as ubiquitous (edited in all cell populations); the site-specific editing level is estimated as the number of edited reads divided by the total number of reads at the site |
| **Somatic mutation** | variant calls | listed in COSMIC (`--cosmic-coding`, `--cosmic-noncoding`) | single-nucleotide variants, classified as coding or non-coding according to the COSMIC catalog |

The event classes are mutually exclusive and are assigned hierarchically, as in the scVarSim
20261110 datasets: positions of germline variants are excluded from the RNA editing and
somatic sets, and positions of RNA editing sites are excluded from the somatic set.

On completion, `scvarsim prepare` reports the number of events in each class:

```
  variant list                        sites   source
  germline SNPs                         187   variant calls in the genetic-variant database (...)
  germline indels                         4   variant calls in the genetic-variant database (...)
  RNA editing sites                     127   database sites with >= 3 reference and >= 3 edited reads (...)
  somatic candidates (coding)             2   variant calls in COSMIC (...)
  somatic candidates (noncoding)          1
```

> [!NOTE]
> Editing sites with an estimated editing level outside 0.01–0.99 are excluded from the
> simulation, as in the scVarSim 20261110 datasets. Because GM12878 is a non-malignant cell
> line, few variant calls match COSMIC; additional somatic mutations can be specified by the
> user (see below).

### Input data

Cell Ranger and STARsolo outputs are supported, together with the reference genome and
annotation used for alignment:

| option | Cell Ranger | STARsolo |
|:---|:---|:---|
| `--bam` | `outs/possorted_genome_bam.bam` | `Aligned.sortedByCoord.out.bam` (generated with `--outSAMattributes CB UB`) |
| `--barcodes` | `outs/filtered_feature_bc_matrix/barcodes.tsv.gz` | `Solo.out/Gene/filtered/barcodes.tsv` |
| `--ref` | `refdata-*/fasta/genome.fa` | FASTA file used to build the index |
| `--annotation` | `refdata-*/genes/genes.gtf(.gz)` | GTF or GFF3 file used to build the index |

For `--genetic-variants-database`, dbSNP build 151 common variants are available from NCBI
(`https://ftp.ncbi.nih.gov/snp/organisms/human_9606_b151_GRCh38p7/VCF/00-common_all.vcf.gz`
and the corresponding `.tbi` index).

> [!IMPORTANT]
> Chromosome names must follow the `chr1`, `chr2`, … convention used by GENCODE, UCSC and
> 10x Genomics references. Stages 1 and 2 are run separately for each chromosome.

### Reference resources

Each resource is specified as a file and can be replaced by a user-specified file in the
same format:

| option | content | format |
|:---|:---|:---|
| `--allelic-ratios` | empirical distribution of allelic expression ratios; one ratio is sampled per gene or intergene | R data file (`.rds`) containing a numeric vector, or a text file with one ratio (0–1) per line |
| `--genetic-variants-database` | known germline variants (dbSNP in the example) | bgzip-compressed, tabix-indexed VCF file |
| `--rna-editing-database` | known RNA editing sites (DARNED in the example) | table with the columns `chrom`, `coordinate`, `strand`, `inchr` and `inrna` (DARNED format: bases on the transcribed strand, `I` for inosine) |
| `--cosmic-coding`, `--cosmic-noncoding` | known somatic mutations (coding and non-coding pools) | VCF files (COSMIC normalized VCF format) |

`--allelic-ratios` is always required; the genetic-variant, RNA editing and somatic mutation
databases are required only for the event classes that are inferred from the input BAM file.
Other databases, such as REDIportal for RNA editing, can be used after conversion to these
formats.

### User-specified ground-truth events (optional)

Each of the following options replaces the corresponding inferred event class; classes that
are not specified are inferred from the input BAM file. Template files are provided in the
example directory. When all four classes are specified, no external database is required:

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
  --editing                   scvarsim_example/my_editing.tsv \
  --somatic                   scvarsim_example/my_somatic.tsv \
  --out                       my_inputs \
  --threads                   4
```

Tables are tab-delimited text files with a header line and may be gzip-compressed. Positions
are 1-based, column names are case-insensitive, and only records on the chromosome given by
`--chrom` are used.

#### Germline SNPs and indels — `--snps`, `--indels`

Templates `my_snps.tsv` and `my_indels.vcf`; a table or a VCF file is accepted:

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

#### RNA editing sites — `--editing`

Template `my_editing.tsv`; a table is accepted:

```
chrom   pos       strand   level
chr19   45680406  +        0.30
chr19   45694258  +
chr19   45636729  -        0.10
```

The `strand` column specifies the transcribed strand of the edited RNA. Sites are modeled as
A-to-I editing (A>G on the plus strand and T>C on the minus strand, in genomic coordinates)
unless `ref` and `alt` columns specify other alleles on the genomic strand (for example, `C`,
`T` and strand `+` for C-to-U editing). The optional `level` column (0.01–0.99) specifies the
site-specific editing level; if it is omitted, the level is estimated from the input BAM file
as the number of edited reads divided by the total number of reads at the site.

#### Somatic mutations — `--somatic`

Template `my_somatic.tsv`; a table or a VCF file is accepted:

```
chrom   pos       ref   alt   class
chr19   45001658  C     T     coding
chr19   45067567  C     T     coding
chr19   45163192  T     C
chr19   45001686  G     A     noncoding
chr19   45063610  C     T
chr19   45120212  T     C
```

Only single-nucleotide substitutions are supported. The optional `class` column (`coding` or
`noncoding`) assigns each site to one of two candidate pools; if it is omitted, sites within
annotated coding sequences (CDS) are classified as coding. For each chromosome, up to 200
coding and 200 non-coding mutations are sampled uniformly from the listed sites that are
expressed in the simulated data.

> [!NOTE]
> User-specified events are subject to the same hierarchy as inferred events: positions of
> germline variants are excluded from the RNA editing and somatic sets, and positions of RNA
> editing sites are excluded from the somatic set. Somatic mutations can be omitted with
> `--no-somatic`.

### User-specified cell populations (optional)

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
editing. When labels are supplied, individual RNA editing sites can be designated as
cell-population-specific by adding a `cell_population` column to the editing table (template
`my_editing_by_population.tsv`):

```
chrom   pos       strand   level   cell_population
chr19   45703832  +                pop1
chr19   45694258  +
chr19   45636729  -        0.30    pop2
chr19   45680406  +        0.40
```

Editing at a designated site is restricted to reads from cells of the specified population;
sites without a population are modeled as ubiquitous. For example:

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

---

## 2. Simulation

```bash
scvarsim simulate --inputs example_inputs --out example_output --threads 4
```

On completion, a summary is reported; values vary slightly between runs owing to stochastic
sampling:

```
[scvarsim] done in 3.1 min. Output: example_output
  cells                                      7238
  read pairs                                 323925
  germline SNPs (with >=1 ALT read)          185
  germline indels (with >=1 ALT read)        4
  RNA editing sites (with >=1 edited read)   123
  somatic mutations                          2
```

The synthetic dataset contains the same number of cells as the input. The defaults of all
parameters correspond to the scVarSim 20261110 datasets; the following parameters can be
changed:

| parameter | default | description | affected output |
|:---|:---|:---|:---|
| `--replicate` *r* | `1` | independent simulation replicate; random seeds are offset by 1,000 × (*r* − 1) | all outputs |
| `--cts-fraction` *f* | `0` | fraction of RNA editing sites designated as cell-population-specific, each assigned to a randomly selected population (0.1 for the 20261110 datasets); cannot be combined with user-specified population assignments | `cell_population` column of `truth/rna_editing_sites.tsv`; edited reads |
| `--error-profile` *file* | estimated from the input BAM | position-specific substitution profile in the format written by fgbio `ErrorRateByReadPosition` (columns `position`, `error_rate` and the twelve substitution rates `a_to_c_error_rate` to `t_to_g_error_rate`); profiles of previous simulations (`truth/sequencing_error_rates.txt`) can be reused | sequencing errors in `reads/`; `truth/sequencing_error_rates.txt` |
| `--allelic-ratios` *file* | file given to `scvarsim prepare` | distribution from which the allelic expression ratio of each gene and intergene is sampled | `truth/allelic_ratios.tsv`; allelic balance of reads |
| `--somatic-coding` *n* | `200` | maximum number of coding somatic mutations per chromosome | `truth/somatic_mutations.tsv` |
| `--somatic-noncoding` *n* | `200` | maximum number of non-coding somatic mutations per chromosome | `truth/somatic_mutations.tsv` |
| `--somatic-min-alt-reads` *n* | `1` | minimum number of alternative-allele reads from the carrier cells of each somatic mutation; `0` admits mutations not represented in the reads | `truth/somatic_mutations.tsv` |
| `--clone-beta` *β* | `0` | Aldous beta-splitting parameter of the clonal phylogenies: `0`, Yule model; `-1.5`, PDA model; larger values, more balanced trees | `truth/clone_tree.tsv` |
| `--clone-alpha` *α* | `1` | concentration of the symmetric Dirichlet distribution of clone proportions; smaller values give more unequal clone sizes | `truth/cell_clones.tsv` |
| `--clone-leaves` *min max* | `3 8` | bounds on the number of terminal clones per cell population | `truth/clone_tree.tsv` |
| `--clone-leaves-scale` *s* | `20` | number of terminal clones per population, round(√(cells / *s*)), within the bounds above | `truth/clone_tree.tsv` |
| `--threads` *n* | `4` | number of CPU cores | — |
| `--keep-work` | off | retains the intermediate files in `work/` | `work/` |

The output files are described in [Section 3](#3-output-and-benchmarking).

---

## 3. Output and benchmarking

**`reads/`** — synthetic reads, named according to the Cell Ranger convention

| file | content |
|:---|:---|
| `GM12878_chr19_example_S1_L001_R1_001.fastq.gz` | read 1: cell barcode (16 nt) and UMI (10 nt) |
| `GM12878_chr19_example_S1_L001_R2_001.fastq.gz` | read 2: cDNA |

**`cells.tsv`** — synthetic cell barcodes and cell-population labels

**`expression/`** — synthetic expression

| file | content |
|:---|:---|
| `gene_counts.tsv.gz` | synthetic gene-by-cell UMI count matrix |
| `intergene_counts.tsv.gz` | synthetic intergene-by-cell UMI count matrix |

**`truth/`** — ground-truth annotations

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

> [!TIP]
> Read counts in the ground-truth annotations refer to the final synthetic reads, after the
> introduction of sequencing errors. Because an event can be detected only if it is
> represented in the reads, benchmarking ground truth should be restricted to sites with read
> support, for example `alt_reads > 0` or `edited_reads > 0`.

`cell_allele_counts.tsv.gz` provides the single-cell ground truth: for each SNP, indel, RNA
editing site and somatic mutation, and for each cell with at least one covering read, the
number of reads carrying the alternative (or edited) allele, the total number of covering
reads and their ratio (the allelic ratio, or the cell-level editing level).

### Alignment

Synthetic reads can be aligned as 10x Genomics data, for example with STARsolo (`index/`
denotes a STAR index of the reference genome). Because synthetic cell barcodes are generated
at random, the list of synthetic barcodes is supplied as the barcode whitelist:

```bash
tail -n +2 example_output/cells.tsv | cut -f1 > sim_barcodes.txt
STAR --runThreadN 4 --genomeDir index/ \
     --readFilesIn example_output/reads/*_R2_001.fastq.gz example_output/reads/*_R1_001.fastq.gz \
     --readFilesCommand zcat --soloType CB_UMI_Simple --soloCBwhitelist sim_barcodes.txt \
     --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 10 \
     --outSAMattributes NH HI nM AS CR UR CB UB --outSAMtype BAM SortedByCoordinate
```

### Evaluation

Germline SNP and indel calls (a bgzip-compressed, indexed VCF file) can be compared with the
ground truth by exact matching of position and alleles:

```bash
bcftools isec -c none -p isec my_calls.vcf.gz example_output/truth/germline_variants.vcf.gz
# isec/0000.vcf: false positives;  isec/0001.vcf: missed variants;  isec/0002.vcf: true positives
```

RNA editing calls (or somatic mutation calls, using `somatic_mutations.tsv`) can be
evaluated as follows:

```python
import pandas as pd
truth = pd.read_csv("example_output/truth/rna_editing_sites.tsv", sep="\t")
truth = truth[truth.edited_reads > 0]
calls = pd.read_csv("my_editing_calls.tsv", sep="\t")          # needs columns chrom, pos
t, c = set(zip(truth.chrom, truth.pos)), set(zip(calls.chrom, calls.pos))
tp = len(t & c)
print("precision %.3f  recall %.3f" % (tp / len(c), tp / len(t)))
```

For cell-level evaluation of somatic mutation calls, the (mutation, cell) pairs reported by a
caller can be compared with `somatic_carrier_cells.tsv`; cell populations are listed in
`cells.tsv`, and the clonal structure in `clone_tree.tsv` and `cell_clones.tsv`. Ground-truth
haplotypes for the evaluation of phasing are given in the `haplotype` column of the germline
tables (`0`, `1` or `both`).

---

## Troubleshooting

| message or question | explanation |
|:---|:---|
| `cannot find …` | the conda environment is not active; run `conda activate scvarsim` and `scvarsim check` |
| `WARNING: … quota(s) could not be filled` | reported when fewer somatic candidate sites are expressed than the 200 coding and 200 non-coding mutations simulated per chromosome; all available sites are used |
| Intermediate files | deleted on completion; `--keep-work` retains them in `example_output/work/` (approximately 100 GB per chromosome) |
| Computational resources | Stages 1 and 2 are run once per chromosome, for example as separate cluster jobs. The GM12878 simulations of chromosomes 1, 2, 3 and 19 required 16 CPU cores, 260–300 GB of memory and 4–10 h per chromosome |
| Citation | see [README.md](README.md) |
