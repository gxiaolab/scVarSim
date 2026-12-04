# scVarSim tutorial

scVarSim turns a real 10x single-cell RNA-seq dataset into a **simulated** dataset in which
you know every variant: germline SNPs and indels, RNA editing sites, and somatic mutations
that follow a clone tree. Use it to measure how well a variant caller, an RNA-editing
detector or a somatic-mutation caller works on single-cell data.

You give scVarSim **a BAM file of 10x Chromium 3' data and its reference genome**. It works
in three steps:

| step | command | what it does |
|---|---|---|
| 1 | `scvarsim prepare` | finds SNPs, indels, RNA editing sites and somatic-mutation sites in your BAM |
| 2 | `scvarsim simulate` | simulates new reads with these variants and writes the ground truth |
| 3 | (you) | align the reads, run your tools, compare with the truth |

scVarSim works on **one chromosome at a time**. The example below takes about 5 minutes on 4
cores; a full chromosome takes hours (chr19 of the GM12878 data: 8.5 h on 16 cores).

---

## 0. Install (once)

You need Linux and [conda](https://conda-forge.org/download/).

```bash
git clone https://github.com/gxiaolab/scVarSim.git
cd scVarSim
conda env create -f environment.yml          # 10-20 min
conda activate scvarsim
Rscript -e 'remotes::install_github("JSB-UCLA/scDesign2", ref = "f32cfe0ec4cbfb48af5781502c92cec0d7ef0552", upgrade = "never")'
pip install .
scvarsim check                               # last line should be "All good."
```

Download the scVarSim resources (allele-specific expression model and the DARNED RNA-editing
database) and the example data:

```bash
wget https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_resources.tar.gz
wget https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_example.tar.gz
tar -xzf scvarsim_resources.tar.gz
tar -xzf scvarsim_example.tar.gz
```

The example is real 10x data of the GM12878 cell line (7,238 cells), cut down to a 1-Mb piece
of chromosome 19, with the matching reference, gene annotation and dbSNP.

**COSMIC** (needed for somatic mutations; its license does not allow us to share it; free
for academic use): register at <https://cancer.sanger.ac.uk/cosmic/download/cosmic>, download the
GRCh38 files *Genome Screens Mutant VCF Normal* and *Non Coding Variants VCF Normal*, and
unpack them into a folder called `cosmic`:

```bash
mkdir cosmic
for f in Cosmic_*_VcfNormal_*_GRCh38.tar; do tar -xf "$f" -C cosmic; done
ls cosmic/*.vcf.gz      # Cosmic_GenomeScreensMutant_Normal_v104_GRCh38.vcf.gz, Cosmic_NonCodingVariants_Normal_v104_GRCh38.vcf.gz
```

(We used COSMIC v104; newer versions work the same way.)

---

## 1. Find the variants in your BAM

```bash
scvarsim prepare \
  --bam        scvarsim_example/GM12878_chr19_example.bam \
  --barcodes   scvarsim_example/barcodes.tsv.gz \
  --ref        scvarsim_example/chr19.fa \
  --annotation scvarsim_example/gencode.v42.basic.chr19_example.gff3.gz \
  --chrom      chr19 \
  --resources  scvarsim_resources \
  --dbsnp      scvarsim_example/dbsnp_b151_common_chr19_example.vcf.gz \
  --cosmic-coding    cosmic/Cosmic_GenomeScreensMutant_Normal_v104_GRCh38.vcf.gz \
  --cosmic-noncoding cosmic/Cosmic_NonCodingVariants_Normal_v104_GRCh38.vcf.gz \
  --out example_inputs --threads 4
```

What it does:

1. **Cleans the BAM**: keeps reads with a cell barcode and UMI, removes PCR duplicates in
   each cell (`umi_tools dedup`), and drops reads the simulator cannot copy (soft-clipped and
   spliced, or with an intron longer than 10 kb).
2. **Calls variants** with `bcftools mpileup | bcftools call` on all cells pooled
   (mapping quality ≥ 20, base quality ≥ 20, variant QUAL ≥ 20).
3. **Labels every call**, in this order (a call gets the first label that fits):

   | if the call is in ... | it becomes ... | details |
   |---|---|---|
   | dbSNP | germline SNP or indel | homozygous calls go on both haplotypes; heterozygous calls go on a **random** haplotype |
   | DARNED | RNA editing site | edited in **every cell**; editing level = edited reads ÷ all reads at the site in your BAM (both strands); the site needs ≥ 3 reads from its own RNA strand, the only reads that get edited |
   | COSMIC | somatic mutation site | coding or noncoding, by COSMIC file |

At the end it prints a summary:

```
  variant list                        sites   source
  germline SNPs                         187   bcftools calls in dbSNP (...), random haplotype
  germline indels                         4   bcftools calls in dbSNP (...), random haplotype
  RNA editing sites                      13   bcftools calls in DARNED (...), level measured in the BAM
  somatic candidates (coding)             2   bcftools calls in COSMIC (...)
  somatic candidates (noncoding)          1
```

GM12878 is a normal cell line, so only a few of its variants are in COSMIC. To simulate
more somatic mutations, give your own list (below).

**Your own data.** Use your Cell Ranger or STARsolo output and the reference it was aligned to:

| option | Cell Ranger | STARsolo |
|---|---|---|
| `--bam` | `outs/possorted_genome_bam.bam` | `Aligned.sortedByCoord.out.bam` (run STARsolo with `--outSAMattributes CB UB`) |
| `--barcodes` | `outs/filtered_feature_bc_matrix/barcodes.tsv.gz` | `Solo.out/Gene/filtered/barcodes.tsv` |
| `--ref` | `refdata-*/fasta/genome.fa` | the FASTA used to build the index |
| `--annotation` | `refdata-*/genes/genes.gtf(.gz)` | the GTF/GFF3 used to build the index |

For `--dbsnp`, download dbSNP from NCBI (both files):
`https://ftp.ncbi.nih.gov/snp/organisms/human_9606_b151_GRCh38p7/VCF/00-common_all.vcf.gz` and `.../00-common_all.vcf.gz.tbi`.
Chromosome names must look like `chr1, chr2, ...` (GENCODE, UCSC and 10x references do).
Run `prepare` and `simulate` once per chromosome.

### Use your own variant lists (optional)

Each option below replaces one class; the classes you do not give are still found in the BAM.
The example folder has a template of each kind. With all four, no database is needed:

```bash
scvarsim prepare \
  --bam        scvarsim_example/GM12878_chr19_example.bam \
  --barcodes   scvarsim_example/barcodes.tsv.gz \
  --ref        scvarsim_example/chr19.fa \
  --annotation scvarsim_example/gencode.v42.basic.chr19_example.gff3.gz \
  --chrom      chr19 \
  --resources  scvarsim_resources \
  --snps    scvarsim_example/my_snps.tsv \
  --indels  scvarsim_example/my_indels.vcf \
  --editing scvarsim_example/my_editing.tsv \
  --somatic scvarsim_example/my_somatic.tsv \
  --out my_inputs --threads 4
```

The tables are tab-separated with a header line and may be gzipped; positions are 1-based
and only rows on `--chrom` are used. Column names are not case-sensitive.

**`--snps`, `--indels`** (`my_snps.tsv`, `my_indels.vcf`): a table or a VCF.

```
chrom   pos       ref   alt   genotype
chr19   45005766  C     A     1|1
chr19   45007882  C     A     1|0
chr19   45010293  C     T     0|1
chr19   45013373  T     A     0/1
chr19   45011443  T     G
```

`genotype` (optional) says which haplotype carries ALT: `1|0` = haplotype 0, `0|1` =
haplotype 1, `1|1` = both (homozygous); `0/1` or empty = one haplotype, chosen at random. In a
VCF the `GT` of the first sample is read the same way. You can give one file with SNPs and
indels to both options: `--snps` takes the single-base changes, `--indels` the insertions
and deletions.

**`--editing`** (`my_editing.tsv`): a table.

```
chrom   pos       strand   level
chr19   45680406  +        0.30
chr19   45694258  +
chr19   45636729  -        0.10
```

`strand` is the strand of the edited RNA; the site is then A-to-I editing (`A>G` on `+`,
`T>C` on `-`, in genome coordinates). For another kind of editing add `ref` and `alt` columns
(genome strand), e.g. `C`, `T` and strand `+` for C-to-U. `level` (optional, 0.01–0.99) is
the fraction of reads that are edited; if empty, scVarSim measures it in your BAM (edited
reads ÷ all reads at the site).

**`--somatic`** (`my_somatic.tsv`): a table or a VCF.

```
chrom   pos       ref   alt   class
chr19   45001658  C     T     coding
chr19   45067567  C     T     coding
chr19   45163192  T     C
chr19   45001686  G     A     noncoding
chr19   45063610  C     T
chr19   45120212  T     C
```

Single-base substitutions only. `class` (optional) is `coding` or `noncoding`; if empty, sites
inside a coding exon of your annotation are `coding`. Per chromosome scVarSim places up to 200
coding and 200 noncoding mutations, picked at random from your list among the sites that
simulated reads cover.

Positions used by a higher class are removed from lower classes (SNP/indel > RNA editing >
somatic). Use `--no-somatic` to simulate no somatic mutations.

---

## 2. Simulate

```bash
scvarsim simulate --inputs example_inputs --out example_output --threads 4
```

It ends with a summary (reads are drawn at random, so your numbers will differ a little):

```
[scvarsim] done in 2.6 min. Output: example_output
  cells                                      7238
  read pairs                                 323098
  germline SNPs (with >=1 ALT read)          185
  germline indels (with >=1 ALT read)        4
  RNA editing sites (with >=1 edited read)   11
  somatic mutations                          2
```

scVarSim learns from your BAM and simulates a new dataset with the same number of cells:

- **expression**: cells are grouped into populations and gene counts are drawn from a model
  fitted to each population (scReadSim + scDesign2); reads are copied from real reads, so
  coverage and splicing look real;
- **haplotypes**: every gene gets an allele-specific expression ratio, and every mRNA
  molecule (cell + UMI) comes from one haplotype; reads carry the SNPs and indels of their
  haplotype;
- **RNA editing**: each read from the site's RNA strand is edited with probability = the
  site's level (10x reads keep the RNA strand; reads from the other strand are never edited);
- **somatic mutations**: each cell population gets its own clone tree; mutations are placed on
  the branches (more on longer branches) and carried by every cell below that branch;
- **sequencing errors**: added at the per-position error rates measured in your BAM
  (fgbio `ErrorRateByReadPosition`).

All model settings are exactly the ones used to make the scVarSim 20261110 data. Two options:

- `--replicate 2` (3, ...): an independent replicate (new random seeds).
- `--cts-fraction 0.1`: make 10% of editing sites edited in only one cell population, as in the
  20261110 data. By default (`0`) every site is edited in every cell.

---

## 3. Use the output

```
example_output/
├── reads/
│   ├── GM12878_chr19_example_S1_L001_R1_001.fastq.gz   cell barcode (16 bp) + UMI (10 bp)
│   └── GM12878_chr19_example_S1_L001_R2_001.fastq.gz   cDNA read
├── cells.tsv                       cell barcode -> cell population
└── truth/
    ├── germline_snps.tsv           chrom pos ref alt haplotype ref_reads alt_reads
    ├── germline_indels.tsv         chrom pos ref alt haplotype alt_reads reads_covering
    ├── germline_variants.vcf.gz    the SNPs and indels carried by at least one read, as a VCF
    ├── rna_editing_sites.tsv       chrom pos ref alt strand level edited_reads unedited_reads cell_population
    ├── somatic_mutations.tsv       one row per mutation: clone, cell population, carrier cells, alt reads
    ├── somatic_mutations.vcf
    ├── somatic_carrier_cells.tsv   one row per (mutation, cell carrying it); has_alt_reads = 1 if that cell has an alt read
    ├── clone_tree.tsv, cell_clones.tsv          the clone trees and the clone of every cell
    ├── allelic_ratios.tsv, read_haplotypes.tsv.gz   allele-specific expression truth
    ├── editing_by_cell_edited.csv.gz, editing_by_cell_unedited.csv.gz   per-cell read counts
    └── sequencing_error_rates.txt
```

A site can only be found if the simulated reads show it, so filter the truth by read support,
e.g. `alt_reads > 0` or `edited_reads > 0` (these numbers already include sequencing errors).

**Align the reads** like 10x data with STARsolo (`index/` = your STAR index). The simulated
cell barcodes are random, so give STARsolo the list of simulated barcodes as the whitelist:

```bash
tail -n +2 example_output/cells.tsv | cut -f1 > sim_barcodes.txt
STAR --runThreadN 4 --genomeDir index/ \
     --readFilesIn example_output/reads/*_R2_001.fastq.gz example_output/reads/*_R1_001.fastq.gz \
     --readFilesCommand zcat --soloType CB_UMI_Simple --soloCBwhitelist sim_barcodes.txt \
     --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 10 \
     --outSAMattributes NH HI nM AS CR UR CB UB --outSAMtype BAM SortedByCoordinate
```

**Score your caller.** SNPs and indels, with your calls in a bgzipped and indexed VCF:

```bash
bcftools isec -c none -p isec my_calls.vcf.gz example_output/truth/germline_variants.vcf.gz
# isec/0000.vcf = false positives, isec/0001.vcf = missed, isec/0002.vcf = found
```

RNA editing sites (or somatic mutations: use `somatic_mutations.tsv`), in Python:

```python
import pandas as pd
truth = pd.read_csv("example_output/truth/rna_editing_sites.tsv", sep="\t")
truth = truth[truth.edited_reads > 0]
calls = pd.read_csv("my_editing_calls.tsv", sep="\t")          # needs columns chrom, pos
t, c = set(zip(truth.chrom, truth.pos)), set(zip(calls.chrom, calls.pos))
tp = len(t & c)
print("precision %.3f  recall %.3f" % (tp / len(c), tp / len(t)))
```

For single-cell somatic calls, compare your (mutation, cell) pairs with
`somatic_carrier_cells.tsv`; cell populations are in `cells.tsv`, and the clone structure in
`clone_tree.tsv` / `cell_clones.tsv`. For phasing tools, the true haplotype of each SNP/indel
is in the `haplotype` column (`0`, `1` or `both`).

---

## Questions

- **It stops with "cannot find ...".** Run `conda activate scvarsim`, then `scvarsim check`.
- **"WARNING: ... quota(s) could not be filled".** Normal when there are fewer somatic sites
  than the 200 + 200 the simulator tries to place; every available site is used.
- **Where are the intermediate files?** Deleted at the end; add `--keep-work` to keep them in
  `example_output/work/` (large: ~100 GB for a full chromosome).
- **Several chromosomes?** Run steps 1-2 once per chromosome, e.g. as separate cluster jobs.
  A large chromosome needs 16 cores, up to ~300 GB of memory and 4-10 hours.
- **How do I cite scVarSim?** See README.md.
