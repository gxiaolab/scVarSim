# scVarSim tutorial

scVarSim learns from a real 10x Genomics single-cell RNA-seq (scRNA-seq) dataset and
produces a simulated dataset of the same kind in which every nucleotide-level event is
known: germline SNPs and indels, RNA editing sites and somatic mutations. Because the ground
truth is complete, the simulated data can be used to measure how accurately variant callers,
RNA-editing detectors and somatic-mutation callers perform on single-cell data.

You provide a **BAM file from 10x Chromium 3′ data** together with the **reference genome**
it was aligned to. scVarSim then runs in three steps:

| step | command | result |
|---|---|---|
| 1 | `scvarsim prepare` | lists of SNPs, indels, RNA editing sites and somatic mutation sites for the simulation |
| 2 | `scvarsim simulate` | simulated reads (FASTQ) and their ground truth |
| 3 | your own tools | align the reads, run your caller and compare its output with the ground truth |

scVarSim simulates one chromosome at a time. The example below runs in about 5 minutes on
4 CPU cores; a full chromosome takes several hours on a compute node.

---

## 0. Installation

You need Linux and [conda](https://conda-forge.org/download/). Install scVarSim once:

```bash
git clone https://github.com/gxiaolab/scVarSim.git
cd scVarSim
conda env create -f environment.yml          # 10-20 min
conda activate scvarsim
Rscript -e 'remotes::install_github("JSB-UCLA/scDesign2", ref = "f32cfe0ec4cbfb48af5781502c92cec0d7ef0552", upgrade = "never")'
pip install .
scvarsim check                               # the last line should read "All good."
```

Then download the scVarSim resource files (the allele-specific expression model and the
DARNED RNA editing database, lifted over to GRCh38) and the example data:

```bash
wget https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_resources.tar.gz
wget https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_example.tar.gz
tar -xzf scvarsim_resources.tar.gz
tar -xzf scvarsim_example.tar.gz
```

The example data are 10x Chromium 3′ v2 reads from the GM12878 cell line (7,238 cells),
restricted to a 1-Mb region of chromosome 19, together with the matching reference sequence,
gene annotation and dbSNP subset.

**COSMIC.** Somatic mutation sites are taken from COSMIC, which we cannot redistribute.
Register at COSMIC (free for academic use), download the two GRCh38 files below and unpack
them into a folder called `cosmic`:

- Genome Screens Mutant VCF (normalized): <https://cancer.sanger.ac.uk/cosmic/download/cosmic/v104/genomescreensmutantvcfnormal>
- Non Coding Variants VCF (normalized): <https://cancer.sanger.ac.uk/cosmic/download/cosmic/v104/noncodingvariantsvcfnormal>

```bash
mkdir cosmic
for f in Cosmic_*_VcfNormal_*_GRCh38.tar; do tar -xf "$f" -C cosmic; done
ls cosmic/*.vcf.gz      # Cosmic_GenomeScreensMutant_Normal_v104_GRCh38.vcf.gz, Cosmic_NonCodingVariants_Normal_v104_GRCh38.vcf.gz
```

We used COSMIC v104; later releases can be used in the same way.

---

## 1. Find the variants in the BAM file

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

This command does three things.

1. **It cleans the BAM file.** Reads without a cell barcode or UMI are removed, PCR
   duplicates are removed within each cell (`umi_tools dedup`), and two kinds of reads that
   cannot be copied faithfully are discarded: reads that are both soft-clipped and spliced,
   and reads with an intron longer than 10 kb.
2. **It finds candidate variants**, pooling all cells. Candidate SNPs, indels and somatic
   mutations are called with `bcftools mpileup` and `bcftools call` (mapping quality ≥ 20,
   base quality ≥ 20, variant quality ≥ 20). Candidate RNA editing sites are the DARNED
   positions at which `samtools mpileup` (mapping and base quality ≥ 20) finds at least 3
   reads with the reference base and at least 3 reads with the edited base.
3. **It assigns each candidate to one class**:

   | class | candidates | kept if | how it is simulated |
   |---|---|---|---|
   | germline SNP or indel | bcftools calls | listed in dbSNP | allele frequency (ALT reads ÷ all reads) > 0.9: on both haplotypes (homozygous); otherwise on one haplotype chosen at random |
   | RNA editing site | DARNED positions with ≥ 3 reference and ≥ 3 edited reads | ≥ 3 reads come from the site's own RNA strand, the only reads that can be edited | edited in every cell; editing level = edited reads ÷ all reads at the site |
   | somatic mutation site | bcftools calls | listed in COSMIC | classed as coding or noncoding according to the COSMIC file |

   The classes do not overlap, and they take priority in the order of the table, as in the
   scVarSim 20261110 datasets: a position used by a germline variant is not used for RNA
   editing or somatic mutations, and a position used by an RNA editing site is not used for
   somatic mutations.

When it finishes, `prepare` prints a summary:

```
  variant list                        sites   source
  germline SNPs                         187   bcftools calls in dbSNP (...)
  germline indels                         4   bcftools calls in dbSNP (...)
  RNA editing sites                     127   DARNED sites with >= 3 reference and >= 3 edited reads (...)
  somatic candidates (coding)             2   bcftools calls in COSMIC (...)
  somatic candidates (noncoding)          1
```

Editing sites whose level falls outside 0.01-0.99 are reported in a note and skipped by the
simulator, as for the 20261110 data.

GM12878 is a normal cell line, so few of its variants are listed in COSMIC. To simulate more
somatic mutations, supply your own list (see below).

**Using your own data.** Use the output of Cell Ranger or STARsolo and the reference it was
aligned to:

| option | Cell Ranger | STARsolo |
|---|---|---|
| `--bam` | `outs/possorted_genome_bam.bam` | `Aligned.sortedByCoord.out.bam` (run with `--outSAMattributes CB UB`) |
| `--barcodes` | `outs/filtered_feature_bc_matrix/barcodes.tsv.gz` | `Solo.out/Gene/filtered/barcodes.tsv` |
| `--ref` | `refdata-*/fasta/genome.fa` | the FASTA file used to build the index |
| `--annotation` | `refdata-*/genes/genes.gtf(.gz)` | the GTF or GFF3 file used to build the index |

For `--dbsnp`, download dbSNP build 151 from NCBI (both files):
`https://ftp.ncbi.nih.gov/snp/organisms/human_9606_b151_GRCh38p7/VCF/00-common_all.vcf.gz`
and the matching `.tbi` index. Chromosome names must have the form `chr1`, `chr2`, ... (as in
GENCODE, UCSC and 10x Genomics references). Run `prepare` and `simulate` once for each
chromosome.

### Supplying your own variant lists (optional)

Each of the four options below replaces one class of variants; the classes you do not supply
are still derived from the BAM file. The example folder contains a template for each option.
When all four are supplied, no database is needed:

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

Tables are tab-separated text files with a header line and may be gzip-compressed. Positions
are 1-based, column names are not case-sensitive, and only rows on `--chrom` are used.

**`--snps` and `--indels`** (templates `my_snps.tsv` and `my_indels.vcf`): a table or a VCF file.

```
chrom   pos       ref   alt   genotype
chr19   45005766  C     A     1|1
chr19   45007882  C     A     1|0
chr19   45010293  C     T     0|1
chr19   45013373  T     A     0/1
chr19   45011443  T     G
```

The optional `genotype` column states which haplotype carries the alternative allele: `1|0`
for haplotype 0, `0|1` for haplotype 1 and `1|1` for both (homozygous). An unphased genotype
(`0/1`) or an empty field places the variant on one haplotype chosen at random. In a VCF file,
the `GT` field of the first sample is read in the same way. The same file can be given to both
options: `--snps` uses its single-base substitutions and `--indels` its insertions and
deletions.

**`--editing`** (template `my_editing.tsv`): a table.

```
chrom   pos       strand   level
chr19   45680406  +        0.30
chr19   45694258  +
chr19   45636729  -        0.10
```

`strand` is the strand of the edited RNA. By default the site is treated as A-to-I editing,
which appears in genome coordinates as `A>G` on the `+` strand and `T>C` on the `-` strand.
For other types of editing, add `ref` and `alt` columns giving the genome-strand bases (for
example `C`, `T` and strand `+` for C-to-U editing). The optional `level` (0.01-0.99) is the
fraction of reads that are edited; if it is left empty, scVarSim measures it in the BAM file
as edited reads divided by all reads at the site.

**`--somatic`** (template `my_somatic.tsv`): a table or a VCF file.

```
chrom   pos       ref   alt   class
chr19   45001658  C     T     coding
chr19   45067567  C     T     coding
chr19   45163192  T     C
chr19   45001686  G     A     noncoding
chr19   45063610  C     T
chr19   45120212  T     C
```

Only single-base substitutions are accepted. The optional `class` is `coding` or
`noncoding`; when it is empty, sites inside a protein-coding exon of the annotation are
classed as coding. For each chromosome, scVarSim places up to 200 coding and 200 noncoding
mutations, chosen at random from the listed sites that are covered by simulated reads.

The variant classes do not overlap: a position used by a germline SNP or indel is removed
from the RNA editing and somatic lists, and a position used by an RNA editing site is removed
from the somatic list. Add `--no-somatic` to simulate no somatic mutations.

---

## 2. Simulate

```bash
scvarsim simulate --inputs example_inputs --out example_output --threads 4
```

When the simulation finishes, a summary is printed. The numbers vary slightly between runs
because reads are drawn at random:

```
[scvarsim] done in 3.1 min. Output: example_output
  cells                                      7238
  read pairs                                 323925
  germline SNPs (with >=1 ALT read)          185
  germline indels (with >=1 ALT read)        4
  RNA editing sites (with >=1 edited read)   123
  somatic mutations                          2
```

The simulated dataset has the same number of cells as the input and is generated as follows:

- **Gene expression.** Cells are grouped into cell populations, and gene-by-cell and
  intergene-by-cell UMI counts are drawn from models fitted to each population (scDesign2).
  Reads are copied from real reads (scReadSim) with their splicing patterns, so coverage and
  splicing resemble the input data.
- **Haplotypes and allele-specific expression.** Each gene receives an allelic ratio drawn
  from an empirical distribution, and every mRNA molecule (one cell barcode and UMI) comes
  from a single haplotype. Reads carry the SNPs and indels of their haplotype.
- **RNA editing.** Each read from the RNA strand of an editing site is edited with a
  probability equal to the site's editing level. 10x reads preserve the RNA strand; reads
  from the opposite strand are never edited.
- **Somatic mutations.** Each cell population receives its own clone tree. Mutations are
  assigned to branches in proportion to branch length and are carried by every cell that
  descends from that branch.
- **Sequencing errors.** Errors are added at the position-specific substitution rates
  measured in the input BAM file (fgbio `ErrorRateByReadPosition`).

All model settings are those used to generate the scVarSim 20261110 datasets. Three options
are available:

- `--replicate 2` (3, ...) simulates an independent replicate with new random seeds.
- `--cts-fraction 0.1` makes 10% of the RNA editing sites cell-population-specific, as in the
  20261110 datasets: each such site is edited in one randomly chosen cell population only.
  By default (`0`), all editing sites are ubiquitous, that is, edited in every cell.
- `--error-profile FILE` uses your own sequencing-error profile instead of the one measured in
  the BAM file. The file is the table written by `fgbio ErrorRateByReadPosition`: one row per
  read position, with the columns `position`, `error_rate` and the twelve substitution rates
  `a_to_c_error_rate` ... `t_to_g_error_rate`. The profile of any scVarSim run
  (`truth/sequencing_error_rates.txt`) can be reused in this way.

---

## 3. Using the output

```
example_output/
├── reads/
│   ├── GM12878_chr19_example_S1_L001_R1_001.fastq.gz   cell barcode (16 bp) + UMI (10 bp)
│   └── GM12878_chr19_example_S1_L001_R2_001.fastq.gz   cDNA read
├── cells.tsv                       cell barcode and cell population of every simulated cell
├── expression/
│   ├── gene_counts.tsv.gz          simulated UMI counts, gene × cell
│   └── intergene_counts.tsv.gz     simulated UMI counts, intergenic region × cell
└── truth/
    ├── germline_snps.tsv           chrom pos ref alt haplotype ref_reads alt_reads
    ├── germline_indels.tsv         chrom pos ref alt haplotype alt_reads reads_covering
    ├── germline_variants.vcf.gz    the SNPs and indels carried by at least one read
    ├── rna_editing_sites.tsv       chrom pos ref alt strand level edited_reads unedited_reads cell_population
    ├── somatic_mutations.tsv       one row per mutation: clone, cell population, carrier cells, ALT reads
    ├── somatic_mutations.vcf
    ├── somatic_carrier_cells.tsv   one row per (mutation, carrier cell); has_alt_reads = 1 if the cell has an ALT read
    ├── clone_tree.tsv, cell_clones.tsv          clone trees and the clone of every cell
    ├── cell_allele_counts.tsv.gz   per cell and site: ALT reads, total reads and ALT fraction
    ├── allelic_ratios.tsv, read_haplotypes.tsv.gz   allele-specific expression: ratio per gene, haplotype per read
    └── sequencing_error_rates.txt
```

Read counts in the truth tables refer to the final reads, including sequencing errors. An
event can be detected only if the reads show it, so restrict the truth to sites with read
support, for example `alt_reads > 0` or `edited_reads > 0`.

`cell_allele_counts.tsv.gz` gives the single-cell ground truth: for every SNP, indel, RNA
editing site and somatic mutation, and every cell with at least one covering read, the
number of reads carrying the alternative (or edited) base, the number of covering reads and
their ratio (the allelic ratio, or the editing level in that cell).

**Aligning the reads.** Align the reads as 10x data with STARsolo (`index/` is a STAR index
of your reference genome). The simulated cell barcodes are random sequences, so give STARsolo
the list of simulated barcodes as its whitelist:

```bash
tail -n +2 example_output/cells.tsv | cut -f1 > sim_barcodes.txt
STAR --runThreadN 4 --genomeDir index/ \
     --readFilesIn example_output/reads/*_R2_001.fastq.gz example_output/reads/*_R1_001.fastq.gz \
     --readFilesCommand zcat --soloType CB_UMI_Simple --soloCBwhitelist sim_barcodes.txt \
     --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 10 \
     --outSAMattributes NH HI nM AS CR UR CB UB --outSAMtype BAM SortedByCoordinate
```

**Scoring a caller.** For SNPs and indels, compare your calls (a bgzip-compressed, indexed
VCF file) with the truth:

```bash
bcftools isec -c none -p isec my_calls.vcf.gz example_output/truth/germline_variants.vcf.gz
# isec/0000.vcf: false positives;  isec/0001.vcf: missed variants;  isec/0002.vcf: true positives
```

For RNA editing sites (or somatic mutations, using `somatic_mutations.tsv`), in Python:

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
`somatic_carrier_cells.tsv`. Cell populations are listed in `cells.tsv` and the clone
structure in `clone_tree.tsv` and `cell_clones.tsv`. For phasing tools, the true haplotype of
each SNP and indel is given in the `haplotype` column (`0`, `1` or `both`).

---

## Troubleshooting

- **"cannot find ..."**: activate the environment (`conda activate scvarsim`) and run
  `scvarsim check`.
- **"WARNING: ... quota(s) could not be filled"**: expected when fewer somatic sites are
  available than the 200 coding and 200 noncoding mutations that scVarSim places per
  chromosome; all available sites are used.
- **Intermediate files**: they are deleted when the run finishes. Add `--keep-work` to keep
  them in `example_output/work/` (about 100 GB for a full chromosome).
- **Several chromosomes**: run steps 1 and 2 once per chromosome, for example as separate
  cluster jobs. A large chromosome needs 16 cores, up to about 300 GB of memory and 4-10 hours.
- **Citation**: see README.md.
