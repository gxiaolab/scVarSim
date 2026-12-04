# scVarSim

scVarSim is a reference data-driven framework for simulating single-cell RNA sequencing
(scRNA-seq) reads with ground truth for germline variants (SNPs and indels), somatic
mutations and RNA editing events at single-cell and pseudobulk resolution. Using aligned
10x Genomics Chromium 3′ reads as reference, scVarSim jointly models:

- **gene expression, genomic read coverage and transcript splicing**, preserving the
  characteristics of the input data;
- **haplotypes and allele-specific expression**, with a single allelic origin for all reads
  of a molecule (cell barcode and UMI);
- **RNA editing**, ubiquitous or cell-population-specific, at site-specific editing levels;
- **somatic clonal structure**, with an independent clonal phylogeny for each cell
  population;
- **sequencing errors**, according to position-specific substitution profiles estimated
  from the input reads.

The **[tutorial](TUTORIAL.md)** describes installation, the example dataset (GM12878,
chromosome 19), the simulation of user data and the use of the ground-truth annotations.

```bash
scvarsim prepare  --bam my.bam --barcodes barcodes.tsv.gz --ref genome.fa --annotation genes.gtf \
                  --chrom chr19 --allelic-ratios allelic_ratio_all_pooled.rds \
                  --genetic-variants-database dbsnp.vcf.gz \
                  --rna-editing-database DARNED_hg38.txt.gz \
                  --cosmic-coding ... --cosmic-noncoding ... --out inputs_chr19
scvarsim simulate --inputs inputs_chr19 --out sim_chr19 --threads 16
```

## Method

`scvarsim prepare` filters the input reads and infers the ground-truth events. Germline and
somatic candidates are called with bcftools and matched to a genetic-variant database such as
dbSNP (germline SNPs and indels; homozygous if the allele frequency exceeds 0.9, otherwise
assigned to a random haplotype) or to COSMIC (somatic mutations). RNA editing sites are
positions of an RNA editing database such as DARNED that are supported by at least three
reference-allele and three edited-allele reads (samtools mpileup), with editing levels
estimated from the input reads. Each event class, as well as the cell-population labels and
the sequencing-error profile, can alternatively be specified by the user.

`scvarsim simulate` generates the synthetic reads. Gene-by-cell and intergene-by-cell UMI
count matrices are simulated with [scDesign2](https://github.com/JSB-UCLA/scDesign2) models
fitted to each cell population, and reads are generated with
[scReadSim](https://github.com/JSB-UCLA/scReadSim) while preserving the splicing structure of
real reads. Allelic expression ratios are sampled from an empirical distribution (King et
al., 2026). Somatic mutations follow per-population clonal phylogenies (Aldous
beta-splitting topology, exponential branch lengths, Dirichlet clone proportions) and are
allocated to branches in proportion to branch length.

All model parameters correspond to those used to generate the scVarSim 20261110 datasets.
`scvarsim/engine.py` is the unmodified simulation engine, and `scvarsim/simulator.py`
performs the same sequence of steps with the same parameters. RNA editing is modeled as
ubiquitous by default; the 20261110 datasets designated 10% of editing sites as
cell-population-specific (`--cts-fraction 0.1`).

## Requirements

Linux and conda; all dependencies are installed from `environment.yml` (see the tutorial).
The example dataset can be simulated on a workstation. Complete chromosomes require a
compute node: the GM12878 simulations of chromosomes 1, 2, 3 and 19 used 16 CPU cores,
260–300 GB of memory and 4–10 h per chromosome.

## Citation

*scVarSim enables nucleotide-resolution simulation of single-cell transcriptomes*
(manuscript in preparation).

The resource files include data from DARNED (Kiran and Baranov, *Bioinformatics* 2010) and an
allelic-ratio distribution from King et al. (2026). The example dataset uses GM12878 data
from Osorio et al. (2019; GEO GSM3596321, SRA SRR8551677) and dbSNP build 151. COSMIC (Tate
et al., 2019) is obtained by the user.

## License

MIT
