# scVarSim

**scVarSim** simulates 10x Genomics single-cell RNA-seq reads that carry known variants, so
that variant callers can be tested against a complete ground truth:

- **germline SNPs and indels** on two haplotypes, with allele-specific expression
  (every mRNA molecule comes from one haplotype);
- **RNA editing** sites, edited at a given level in every cell (or in one cell population);
- **somatic mutations** placed on a clone tree in each cell population, so that cells of the
  same clone share mutations;
- realistic **expression, coverage, splicing and sequencing errors**, learned from your own
  BAM file.

Start with the **[tutorial](TUTORIAL.md)**: install, run the example (GM12878, part of
chromosome 19), run your own data, and use the output.

```bash
scvarsim prepare  --bam my.bam --barcodes barcodes.tsv.gz --ref genome.fa --annotation genes.gtf \
                  --chrom chr19 --resources scvarsim_resources --dbsnp dbsnp.vcf.gz \
                  --cosmic-coding ... --cosmic-noncoding ... --out inputs_chr19
scvarsim simulate --inputs inputs_chr19 --out sim_chr19 --threads 16
```

## How it works

`scvarsim prepare` finds the variants in your BAM: it calls variants with bcftools and labels
each call as a germline SNP/indel (in dbSNP; random haplotype), an RNA editing site (in
DARNED; level measured in the BAM) or a somatic-mutation site (in COSMIC). You can replace any
of these lists with your own file.

`scvarsim simulate` builds the synthetic dataset. Expression is modelled per cell population
with [scReadSim](https://github.com/JSB-UCLA/scReadSim) and
[scDesign2](https://github.com/JSB-UCLA/scDesign2), and synthetic reads are drawn from real
reads. Each gene gets an allele-specific expression ratio drawn from an empirical
distribution of allelic ratios (King et al., 2026), and each molecule (cell barcode + UMI) is
assigned to one haplotype. RNA
editing is applied read by read at each site's level. Somatic mutations follow a clone tree
per cell population (beta-splitting topology, exponential branch lengths, Dirichlet clone
sizes), with mutations placed on branches in proportion to branch length. Sequencing errors
follow the per-position error profile of the input BAM (fgbio).

The simulation model and all its settings are those used to generate the scVarSim
20261110 datasets. `scvarsim/engine.py` is the simulation engine, unchanged;
`scvarsim/simulator.py` runs the same steps with the same settings. The only default that
differs is that RNA editing is ubiquitous (the 20261110 data made 10% of editing sites
specific to one cell population; use `--cts-fraction 0.1` to do the same).

## Requirements

Linux and conda; everything else is installed by `environment.yml` (see the tutorial). The
example runs on a laptop-sized machine. A full chromosome needs a cluster node: the GM12878
chromosomes (chr1, 2, 3, 19) were simulated with 16 cores and 260-300 GB of memory, in 4-10
hours each.

## Citation

*scVarSim enables nucleotide-resolution simulation of single-cell transcriptomes*
(manuscript in preparation).

The resource files bundle data from DARNED (Kiran & Baranov, *Bioinformatics* 2010) and an
allelic-ratio distribution from King et al. (2026); the example uses GM12878 data from Osorio
et al. (2019; GEO GSM3596321, SRA SRR8551677) and dbSNP build 151. COSMIC (Tate et al., 2019)
is downloaded by the user.

## License

MIT
