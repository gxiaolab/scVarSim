## scVarSim

------------------------------------------------------------------------

**scVarSim** is a reference data-driven framework for simulating single-cell RNA sequencing
(scRNA-seq) reads with ground truth for germline variants (single-nucleotide polymorphisms,
SNPs, and small insertions and deletions, indels), somatic mutations and RNA editing events
at single-cell and pseudobulk resolution. Using aligned reads from a 10x Genomics Chromium 3′
dataset as reference, scVarSim jointly models gene expression, genomic read coverage,
transcript splicing, allele-specific expression, somatic clonal structure and
sequencing-error profiles. The synthetic data enable systematic benchmarking of variant
calling, RNA editing detection and somatic mutation detection methods. The following figure
summarizes the workflow of scVarSim:

<img src="docs/figures/scVarSim_workflow.png" width="800"/>

To find out more details about **scVarSim**, see our manuscript *scVarSim enables
nucleotide-resolution simulation of single-cell transcriptomes* (in preparation).

scVarSim runs on Linux and simulates one chromosome at a time. The example dataset is
simulated in approximately 5 min on four CPU cores; complete chromosomes require a compute
node (the GM12878 simulations of chromosomes 1, 2, 3 and 19 required 16 CPU cores,
260–300 GB of memory and 4–10 h per chromosome).

# Table of contents

1. [Installation](#installation)
2. [Quick Start](#quick-start)
3. [Tutorials](#tutorials)
4. [Contact](#contact)
5. [Related Manuscripts](#related-manuscripts)

## Installation

To install scVarSim, clone the repository and create the conda environment, which specifies
the software versions used to generate the scVarSim 20261110 datasets:

```bash
git clone https://github.com/gxiaolab/scVarSim.git
cd scVarSim
conda env create -f environment.yml          # 10-20 min
conda activate scvarsim
Rscript -e 'remotes::install_github("JSB-UCLA/scDesign2", ref = "f32cfe0ec4cbfb48af5781502c92cec0d7ef0552", upgrade = "never")'
pip install .
scvarsim check                               # the last line should read "All good."
```

## Quick Start

The following commands simulate the example dataset: 10x Genomics Chromium 3′ v2 scRNA-seq
reads of the human lymphoblastoid cell line GM12878 (Osorio et al., 2019; 7,238 cells),
restricted to a 1-Mb region of chromosome 19. First, download the resource files and the
example dataset:

```bash
wget https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_resources.tar.gz
wget https://github.com/gxiaolab/scVarSim/releases/download/v2.0.0/scvarsim_example.tar.gz
tar -xzf scvarsim_resources.tar.gz
tar -xzf scvarsim_example.tar.gz
```

Somatic mutation candidates are drawn from a database of known somatic mutations; the
example uses the COSMIC catalog (Tate et al., 2019), which cannot be redistributed. After
registration (free for academic use), download the GRCh38 files [Genome Screens Mutant VCF (normalized)](https://cancer.sanger.ac.uk/cosmic/download/cosmic/v104/genomescreensmutantvcfnormal)
and [Non Coding Variants VCF (normalized)](https://cancer.sanger.ac.uk/cosmic/download/cosmic/v104/noncodingvariantsvcfnormal)
and extract them into a directory named `cosmic`:

```bash
mkdir cosmic
for f in Cosmic_*_VcfNormal_*_GRCh38.tar; do tar -xf "$f" -C cosmic; done
ls cosmic/*.vcf.gz      # Cosmic_GenomeScreensMutant_Normal_v104_GRCh38.vcf.gz, Cosmic_NonCodingVariants_Normal_v104_GRCh38.vcf.gz
```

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
  --somatic-database          cosmic/Cosmic_GenomeScreensMutant_Normal_v104_GRCh38.vcf.gz \
                              cosmic/Cosmic_NonCodingVariants_Normal_v104_GRCh38.vcf.gz \
  --out                       example_inputs \
  --threads                   4
```

Synthetic reads and ground-truth annotations are then generated with `scvarsim simulate`:

```bash
scvarsim simulate --inputs example_inputs --out example_output --threads 4
```

Any VCF file of known somatic mutations can be given to `--somatic-database`; without one,
the option is replaced by `--no-somatic`. The output directory contains the synthetic FASTQ
files (`reads/`), the synthetic UMI count matrices (`expression/`) and the ground-truth
annotations (`truth/`), which are described in
the [tutorial](tutorials/simulation.md#stage-3-output-and-benchmarking).

## Tutorials

The tutorials demonstrate the applications of **scVarSim**:

- [Simulation of scRNA-seq reads with ground truth](tutorials/simulation.md): inference of
  ground-truth events from a BAM file, user-specified ground-truth events, simulation
  parameters, output files and benchmarking.
- [Cell populations and cell-population-specific RNA editing](tutorials/cell_populations.md):
  user-defined cell populations and RNA editing restricted to one cell population.

## Contact

Any questions or suggestions on **scVarSim** are welcome. Please report them on
[issues](https://github.com/gxiaolab/scVarSim/issues).

## Related Manuscripts

- **scVarSim**: *scVarSim enables nucleotide-resolution simulation of single-cell
  transcriptomes* (in preparation).
- Read simulation, **scReadSim**: Yan, G., Song, D. & Li, J. J. scReadSim: a single-cell
  RNA-seq and ATAC-seq read simulator. *Nature Communications* **14**, 7482 (2023).
- Count simulation, **scDesign2**: Sun, T., Song, D., Li, W. V. & Li, J. J. scDesign2: a
  transparent simulator that generates high-fidelity single-cell gene expression count data
  with gene correlations captured. *Genome Biology* **22**, 163 (2021).
- Resource files: DARNED (Kiran, A. & Baranov, P. V., *Bioinformatics*, 2010) and the
  allelic-ratio distribution of King et al. (2026). The example dataset uses GM12878 data
  from Osorio et al. (2019; GEO GSM3596321) and dbSNP build 151; COSMIC (Tate et al., 2019) is
  obtained by the user.
