"""Command line: scvarsim prepare | simulate | check."""
import argparse
import json
import os
import sys
import time

from . import __version__


def _count_records(path):
    import gzip
    with gzip.open(path, "rt") as fh:
        return sum(1 for ln in fh if not ln.startswith("#"))


def cmd_prepare(a):
    from .prepare import prepare, InputError
    try:
        prepare(bam=a.bam, barcodes=a.barcodes, reference=a.ref, annotation=a.annotation,
                chrom=a.chrom, outdir=a.out, allelic_ratios=a.allelic_ratios,
                genetic_variants_database=a.genetic_variants_database,
                rna_editing_database=a.rna_editing_database, cosmic_coding=a.cosmic_coding,
                cosmic_noncoding=a.cosmic_noncoding, snps=a.snps, indels=a.indels,
                editing=a.editing, somatic=a.somatic, no_somatic=a.no_somatic,
                cell_labels=a.cell_labels, sample_name=a.sample_name, threads=a.threads,
                seed=a.seed)
    except InputError as err:
        sys.exit("scvarsim prepare: %s" % err)
    print("\nNext: scvarsim simulate --inputs %s --out <output folder>" % a.out)


def cmd_simulate(a):
    inputs = os.path.abspath(a.inputs)
    mpath = os.path.join(inputs, "scvarsim_inputs.json")
    if not os.path.exists(mpath):
        sys.exit("scvarsim simulate: %s not found; run `scvarsim prepare` first" % mpath)
    m = json.load(open(mpath))
    p = lambda key: os.path.join(inputs, m[key])
    pool = a.allelic_ratios or m.get("allelic_ratio_pool")
    if not pool or not os.path.exists(pool):
        sys.exit("scvarsim simulate: allele-specific expression pool not found (%s). Give "
                 "--allelic-ratios (e.g. scvarsim_resources/allelic_ratio_all_pooled.rds)."
                 % pool)
    n_som = _count_records(p("somatic_coding")) + _count_records(p("somatic_noncoding"))
    labels = p("cell_labels") if m.get("cell_labels") else None
    pops = p("editing_cell_populations") if m.get("editing_cell_populations") else None
    if pops and a.cts_fraction > 0:
        sys.exit("scvarsim simulate: your editing file already assigns sites to cell populations; "
                 "--cts-fraction (random assignment) cannot be used together with it")
    somatic = bool(m.get("simulate_somatic", True)) and n_som > 0
    if m.get("simulate_somatic", True) and n_som == 0:
        print("[scvarsim] no somatic candidate site in the inputs: simulating without "
              "somatic mutations")
    # joblib workers inherit this; the engine would otherwise log one warning per read
    os.environ["PYTHONWARNINGS"] = "ignore::FutureWarning"
    from .tools import find_tools
    from . import simulator
    from .outputs import organize
    tools = find_tools()
    out = os.path.abspath(a.out)
    work = os.path.join(out, "work")
    os.makedirs(out, exist_ok=True)
    profile = None
    if a.error_profile:
        if not os.path.exists(a.error_profile):
            sys.exit("scvarsim simulate: error profile not found: %s" % a.error_profile)
        profile = os.path.join(out, "error_profile.tsv")
        try:
            n = simulator.check_error_profile(a.error_profile, m["read_length"], profile)
        except ValueError as err:
            sys.exit("scvarsim simulate: %s" % err)
        print("[scvarsim] sequencing errors: your profile %s (%d read positions)" % (a.error_profile, n))
    t0 = time.time()
    print("[scvarsim] scVarSim %s | %s | replicate %d | read length %d | %d threads | "
          "cell-type-specific editing fraction %.2f"
          % (__version__, m["chrom"], a.replicate, m["read_length"], a.threads, a.cts_fraction))
    simulator.run(bam=p("bam"), barcodes=p("barcodes"), reference=p("reference"),
                  annotation=p("annotation"), genome_sizes=p("genome_sizes"), chrom=m["chrom"],
                  snp_vcf=p("snps"), indel_vcf=p("indels"), editing_table=p("editing"),
                  somatic_coding_vcf=p("somatic_coding"),
                  somatic_noncoding_vcf=p("somatic_noncoding"), allelic_ratio_rds=pool,
                  outdir=work, tools=tools, sample_name=m["sample_name"],
                  replicate=a.replicate, read_len=m["read_length"], n_cores=a.threads,
                  cts_fraction=a.cts_fraction, somatic=somatic, error_profile=profile,
                  cell_labels=labels, editing_populations=pops)
    print("[scvarsim] collecting results")
    summary = organize(work, out, m["sample_name"], threads=a.threads, keep_work=a.keep_work)
    with open(os.path.join(out, "summary.txt"), "w") as fh:
        for k, v in summary.items():
            fh.write("%s\t%s\n" % (k, v))
    print("\n[scvarsim] done in %.1f min. Output: %s" % ((time.time() - t0) / 60, out))
    for k, v in summary.items():
        print("  %-42s %s" % (k, v))


def cmd_check(a):
    from .tools import check
    sys.exit(0 if check() else 1)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="scvarsim", description="scVarSim %s: simulate 10x "
                                 "scRNA-seq reads with germline variants, RNA editing and "
                                 "somatic mutations, with ground truth." % __version__)
    ap.add_argument("--version", action="version", version=__version__)
    sub = ap.add_subparsers(dest="command")

    pp = sub.add_parser("prepare", help="build the variant lists from your BAM",
                        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    g = pp.add_argument_group("required")
    g.add_argument("--bam", required=True, help="10x BAM (Cell Ranger or STARsolo; CB and UB tags)")
    g.add_argument("--barcodes", required=True, help="cell barcodes (barcodes.tsv[.gz])")
    g.add_argument("--ref", required=True, help="reference genome FASTA (uncompressed)")
    g.add_argument("--annotation", required=True, help="gene annotation (GFF3 or GTF, may be .gz)")
    g.add_argument("--chrom", required=True, help="chromosome to simulate, e.g. chr19")
    g.add_argument("--out", required=True, help="output folder for the prepared inputs")
    g.add_argument("--allelic-ratios", required=True,
                   help="allelic-ratio distribution for allele-specific expression: .rds numeric "
                        "vector, or text file with one ratio (0-1) per line")
    d = pp.add_argument_group("databases (needed for the classes inferred from the BAM)")
    d.add_argument("--genetic-variants-database",
                   help="known germline variants, e.g. dbSNP: bgzip-compressed, tabix-indexed VCF")
    d.add_argument("--rna-editing-database",
                   help="known RNA editing sites, e.g. DARNED: table with columns chrom, "
                        "coordinate, strand, inchr, inrna (DARNED format)")
    d.add_argument("--cosmic-coding", help="COSMIC Cosmic_GenomeScreensMutant_Normal_*.vcf.gz")
    d.add_argument("--cosmic-noncoding", help="COSMIC Cosmic_NonCodingVariants_Normal_*.vcf.gz")
    u = pp.add_argument_group("your own lists (each replaces one class)")
    u.add_argument("--snps", help="germline SNPs (VCF or TSV)")
    u.add_argument("--indels", help="germline indels (VCF or TSV)")
    u.add_argument("--editing", help="RNA editing sites (TSV)")
    u.add_argument("--somatic", help="somatic mutation sites (VCF or TSV)")
    u.add_argument("--no-somatic", action="store_true", help="simulate no somatic mutations")
    u.add_argument("--cell-labels", help="cell population of every cell: table with columns "
                   "barcode and cell_population (replaces the automatic clustering)")
    o = pp.add_argument_group("other")
    o.add_argument("--sample-name", help="prefix for output files (default: from the BAM name)")
    o.add_argument("--threads", type=int, default=4)
    o.add_argument("--seed", type=int, default=2026, help="random seed (haplotypes, choice among PCR duplicates)")
    pp.set_defaults(func=cmd_prepare)

    ps = sub.add_parser("simulate", help="simulate reads and ground truth",
                        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ps.add_argument("--inputs", required=True, help="folder made by `scvarsim prepare`")
    ps.add_argument("--out", required=True, help="output folder")
    ps.add_argument("--replicate", type=int, default=1,
                    help="replicate number; each replicate uses its own random seeds")
    ps.add_argument("--threads", type=int, default=4)
    ps.add_argument("--cts-fraction", type=float, default=0.0,
                    help="fraction of RNA editing sites edited in only one cell population "
                         "(0 = every site edited in every cell; the 20261110 data used 0.10)")
    ps.add_argument("--error-profile",
                    help="sequencing-error profile to use instead of the one measured in the BAM: "
                         "a table written by fgbio ErrorRateByReadPosition (one row per read "
                         "position), e.g. truth/sequencing_error_rates.txt of another run")
    ps.add_argument("--allelic-ratios", help="allelic-ratio distribution to use instead of the one "
                                          "given to prepare (.rds numeric vector)")
    ps.add_argument("--keep-work", action="store_true",
                    help="keep the intermediate files in <out>/work (large)")
    ps.set_defaults(func=cmd_simulate)

    pc = sub.add_parser("check", help="check that all programs and packages are installed")
    pc.set_defaults(func=cmd_check)

    a = ap.parse_args(argv)
    if not getattr(a, "command", None):
        ap.print_help()
        sys.exit(1)
    a.func(a)


if __name__ == "__main__":
    main()
