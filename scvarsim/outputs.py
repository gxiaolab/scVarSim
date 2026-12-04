"""Collect the simulator's results into a tidy output folder."""
import os
import shutil
import subprocess

import pandas as pd

README = """scVarSim output
===============
reads/   {name}_S1_L001_R1_001.fastq.gz   cell barcode (16 bp) + UMI (10 bp)
         {name}_S1_L001_R2_001.fastq.gz   cDNA read
cells.tsv                       simulated cell barcode and its cell population

truth/   germline_snps.tsv          SNPs: haplotype, reads with REF / ALT base
         germline_indels.tsv        indels: haplotype, reads with the indel, reads covering
         germline_variants.vcf.gz   SNPs + indels carried by >= 1 read (for VCF tools)
         rna_editing_sites.tsv      editing sites: strand, level, edited / unedited reads
         somatic_mutations.tsv      somatic SNVs: clone, carrier cells, alt reads ...
         somatic_mutations.vcf      the same as a VCF
         somatic_carrier_cells.tsv  one row per (mutation, cell that carries it)
         clone_tree.tsv             clone tree(s), one tree per cell population
         cell_clones.tsv            the clone of every cell
         allelic_ratios.tsv         allele-specific expression: haplotype-0 share per gene
         read_haplotypes.tsv.gz     the haplotype (0/1) of every simulated read
         editing_by_cell_{{edited,unedited}}.csv.gz   per-cell read counts at each site
         sequencing_error_rates.txt error profile learned from the input BAM

Haplotype: 0 or 1 = on that copy only, both = homozygous.
See TUTORIAL.md ("Step 3") for how to use these files.
"""


def sh(cmd):
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)


def _hap(v):
    v = str(v)
    return "both" if v == "homo" else v.split(".")[0]


def write_germline_vcf(snp_tsv, indel_tsv, out_vcf):
    """SNPs and indels that at least one simulated read carries, as a bgzipped VCF."""
    snp = pd.read_csv(snp_tsv, sep="\t", dtype={"haplotype": str})
    ind = pd.read_csv(indel_tsv, sep="\t", dtype={"haplotype": str})
    rows = [(r.chrom, int(r.pos), r.ref, r.alt, "TYPE=SNP;HAP=%s;ALT_READS=%d;REF_READS=%d"
             % (r.haplotype, r.alt_reads, r.ref_reads)) for r in snp.itertuples() if r.alt_reads > 0]
    rows += [(r.chrom, int(r.pos), r.ref, r.alt, "TYPE=INDEL;HAP=%s;ALT_READS=%d;DP=%d"
              % (r.haplotype, r.alt_reads, r.reads_covering)) for r in ind.itertuples() if r.alt_reads > 0]
    rows.sort(key=lambda x: (x[0], x[1], x[2], x[3]))
    with open(out_vcf, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n"
                 '##INFO=<ID=TYPE,Number=1,Type=String,Description="SNP or INDEL">\n'
                 '##INFO=<ID=HAP,Number=1,Type=String,Description="Haplotype carrying ALT: 0, 1 or both">\n'
                 '##INFO=<ID=ALT_READS,Number=1,Type=Integer,Description="Simulated reads carrying ALT">\n'
                 '##INFO=<ID=REF_READS,Number=1,Type=Integer,Description="Simulated reads carrying REF">\n'
                 '##INFO=<ID=DP,Number=1,Type=Integer,Description="Simulated reads covering the indel">\n')
        for c in sorted({r[0] for r in rows}):
            fh.write("##contig=<ID=%s>\n" % c)
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for c, p, r, a, info in rows:
            fh.write("%s\t%d\t.\t%s\t%s\t.\tPASS\t%s\n" % (c, p, r, a, info))
    sh("bgzip -f '%s' && tabix -f -p vcf '%s.gz'" % (out_vcf, out_vcf))


def organize(work, out, name, threads=4, keep_work=False):
    pre = os.path.join(work, name + ".syntheticBAM.combined")
    reads_dir, truth = os.path.join(out, "reads"), os.path.join(out, "truth")
    os.makedirs(reads_dir, exist_ok=True)
    os.makedirs(truth, exist_ok=True)
    w = lambda f: os.path.join(work, f)
    t = lambda f: os.path.join(truth, f)

    # reads (Cell Ranger file naming)
    for r in ("1", "2"):
        src = "%s.EditingIncluded_ErrorIncluded.read%s.bed2fa.sorted.fq" % (pre, r)
        sh("bgzip -@ %d -c '%s' > '%s'" % (threads, src,
                                            os.path.join(reads_dir, "%s_S1_L001_R%s_001.fastq.gz" % (name, r))))
    n_reads = int(subprocess.run(["wc", "-l", "%s.EditingIncluded_ErrorIncluded.read1.bed2fa.sorted.fq" % pre],
                                 stdout=subprocess.PIPE, universal_newlines=True).stdout.split()[0]) // 4

    cells = pd.read_csv(w("synthetic_cell_barcode.txt.withSynthCluster"), sep="\t", header=None,
                        names=["barcode", "cell_population"], dtype=str)
    cells.to_csv(os.path.join(out, "cells.tsv"), sep="\t", index=False)

    # germline SNPs and RNA editing: per-site read counts in the final reads
    ev = pd.read_csv(w("ErrorIncluded_Synthetic_RNA_editing_events.csv"), dtype={"allelic": str})
    snp_in = pd.read_csv(w("SNPs.txt"), sep="\t", dtype={"allelic": str})
    snp_in = snp_in.drop_duplicates(["Region", "Position", "Ref", "Ed"])
    snp_n = (ev[ev["category"] == "snp"]
             .groupby(["Region", "Position", "Ref", "Ed"], as_index=False)[["unedited_reads", "edited_reads"]].sum())
    snp = snp_in.merge(snp_n, how="left", on=["Region", "Position", "Ref", "Ed"]).fillna(
        {"unedited_reads": 0, "edited_reads": 0})
    pd.DataFrame({"chrom": snp["Region"], "pos": snp["Position"], "ref": snp["Ref"],
                  "alt": snp["Ed"], "haplotype": snp["allelic"].map(_hap),
                  "ref_reads": snp["unedited_reads"].astype(int),
                  "alt_reads": snp["edited_reads"].astype(int)}).sort_values("pos").to_csv(
        t("germline_snps.tsv"), sep="\t", index=False)

    red_in = pd.read_csv(w("RNA_editing_sites_levels.txt"), sep="\t")
    level_col = [c for c in red_in.columns if c not in ("Region", "Position", "Ref", "Ed", "Strand")][-1]
    red_n = (ev[ev["category"] == "RNA_editing"]
             .groupby(["Region", "Position", "Strand"], as_index=False)[["unedited_reads", "edited_reads"]].sum())
    red = red_in.merge(red_n, how="left", on=["Region", "Position", "Strand"]).fillna(
        {"unedited_reads": 0, "edited_reads": 0})
    red["cell_population"] = "all"
    if os.path.exists(w("celltype_specific_editing_sites.txt")):
        cts = pd.read_csv(w("celltype_specific_editing_sites.txt"), sep="\t", dtype={"celltype": str})
        cmap = {(r, p, s): c for r, p, s, c in zip(cts["Region"], cts["Position"], cts["Strand"], cts["celltype"])}
        red["cell_population"] = [cmap.get((r, p, s), "all") for r, p, s in
                                  zip(red["Region"], red["Position"], red["Strand"])]
    pd.DataFrame({"chrom": red["Region"], "pos": red["Position"], "ref": red["Ref"], "alt": red["Ed"],
                  "strand": red["Strand"], "level": red[level_col],
                  "edited_reads": red["edited_reads"].astype(int),
                  "unedited_reads": red["unedited_reads"].astype(int),
                  "cell_population": red["cell_population"]}).sort_values("pos").to_csv(
        t("rna_editing_sites.tsv"), sep="\t", index=False)

    # indels: reads that carry each indel
    ind_in = pd.read_csv(w("indels.txt"), sep="\t", dtype={"allelic": str})
    ind_csv = pre + ".introduced_indel.csv"
    if os.path.exists(ind_csv) and os.path.getsize(ind_csv) > 0:
        ir = pd.read_csv(ind_csv, usecols=["indel_chrom", "indel_genome_pos", "indel_ref", "indel_alt",
                                           "num_original_reads_covering"])
        ir = (ir.groupby(["indel_chrom", "indel_genome_pos", "indel_ref", "indel_alt"], as_index=False)
              .agg(alt_reads=("indel_alt", "size"), reads_covering=("num_original_reads_covering", "first")))
        ir.columns = ["chrom", "pos", "ref", "alt", "alt_reads", "reads_covering"]
        ind = ind_in.merge(ir, how="left", on=["chrom", "pos", "ref", "alt"])
    else:
        ind = ind_in.assign(alt_reads=0, reads_covering=0)
    ind = ind.fillna({"alt_reads": 0, "reads_covering": 0})
    pd.DataFrame({"chrom": ind["chrom"], "pos": ind["pos"], "ref": ind["ref"], "alt": ind["alt"],
                  "haplotype": ind["allelic"].map(_hap), "alt_reads": ind["alt_reads"].astype(int),
                  "reads_covering": ind["reads_covering"].astype(int)}).sort_values("pos").to_csv(
        t("germline_indels.tsv"), sep="\t", index=False)

    # the simulated cell label is a cell population (cluster), not an annotated cell type
    for src, dst in (("somatic_mutations_ground_truth.tsv", "somatic_mutations.tsv"),
                     ("somatic_clone_carrier_cells.tsv", "somatic_carrier_cells.tsv"),
                     ("clone_tree.txt", "clone_tree.tsv"),
                     ("cell_clone_assignment.txt", "cell_clones.tsv")):
        if os.path.exists(w(src)):
            df = pd.read_csv(w(src), sep="\t", dtype=str, keep_default_na=False)
            df.columns = [c.replace("celltype_tree", "cell_population")
                          .replace("celltype", "cell_population") for c in df.columns]
            df.to_csv(t(dst), sep="\t", index=False)
    write_germline_vcf(t("germline_snps.tsv"), t("germline_indels.tsv"), t("germline_variants.vcf"))
    for src, dst in (("somatic_mutations.vcf", "somatic_mutations.vcf"),
                     ("feature_allelic_ratios.txt", "allelic_ratios.tsv"),
                     ("Real.error_rate_by_read_position.txt", "sequencing_error_rates.txt")):
        if os.path.exists(w(src)):
            shutil.copy(w(src), t(dst))
    for src, dst in ((pre + ".read_alleles.txt", "read_haplotypes.tsv.gz"),
                     (w("ErrorIncluded_edited_events_by_cell_matrix.csv"), "editing_by_cell_edited.csv.gz"),
                     (w("ErrorIncluded_unedited_events_by_cell_matrix.csv"), "editing_by_cell_unedited.csv.gz")):
        if os.path.exists(src):
            sh("bgzip -@ %d -c '%s' > '%s'" % (threads, src, t(dst)))
    with open(os.path.join(out, "README.txt"), "w") as fh:
        fh.write(README.format(name=name))
    if not keep_work:
        shutil.rmtree(work, ignore_errors=True)

    n_som = 0
    if os.path.exists(t("somatic_mutations.tsv")):
        n_som = max(0, sum(1 for _ in open(t("somatic_mutations.tsv"))) - 1)
    snp_df = pd.read_csv(t("germline_snps.tsv"), sep="\t")
    ind_df = pd.read_csv(t("germline_indels.tsv"), sep="\t")
    red_df = pd.read_csv(t("rna_editing_sites.tsv"), sep="\t")
    return {"cells": len(cells), "read pairs": n_reads,
            "germline SNPs (with >=1 ALT read)": int((snp_df["alt_reads"] > 0).sum()),
            "germline indels (with >=1 ALT read)": int((ind_df["alt_reads"] > 0).sum()),
            "RNA editing sites (with >=1 edited read)": int((red_df["edited_reads"] > 0).sum()),
            "somatic mutations": n_som}
