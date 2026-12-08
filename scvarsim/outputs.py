"""Collect the simulator's results into a tidy output folder."""
import os
import re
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
         cell_allele_counts.tsv.gz  per cell and site: ALT reads, total reads and ALT
                                    fraction at every SNP, indel, RNA editing site and
                                    somatic mutation (only cells with >= 1 covering read)
         sequencing_error_rates.txt error profile learned from the input BAM

expression/ gene_counts.tsv.gz, intergene_counts.tsv.gz
                                    simulated UMI counts (feature x cell)

Haplotype: 0 or 1 = on that copy only, both = homozygous.
The files are described in tutorials/default_simulation.md (Stage 3) of scVarSim.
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


def _read_indel_log(path, columns):
    """The engine's log of introduced indels (one row per read), empty if no indel was placed."""
    try:
        return pd.read_csv(path, usecols=columns)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return pd.DataFrame(columns=columns)


def _reads_covering(w, bed12, sites, engine):
    """Reads of each cell that cover each site: {(site index, cell barcode): reads}.

    A read covers a site when the position lies inside one of its aligned blocks (not in an
    intron), by the engine's own coordinate mapping.
    """
    sbed = w("_site_positions.bed")
    sites[["chrom"]].assign(start=sites["pos"].astype(int) - 1, end=sites["pos"].astype(int),
                            i=range(len(sites))).to_csv(sbed, sep="\t", header=False, index=False)
    res = subprocess.run(["bash", "-o", "pipefail", "-c",
                          "bedtools intersect -a '%s' -b '%s' -wa -wb" % (sbed, bed12)],
                         stdout=subprocess.PIPE, universal_newlines=True, check=True)
    os.remove(sbed)
    cov = {}
    for line in res.stdout.splitlines():
        f = line.split("\t")
        i, rstart, name, strand, bsz, bst = int(f[3]), int(f[5]), f[7], f[9], f[14], f[15]
        blocks = engine._parse_bed12_blocks(rstart, bsz, bst)
        if engine._genomic_pos_to_read_pos(int(sites["pos"].iat[i]), blocks, strand) is None:
            continue
        cov[(i, name[:16])] = cov.get((i, name[:16]), 0) + 1
    return cov


def cell_allele_counts(w, t, pre):
    """Per-cell ALT reads, total reads and ALT fraction at every SNP, indel, RNA editing site
    and somatic mutation, as one long table (cells without covering reads are omitted).

    SNPs and RNA editing sites come from the engine's per-cell matrices (one row per site and
    read orientation; the rows of a site are summed). Somatic mutations: the ALT reads come
    from the same matrices and the total from the reads covering the position. Indels: the reads
    carrying each indel come from the engine's indel log, and the reads covering it are found
    with the engine's own rule (both ends of the indel inside an exon block of the read).
    """
    import numpy as np
    from . import engine
    alleles = {}
    for f, cls in (("germline_snps.tsv", "snp"), ("rna_editing_sites.tsv", "RNA_editing"),
                   ("somatic_mutations.tsv", "somatic")):
        if os.path.exists(t(f)):
            d = pd.read_csv(t(f), sep="\t", dtype=str)
            alleles.update({(c, int(p), cls): (r, a) for c, p, r, a in
                            zip(d["chrom"], d["pos"], d["ref"], d["alt"])})
    label = {"snp": "SNP", "RNA_editing": "RNA_editing", "somatic": "somatic"}
    parts = []
    src_alt = w("ErrorIncluded_edited_events_by_cell_matrix.csv")
    src_ref = w("ErrorIncluded_unedited_events_by_cell_matrix.csv")
    if os.path.exists(src_alt) and os.path.exists(src_ref):
        alt = pd.read_csv(src_alt, index_col=0)
        ref = pd.read_csv(src_ref, index_col=0).reindex(index=alt.index, columns=alt.columns,
                                                         fill_value=0)
        keys = []
        for ev in alt.index.astype(str):
            f = ev.split("-")
            chrom, pos, cls = f[0], int(f[1]), f[-1]
            r, a = alleles.get((chrom, pos, cls), (f[2], f[3]))
            keys.append((chrom, pos, r, a, label.get(cls, cls)))
        idx = pd.MultiIndex.from_tuples(keys, names=["chrom", "pos", "ref", "alt", "class"])
        alt.index = idx
        ref.index = idx
        alt = alt.groupby(level=[0, 1, 2, 3, 4], sort=False).sum()
        ref = ref.groupby(level=[0, 1, 2, 3, 4], sort=False).sum()
        a_long = alt.stack()
        tot_long = a_long + ref.stack()
        df = pd.DataFrame({"alt_reads": a_long, "total_reads": tot_long})
        df.index.names = ["chrom", "pos", "ref", "alt", "class", "cell"]
        df = df.reset_index()
        # Somatic mutations: the engine's matrices hold only the reads that receive the
        # mutation (reads of carrier cells on the mutated allele), so they lack the reference
        # reads of carrier and non-carrier cells. The total is the number of reads of each
        # cell that cover the position, taken from the read alignments.
        som = df[df["class"] == "somatic"]
        if len(som) and os.path.exists(pre + ".read.bed12"):
            sites = som[["chrom", "pos", "ref", "alt"]].drop_duplicates().reset_index(drop=True)
            cov = _reads_covering(w, pre + ".read.bed12", sites, engine)
            alt_n = {(c, int(p), cell): n for c, p, cell, n in
                     zip(som["chrom"], som["pos"], som["cell"], som["alt_reads"]) if n > 0}
            rows = []
            for (i, cell), n in cov.items():
                c, p = sites["chrom"].iat[i], int(sites["pos"].iat[i])
                rows.append((c, p, sites["ref"].iat[i], sites["alt"].iat[i], "somatic", cell,
                             alt_n.get((c, p, cell), 0), n))
            df = pd.concat([df[df["class"] != "somatic"],
                            pd.DataFrame(rows, columns=df.columns)], ignore_index=True)
        df = df[df["total_reads"] > 0]
        parts.append(df)

    ind = pd.read_csv(w("indels.txt"), sep="\t", dtype={"allelic": str})
    bed12 = pre + ".read.bed12"
    if len(ind) and os.path.exists(bed12):
        ibed = w("_indel_positions.bed")
        ind[["chrom"]].assign(start=ind["pos"] - 1, end=ind["pos"], i=range(len(ind))).to_csv(
            ibed, sep="\t", header=False, index=False)
        res = subprocess.run(["bash", "-o", "pipefail", "-c",
                              "bedtools intersect -a '%s' -b '%s' -wa -wb" % (ibed, bed12)],
                             stdout=subprocess.PIPE, universal_newlines=True, check=True)
        os.remove(ibed)
        cov = {}
        for line in res.stdout.splitlines():
            f = line.split("\t")
            i, rstart, name, strand, bsz, bst = int(f[3]), int(f[5]), f[7], f[9], f[14], f[15]
            pos, r = int(ind["pos"].iat[i]), str(ind["ref"].iat[i])
            blocks = engine._parse_bed12_blocks(rstart, bsz, bst)
            p_read = engine._genomic_pos_to_read_pos(pos, blocks, strand)
            if p_read is None or engine._genomic_pos_to_read_pos(pos + len(r) - 1, blocks, strand) is None:
                continue
            if not (0 <= p_read - 1 < sum(e - b for b, e in blocks)):
                continue
            cov[(i, name[:16])] = cov.get((i, name[:16]), 0) + 1
        alt_n = {}
        ind_csv = pre + ".introduced_indel.csv"
        ir = _read_indel_log(ind_csv, ["read_name", "indel_chrom", "indel_genome_pos",
                                       "indel_ref", "indel_alt"])
        if len(ir):
            key = {(c, int(p), str(r), str(a)): i for i, (c, p, r, a) in
                   enumerate(zip(ind["chrom"], ind["pos"], ind["ref"], ind["alt"]))}
            for c, p, r, a, rn in zip(ir["indel_chrom"], ir["indel_genome_pos"], ir["indel_ref"],
                                      ir["indel_alt"], ir["read_name"]):
                i = key.get((c, int(p), str(r), str(a)))
                if i is not None:
                    alt_n[(i, rn[:16])] = alt_n.get((i, rn[:16]), 0) + 1
        # reads covering each indel (all cells), also for indels that no read carries
        depth = [0] * len(ind)
        for (i, cell), n in cov.items():
            depth[i] += n
        gi = pd.read_csv(t("germline_indels.tsv"), sep="\t", dtype={"haplotype": str})
        dmap = {(c, int(p), str(r), str(a)): depth[i] for i, (c, p, r, a) in
                enumerate(zip(ind["chrom"], ind["pos"], ind["ref"], ind["alt"]))}
        gi["reads_covering"] = [dmap.get((c, int(p), str(r), str(a)), rc) for c, p, r, a, rc in
                                zip(gi["chrom"], gi["pos"], gi["ref"], gi["alt"], gi["reads_covering"])]
        gi.to_csv(t("germline_indels.tsv"), sep="\t", index=False)
        rows = []
        for (i, cell), n in cov.items():
            rows.append((ind["chrom"].iat[i], int(ind["pos"].iat[i]), ind["ref"].iat[i],
                         ind["alt"].iat[i], "indel", cell, alt_n.get((i, cell), 0), n))
        parts.append(pd.DataFrame(rows, columns=["chrom", "pos", "ref", "alt", "class", "cell",
                                                 "alt_reads", "total_reads"]))
    if not parts:
        return
    out = pd.concat(parts, ignore_index=True)
    out["alt_fraction"] = (out["alt_reads"] / out["total_reads"]).round(4)
    out = out.sort_values(["chrom", "pos", "class", "cell"])
    out.to_csv(t("cell_allele_counts.tsv.gz"), sep="\t", index=False, compression="gzip")


def expression_matrices(w, name, outdir, barcodes):
    """Simulated UMI count matrices (feature x cell); column j is the j-th cell of cells.tsv."""
    os.makedirs(outdir, exist_ok=True)
    for kind in ("gene", "intergene"):
        src = w("%s.%s.countmatrix.scDesign2Simulated.txt" % (name, kind))
        if not os.path.exists(src):
            continue
        m = pd.read_csv(src, sep="\t", header=None, index_col=0)
        m.index = [str(i).strip('"') for i in m.index]
        m.index.name = "feature"
        m.columns = barcodes[:m.shape[1]]
        m.astype(int).to_csv(os.path.join(outdir, "%s_counts.tsv.gz" % kind), sep="\t",
                             compression="gzip")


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
    # The engine keeps one row per strand for each SNP, and both rows hold the same totals:
    # take one row per site (summing would double the counts).
    snp_n = (ev[ev["category"] == "snp"]
             .drop_duplicates(["Region", "Position", "Ref", "Ed"])[
                 ["Region", "Position", "Ref", "Ed", "unedited_reads", "edited_reads"]])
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
    ir = _read_indel_log(ind_csv, ["indel_chrom", "indel_genome_pos", "indel_ref", "indel_alt",
                                   "num_original_reads_covering"])
    if len(ir):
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
            if dst == "somatic_mutations.tsv":
                df = df.drop(columns=["class"], errors="ignore")    # one candidate pool
            df.to_csv(t(dst), sep="\t", index=False)
    write_germline_vcf(t("germline_snps.tsv"), t("germline_indels.tsv"), t("germline_variants.vcf"))
    if os.path.exists(w("somatic_mutations.vcf")):                  # one candidate pool
        with open(w("somatic_mutations.vcf")) as fi, open(t("somatic_mutations.vcf"), "w") as fo:
            for line in fi:
                fo.write(line if line.startswith("#") else re.sub(r"CLASS=[^;\t]*;", "", line))
    for src, dst in (("feature_allelic_ratios.txt", "allelic_ratios.tsv"),
                     ("Real.error_rate_by_read_position.txt", "sequencing_error_rates.txt")):
        if os.path.exists(w(src)):
            shutil.copy(w(src), t(dst))
    if os.path.exists(pre + ".read_alleles.txt"):
        sh("bgzip -@ %d -c '%s' > '%s'" % (threads, pre + ".read_alleles.txt", t("read_haplotypes.tsv.gz")))
    cell_allele_counts(w, t, pre)
    expression_matrices(w, name, os.path.join(out, "expression"), cells["barcode"].tolist())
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
