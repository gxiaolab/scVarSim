"""scvarsim prepare: build the simulator's inputs from a 10x scRNA-seq BAM (one chromosome).

1. Clean the BAM the way the 20261110 input was cleaned: keep reads with a cell barcode (CB)
   and UMI (UB), remove PCR duplicates per cell (umi_tools dedup --method unique), write the
   barcode into the read name, and drop reads that are both soft-clipped and spliced or that
   span an intron longer than 10 kb.
2. Call variants on the cleaned BAM (all cells pooled) with bcftools.
3. Label each call, in priority order:
       in the genetic-variant database (e.g. dbSNP) -> germline SNP / indel
       else in the RNA editing database (e.g. DARNED)  -> RNA editing site
       else in the somatic mutation database (e.g. COSMIC) -> somatic mutation candidate
            (coding if within an annotated CDS, noncoding otherwise)
   Any of the four lists (SNPs, indels, RNA editing, somatic) can be replaced by your own file.
"""
import gzip
import json
import os
import re
import shutil
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pysam

from . import __version__

MAX_INTRON = 10000        # read filter used for the 20261110 input BAM
MIN_MAPQ = 20             # bcftools mpileup -q
MIN_BASEQ = 20            # bcftools mpileup -Q
MAX_DEPTH = 100000        # bcftools mpileup -d (pooled single-cell data is deep)
MIN_QUAL = 20             # keep calls with QUAL >= 20
MIN_EDIT_DEPTH = 3        # editing sites need >= 3 reads on their own strand (as in the 20261110 list)
MIN_EDIT_REF = 3          # ... and >= 3 reads with the reference base
MIN_EDIT_ALT = 3          # ... and >= 3 reads with the edited base (manuscript rule)
PILEUP_MAX_DEPTH = 1000000
HOM_AF = 0.9              # germline calls with allele frequency > 0.9 are homozygous
BARCODE_SUFFIX = re.compile(r"-\d+$")     # Cell Ranger's "-1" GEM-well suffix
COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def log(msg):
    print("[scvarsim prepare] %s" % msg, flush=True)


class InputError(Exception):
    """A problem with a user-supplied file; the message says how to fix it."""


def sh(cmd, logfile=None):
    """Run a bash command with pipefail; raise with the end of stderr if it fails."""
    res = subprocess.run(["bash", "-o", "pipefail", "-c", cmd],
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if logfile:
        with open(logfile, "a") as fh:
            fh.write("$ %s\n%s%s\n" % (cmd, res.stdout[-20000:], res.stderr[-20000:]))
    if res.returncode != 0:
        raise RuntimeError("command failed (exit %d):\n  %s\n%s"
                           % (res.returncode, cmd, res.stderr[-3000:]))
    return res.stdout


def open_text(path):
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def chrom_aliases(chrom):
    bare = chrom[3:] if chrom.lower().startswith("chr") else chrom
    names = [chrom, bare, "chr" + bare]
    if bare in ("M", "MT"):
        names += ["chrM", "MT", "M"]
    return list(dict.fromkeys(names))


def trim_alleles(pos, ref, alt):
    """Minimal representation: drop shared trailing, then leading, bases (keep >= 1)."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


# --------------------------------------------------------------------------------------
# Reading VCF / TSV files for one chromosome
# --------------------------------------------------------------------------------------
def vcf_lines(path, chrom):
    """Yield the tab-split data lines of `path` on `chrom` (any chr/no-chr naming)."""
    names = chrom_aliases(chrom)
    indexed = any(os.path.exists(path + s) for s in (".tbi", ".csi"))
    if indexed:
        listed = set(sh("tabix -l %s" % sh_quote(path)).split())
        hits = [n for n in names if n in listed]
        if not hits:
            return
        cmd = "tabix %s %s" % (sh_quote(path), " ".join(sh_quote(h) for h in hits))
    else:
        cond = " || ".join('$1=="%s"' % n for n in names)
        cmd = "zcat -f %s | awk -F'\\t' '%s'" % (sh_quote(path), cond)
    proc = subprocess.Popen(["bash", "-o", "pipefail", "-c", cmd], stdout=subprocess.PIPE,
                            universal_newlines=True)
    for line in proc.stdout:
        if line.startswith("#"):
            continue
        yield line.rstrip("\n").split("\t")
    proc.stdout.close()
    if proc.wait() != 0:
        raise RuntimeError("could not read %s" % path)


def sh_quote(s):
    return "'" + str(s).replace("'", "'\\''") + "'"


def gt_of(fields):
    """GT string of the first sample, or None when the VCF has no genotype."""
    if len(fields) < 10:
        return None
    keys = fields[8].split(":")
    if "GT" not in keys:
        return None
    vals = fields[9].split(":")
    i = keys.index("GT")
    return vals[i] if i < len(vals) else None


def haplotype_from_gt(gt, alt_index, rng):
    """Map a genotype to scVarSim's haplotype label for ALT number `alt_index` (1-based).

    '0' = ALT on haplotype 0, '1' = on haplotype 1, 'homo' = on both, None = not carried.
    Missing or unphased heterozygous genotypes get a random haplotype.
    """
    if gt is None or gt.replace("|", "/").strip("./") == "":
        return str(rng.randint(2))                       # no genotype: heterozygous
    slots = re.split(r"[|/]", gt)
    carriers = [i for i, a in enumerate(slots) if a == str(alt_index)]
    if not carriers:
        return None
    if len(slots) == 1 or len(carriers) >= 2:
        return "homo"
    if "|" in gt:
        return str(carriers[0])
    return str(rng.randint(2))


def read_table(path, kind):
    """Read a user table: header line required (a leading '#' is allowed), '##' lines are
    skipped, columns separated by tabs (or by spaces if the header has no tab)."""
    import io
    with open_text(path) as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.startswith("##")]
    if not lines:
        raise InputError("%s file %s is empty" % (kind, path))
    lines[0] = lines[0].lstrip("#")
    sep = "\t" if "\t" in lines[0] else r"\s+"
    df = pd.read_csv(io.StringIO("".join(lines)), sep=sep, dtype=str, engine="python")
    df.columns = [c.strip().lower() for c in df.columns]
    aliases = {"region": "chrom", "chr": "chrom", "chromosome": "chrom", "#chrom": "chrom",
               "position": "pos", "start": "pos", "coordinate": "pos",
               "ed": "alt", "edited": "alt", "lung": "level", "editing_level": "level",
               "gt": "genotype"}
    df = df.rename(columns={c: aliases.get(c, c) for c in df.columns})
    for col in ("chrom", "pos"):
        if col not in df.columns:
            raise InputError("%s file %s has no '%s' column. See the tutorial for the format."
                             % (kind, path, col))
    return df


def to_pos(x):
    """1-based position from a table cell ('45411941', '45,411,941' or '45411941.0')."""
    try:
        return int(float(str(x).replace(",", "").strip()))
    except ValueError:
        raise InputError("%r is not a position (the 'pos' column needs whole numbers)" % x)


def is_vcf(path):
    return re.search(r"\.vcf(\.gz|\.bgz)?$", path, re.I) is not None


# --------------------------------------------------------------------------------------
# Step 1: BAM
# --------------------------------------------------------------------------------------
def read_barcodes(path, out_txt):
    with open_text(path) as fh:
        raw = [ln.split("\t")[0].strip() for ln in fh if ln.strip()]
    cells = list(dict.fromkeys(BARCODE_SUFFIX.sub("", b) for b in raw))
    with open(out_txt, "w") as fh:
        fh.write("\n".join(cells) + "\n")
    return cells


POPULATION_ALIASES = ("cell_population", "population", "celltype", "cell_type", "cluster", "label")


def clean_label(x):
    """Cell-population label safe for R and pandas: no spaces or quotes; integers canonical."""
    lab = re.sub(r"[^A-Za-z0-9_.+-]", "_", str(x).strip())
    if re.fullmatch(r"\d+", lab):
        lab = str(int(lab))
    return lab


def read_cell_labels(path, cells, out_txt):
    """Cell barcode -> cell population, written as one label per cell in barcodes.txt order."""
    with open_text(path) as fh:
        rows = [ln.rstrip("\n") for ln in fh if ln.strip() and not ln.startswith("##")]
    if not rows:
        raise InputError("cell label file %s is empty" % path)
    sep = "\t" if "\t" in rows[0] else None
    first = [x.strip().lstrip("#").lower() for x in rows[0].split(sep)]
    if first[0] in ("barcode", "barcodes", "cell", "cell_barcode", "cellbarcode"):
        rows = rows[1:]
    labels = {}
    for ln in rows:
        f = ln.split(sep)
        if len(f) < 2:
            raise InputError("cell label file %s: each line needs a barcode and a cell population "
                             "(line: %r)" % (path, ln[:80]))
        labels[BARCODE_SUFFIX.sub("", f[0].strip())] = clean_label(f[1])
    missing = [c for c in cells if c not in labels]
    if missing:
        raise InputError("cell label file %s has no label for %d of the %d cells (e.g. %s); give "
                         "every cell in --barcodes a cell population"
                         % (path, len(missing), len(cells), ", ".join(missing[:3])))
    with open(out_txt, "w") as fh:
        fh.write("\n".join(labels[c] for c in cells) + "\n")
    counts = Counter(labels[c] for c in cells)
    small = sorted(k for k, n in counts.items() if n < 10)
    if small:
        log("     WARNING: cell population(s) with fewer than 10 cells: %s; very small populations "
            "can make the expression model fail; consider merging them" % ", ".join(small))
    return dict(counts)


def prepare_bam(bam, chrom, outdir, threads, logfile, seed=2026):
    tmp = os.path.join(outdir, "tmp")
    os.makedirs(tmp, exist_ok=True)
    cbub = os.path.join(tmp, "cb_ub.bam")
    dedup = os.path.join(tmp, "dedup.bam")
    final = os.path.join(outdir, "input.bam")
    if not any(os.path.exists(bam + s) for s in (".bai", ".csi")) and \
            not os.path.exists(os.path.splitext(bam)[0] + ".bai"):
        try:
            pysam.index(bam)
        except Exception:
            raise InputError("the BAM is not indexed; run: samtools index %s" % bam)
    log("1/3  cleaning the BAM: reads with cell barcode + UMI on %s" % chrom)
    sh("samtools view -@ %d -b -e '[CB] && [UB] && [CB]!=\"-\" && [UB]!=\"-\"' -o %s %s %s"
       % (threads, sh_quote(cbub), sh_quote(bam), sh_quote(chrom)), logfile)
    sh("samtools index %s" % sh_quote(cbub), logfile)
    log("     removing PCR duplicates per cell (umi_tools dedup --method unique)")
    sh("umi_tools dedup --per-cell --extract-umi-method=tag --cell-tag=CB --umi-tag=UB "
       "--method=unique --random-seed=%d -I %s -S %s -L %s"
       % (seed, sh_quote(cbub), sh_quote(dedup), sh_quote(os.path.join(tmp, "umi_tools_dedup.log"))),
       logfile)
    log("     writing the barcode into read names; dropping soft-clipped+spliced reads and "
        "introns > %d bp" % MAX_INTRON)
    kept = dropped = n_len = 0
    lengths = Counter()
    with pysam.AlignmentFile(dedup, "rb") as fin, \
            pysam.AlignmentFile(final, "wb", template=fin) as fout:
        for r in fin.fetch(until_eof=True):
            cig = r.cigartuples
            if cig:
                ops = {op for op, _ in cig}
                if (4 in ops and 3 in ops) or any(op == 3 and n > MAX_INTRON for op, n in cig):
                    dropped += 1
                    continue
            cb = BARCODE_SUFFIX.sub("", r.get_tag("CB")) if r.has_tag("CB") else ""
            r.query_name = "%s:%s" % (cb, r.query_name)
            r.is_duplicate = False      # deduplicated above; Cell Ranger may have flagged the copy kept
            fout.write(r)
            kept += 1
            if n_len < 200000 and not r.is_secondary and not r.is_supplementary:
                lengths[r.query_length] += 1
                n_len += 1
    pysam.index(final)
    shutil.rmtree(tmp, ignore_errors=True)
    if kept == 0:
        raise InputError("no usable reads on %s. Check that the BAM has CB and UB tags (Cell "
                         "Ranger / STARsolo output) and that %s is a chromosome in it."
                         % (chrom, chrom))
    read_len = lengths.most_common(1)[0][0]
    log("     kept %d reads (dropped %d); read length %d" % (kept, dropped, read_len))
    return final, read_len


# --------------------------------------------------------------------------------------
# Step 2: variant calling
# --------------------------------------------------------------------------------------
def call_variants(bam, ref, chrom, chrom_len, outdir, threads, logfile):
    log("2/3  calling variants with bcftools (all cells pooled)")
    tmp = os.path.join(outdir, "calls_tmp")
    os.makedirs(tmp, exist_ok=True)
    edges = np.linspace(0, chrom_len, max(1, threads) + 1).astype(int)
    regions = [(i, "%s:%d-%d" % (chrom, edges[i] + 1, edges[i + 1]))
               for i in range(len(edges) - 1) if edges[i + 1] > edges[i]]

    def one(item):
        i, reg = item
        part = os.path.join(tmp, "part%04d.bcf" % i)
        sh("bcftools mpileup -f %s -r %s -a FORMAT/AD,FORMAT/DP -q %d -Q %d -d %d -Ou %s "
           "| bcftools call -mv -Ob -o %s"
           % (sh_quote(ref), sh_quote(reg), MIN_MAPQ, MIN_BASEQ, MAX_DEPTH, sh_quote(bam),
              sh_quote(part)))
        return part

    with ThreadPoolExecutor(max(1, threads)) as ex:
        parts = list(ex.map(one, regions))
    calls = os.path.join(outdir, "bcftools_calls.vcf.gz")
    sh("bcftools concat -Ou %s | bcftools norm -f %s -m -any -Ou | bcftools view -i 'QUAL>=%d' "
       "-Oz -o %s && bcftools index -t %s"
       % (" ".join(sh_quote(p) for p in parts), sh_quote(ref), MIN_QUAL, sh_quote(calls),
          sh_quote(calls)), logfile)
    shutil.rmtree(tmp, ignore_errors=True)
    out = []
    for f in vcf_lines(calls, chrom):
        gt = gt_of(f)
        keys = f[8].split(":")
        vals = f[9].split(":")
        ad = vals[keys.index("AD")].split(",") if "AD" in keys else ["0", "0"]
        try:
            n_ref, n_alt = int(ad[0]), int(ad[1])
        except (ValueError, IndexError):
            n_ref = n_alt = 0
        pos, refa, alta = trim_alleles(int(f[1]), f[3].upper(), f[4].upper())
        out.append({"pos": pos, "ref": refa, "alt": alta, "gt": gt,
                    "ref_reads": n_ref, "alt_reads": n_alt})
    seen, uniq = set(), []
    for c in out:              # an indel can be reported twice after left-alignment
        key = (c["pos"], c["ref"], c["alt"])
        if key not in seen:
            seen.add(key)
            uniq.append(c)
    log("     %d variant calls with QUAL >= %d" % (len(uniq), MIN_QUAL))
    return uniq


# --------------------------------------------------------------------------------------
# RNA editing candidates (samtools mpileup)
# --------------------------------------------------------------------------------------
def pileup_counts(bases):
    """Forward- and reverse-strand base counts from a samtools mpileup base string.

    Returns two dicts with keys REF, A, C, G, T. Read starts/ends, deletions, reference skips
    (introns) and N are not counted; inserted/deleted sequences are skipped.
    """
    fwd = {"REF": 0, "A": 0, "C": 0, "G": 0, "T": 0}
    rev = dict(fwd)
    i, n = 0, len(bases)
    while i < n:
        c = bases[i]
        if c == "^":                       # read start, followed by its mapping quality
            i += 2
            continue
        if c in "+-":                      # indel: +<length><sequence>
            j = i + 1
            while j < n and bases[j].isdigit():
                j += 1
            i = j + int(bases[i + 1:j] or 0)
            continue
        if c == ".":
            fwd["REF"] += 1
        elif c == ",":
            rev["REF"] += 1
        elif c in "ACGT":
            fwd[c] += 1
        elif c in "acgt":
            rev[c.upper()] += 1
        i += 1
    return fwd, rev


def editing_database_sites(bam, ref, chrom, dar, outdir):
    """RNA editing sites as described in the manuscript.

    At every position of the RNA editing database, samtools mpileup (base and mapping quality >= 20) counts the
    reads showing the reference base and each other base, both strands pooled. A site is
    kept if >= 3 reads show the reference base, >= 3 show the edited base and >= 3 reads come
    from the site's own RNA strand. level = edited reads / (reference reads + all
    non-reference reads), as for the 20261110 level distribution.
    """
    by_pos = {}
    for (pos, r, a), strand in dar.items():
        by_pos.setdefault(pos, []).append((r, a, strand))
    bed = os.path.join(outdir, "editing_database_positions.bed")
    with open(bed, "w") as fh:
        for pos in sorted(by_pos):
            fh.write("%s\t%d\t%d\n" % (chrom, pos - 1, pos))
    cmd = ("samtools mpileup -f %s -Q %d -q %d -d %d -l %s -r %s %s 2>/dev/null"
           % (sh_quote(ref), MIN_BASEQ, MIN_MAPQ, PILEUP_MAX_DEPTH, sh_quote(bed),
              sh_quote(chrom), sh_quote(bam)))
    proc = subprocess.Popen(["bash", "-o", "pipefail", "-c", cmd], stdout=subprocess.PIPE,
                            universal_newlines=True)
    out, n_checked = [], 0
    for line in proc.stdout:
        f = line.rstrip("\n").split("\t")
        if len(f) < 5 or f[3] == "0":
            continue
        pos, refb = int(f[1]), f[2].upper()
        if pos not in by_pos:
            continue
        n_checked += 1
        fwd, rev = pileup_counts(f[4])
        n_ref = fwd["REF"] + rev["REF"]
        n_nonref = sum(fwd[b] + rev[b] for b in "ACGT")
        for r, a, strand in by_pos[pos]:
            if r != refb:
                continue
            n_alt = fwd[a] + rev[a]
            own = fwd if strand == "+" else rev
            depth = own["REF"] + sum(own[b] for b in "ACGT")
            if n_ref >= MIN_EDIT_REF and n_alt >= MIN_EDIT_ALT and depth >= MIN_EDIT_DEPTH:
                out.append({"pos": pos, "ref": r, "alt": a, "strand": strand,
                            "level": n_alt / float(n_ref + n_nonref), "depth": depth})
    proc.stdout.close()
    if proc.wait() != 0:
        raise RuntimeError("samtools mpileup failed: %s" % cmd)
    os.remove(bed)
    log("     %d database positions covered by reads; %d pass >= %d reference, >= %d edited "
        "and >= %d same-strand reads" % (n_checked, len(out), MIN_EDIT_REF, MIN_EDIT_ALT,
                                         MIN_EDIT_DEPTH))
    return out


# --------------------------------------------------------------------------------------
# Databases
# --------------------------------------------------------------------------------------
def db_keys(path, chrom, positions, snv_only=False):
    """(pos, ref, alt) keys of a VCF database at the given positions."""
    keys = set()
    for f in vcf_lines(path, chrom):
        p0 = int(f[1])
        if snv_only and p0 not in positions:
            continue
        for alt in f[4].upper().split(","):
            if alt in (".", "*") or alt.startswith("<"):
                continue
            pos, r, a = trim_alleles(p0, f[3].upper(), alt)
            if pos in positions and (not snv_only or (len(r) == 1 and len(a) == 1)):
                keys.add((pos, r, a))
    return keys


def rna_editing_database_sites(path, chrom):
    """Sites of an RNA editing database (DARNED format) on chrom as {(pos, ref, alt): strand}.

    DARNED gives the bases on the transcript strand (inchr = DNA, inrna = RNA, I = inosine);
    on '-' strand sites the genomic bases are their complements.
    """
    with open_text(path) as fh:
        df = pd.read_csv(fh, sep="\t", dtype=str)
    df.columns = [c.strip().lower() for c in df.columns]
    need = {"chrom", "coordinate", "strand", "inchr", "inrna"}
    if not need.issubset(df.columns):
        raise InputError("RNA editing database %s needs the columns %s (DARNED format)"
                         % (path, ", ".join(sorted(need))))
    df = df[df["chrom"].isin(chrom_aliases(chrom))]
    out = {}
    for pos, strand, dna, rna in zip(df["coordinate"], df["strand"], df["inchr"], df["inrna"]):
        dna, rna = str(dna).upper(), str(rna).upper().replace("I", "G")
        if len(dna) != 1 or len(rna) != 1 or strand not in ("+", "-"):
            continue
        if strand == "-":
            dna, rna = dna.translate(COMPLEMENT), rna.translate(COMPLEMENT)
        out[(int(pos), dna, rna)] = strand
    return out


# --------------------------------------------------------------------------------------
# User-supplied lists
# --------------------------------------------------------------------------------------
def user_germline(path, chrom, want, rng):
    """SNVs (want='snv') or indels (want='indel') from a user VCF/TSV, with haplotypes."""
    rows = []
    if is_vcf(path):
        for f in vcf_lines(path, chrom):
            gt = gt_of(f)
            for i, alt in enumerate(f[4].upper().split(","), start=1):
                if alt in (".", "*") or alt.startswith("<"):
                    continue
                hap = haplotype_from_gt(gt, i, rng)
                if hap is not None:
                    rows.append((int(f[1]), f[3].upper(), alt, hap))
    else:
        df = read_table(path, "SNP/indel")
        for col in ("ref", "alt"):
            if col not in df.columns:
                raise InputError("SNP/indel file %s has no '%s' column" % (path, col))
        df = df[df["chrom"].isin(chrom_aliases(chrom))]
        gts = df["genotype"] if "genotype" in df.columns else [None] * len(df)
        for p, r, a, g in zip(df["pos"], df["ref"], df["alt"], gts):
            g = None if (g is None or pd.isna(g) or str(g).strip() == "") else str(g).strip()
            hap = haplotype_from_gt(g, 1, rng)
            if hap is not None:
                rows.append((to_pos(p), str(r).upper(), str(a).upper(), hap))
    out = []
    for p, r, a, hap in rows:
        p, r, a = trim_alleles(p, r, a)
        snv = len(r) == 1 and len(a) == 1
        indel = len(r) != len(a)
        if r != a and ((want == "snv" and snv) or (want == "indel" and indel)):
            out.append({"pos": p, "ref": r, "alt": a, "hap": hap})
    return out


def user_editing(path, chrom, bam):
    df = read_table(path, "RNA editing")
    df = df[df["chrom"].isin(chrom_aliases(chrom))].copy()
    out, need_level = [], []
    for _, row in df.iterrows():
        strand = str(row.get("strand", "")).strip() if "strand" in df.columns else ""
        strand = strand if strand in ("+", "-") else ""
        ref = str(row["ref"]).upper() if "ref" in df.columns and pd.notna(row["ref"]) else ""
        alt = str(row["alt"]).upper() if "alt" in df.columns and pd.notna(row["alt"]) else ""
        if not ref or not alt:                       # assume A-to-I editing
            if not strand:
                raise InputError("RNA editing file %s: give 'strand' (+/-), or 'ref' and 'alt', "
                                 "for every site (row with pos %s)" % (path, row["pos"]))
            ref, alt = ("A", "G") if strand == "+" else ("T", "C")
        if not strand:
            if (ref, alt) == ("A", "G"):
                strand = "+"
            elif (ref, alt) == ("T", "C"):
                strand = "-"
            else:
                raise InputError("RNA editing file %s: site %s is %s>%s, so its 'strand' cannot "
                                 "be guessed; add a strand column" % (path, row["pos"], ref, alt))
        lvl = row["level"] if "level" in df.columns else None
        lvl = float(lvl) if lvl is not None and pd.notna(lvl) and str(lvl).strip() != "" else None
        site = {"pos": to_pos(row["pos"]), "ref": ref, "alt": alt, "strand": strand, "level": lvl}
        pop_col = next((c for c in POPULATION_ALIASES if c in df.columns), None)
        if pop_col is not None and pd.notna(row[pop_col]) and str(row[pop_col]).strip() != "":
            site["population"] = clean_label(row[pop_col])
        out.append(site)
        if lvl is None:
            need_level.append(site)
    if need_level:
        log("     measuring the editing level of %d site(s) in the BAM" % len(need_level))
        measure_levels(bam, chrom, need_level)
    kept = [s for s in out if s["level"] is not None]
    if len(kept) < len(out):
        log("     %d editing site(s) have no reads and were skipped" % (len(out) - len(kept)))
    return kept


def measure_levels(bam, chrom, sites):
    """Editing level and strand coverage of each site (same definitions as the 20261110 inputs).

    level  = reads with ALT / all reads at the site, both strands (ALT / (REF + all ALT bases))
    depth  = reads on the site's own strand (10x 3' reads keep the RNA strand; only these
             reads can be edited by the simulator)
    Reads: MAPQ >= 20, base quality >= 20. Sets s["level"] (None if no reads) and s["depth"].
    """
    def counts(bf, s, strand_filter):
        rev = s["strand"] == "-"
        keep = lambda r: ((not strand_filter or r.is_reverse == rev)
                          and r.mapping_quality >= MIN_MAPQ and not r.is_secondary
                          and not r.is_supplementary and not r.is_duplicate)
        cov = bf.count_coverage(chrom, s["pos"] - 1, s["pos"], quality_threshold=MIN_BASEQ,
                                read_callback=keep)
        return {b: int(cov[i][0]) for i, b in enumerate("ACGT")}
    with pysam.AlignmentFile(bam, "rb") as bf:
        for s in sites:
            n_all = counts(bf, s, strand_filter=False)
            tot = sum(n_all.values())
            s["level"] = n_all.get(s["alt"], 0) / tot if tot else None
            s["depth"] = sum(counts(bf, s, strand_filter=True).values())


def cds_intervals(annotation, chrom):
    starts, ends = [], []
    names = set(chrom_aliases(chrom))
    with open_text(annotation) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.split("\t", 5)
            if len(f) > 4 and f[2] == "CDS" and f[0] in names:
                starts.append(int(f[3])); ends.append(int(f[4]))
    if not starts:
        return np.array([], dtype=int), np.array([], dtype=int)
    order = np.argsort(starts)
    s, e = np.array(starts)[order], np.array(ends)[order]
    ms, me = [s[0]], [e[0]]
    for a, b in zip(s[1:], e[1:]):
        if a <= me[-1] + 1:
            me[-1] = max(me[-1], b)
        else:
            ms.append(a); me.append(b)
    return np.array(ms), np.array(me)


def user_somatic(path, chrom, annotation):
    rows = []
    if is_vcf(path):
        for f in vcf_lines(path, chrom):
            for alt in f[4].upper().split(","):
                rows.append((int(f[1]), f[3].upper(), alt, ""))
    else:
        df = read_table(path, "somatic")
        for col in ("ref", "alt"):
            if col not in df.columns:
                raise InputError("somatic file %s has no '%s' column" % (path, col))
        df = df[df["chrom"].isin(chrom_aliases(chrom))]
        cls = df["class"] if "class" in df.columns else [""] * len(df)
        for p, r, a, c in zip(df["pos"], df["ref"], df["alt"], cls):
            c = "" if c is None or pd.isna(c) else str(c).strip().lower()
            if c not in ("", "coding", "noncoding"):
                raise InputError("somatic file %s: 'class' must be coding or noncoding (got %r)"
                                 % (path, c))
            rows.append((to_pos(p), str(r).upper(), str(a).upper(), c))
    snv = [r for r in rows if len(r[1]) == 1 and len(r[2]) == 1 and r[1] != r[2]
           and r[1] in "ACGT" and r[2] in "ACGT"]
    if len(snv) < len(rows):
        log("     %d somatic row(s) are not single-base substitutions and were skipped"
            % (len(rows) - len(snv)))
    in_cds = cds_classifier(annotation, chrom)
    return [{"pos": p, "ref": r, "alt": a, "class": c or ("coding" if in_cds(p) else "noncoding")}
            for p, r, a, c in snv]


def cds_classifier(annotation, chrom):
    """Function telling whether a position lies within an annotated coding sequence (CDS)."""
    starts, ends = cds_intervals(annotation, chrom)

    def in_cds(p):
        i = np.searchsorted(starts, p, side="right") - 1
        return bool(i >= 0 and p <= ends[i])
    return in_cds


# --------------------------------------------------------------------------------------
# Writers
# --------------------------------------------------------------------------------------
GT_OF_HAP = {"0": "1|0", "1": "0|1", "homo": "1|1"}


def write_germline_vcf(sites, chrom, chrom_len, path):
    plain = path[:-3] if path.endswith(".gz") else path
    with open(plain, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n##contig=<ID=%s,length=%d>\n" % (chrom, chrom_len))
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype: 1|0 = ALT '
                 'on haplotype 0, 0|1 = on haplotype 1, 1|1 = both">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
        for s in sorted(sites, key=lambda x: (x["pos"], x["ref"], x["alt"])):
            fh.write("%s\t%d\t.\t%s\t%s\t.\tPASS\t.\tGT\t%s\n"
                     % (chrom, s["pos"], s["ref"], s["alt"], GT_OF_HAP[s["hap"]]))
    pysam.tabix_compress(plain, path, force=True)
    os.remove(plain)
    pysam.tabix_index(path, preset="vcf", force=True)


def write_editing_table(sites, chrom, path):
    # Column names are the ones the engine reads; 'Lung' is its name for the editing level.
    df = pd.DataFrame([{"Region": chrom, "Position": s["pos"], "Ref": s["ref"], "Ed": s["alt"],
                        "Strand": s["strand"], "Lung": s["level"]} for s in sites],
                      columns=["Region", "Position", "Ref", "Ed", "Strand", "Lung"])
    df.sort_values("Position").to_csv(path, sep="\t", index=False)


def write_somatic_vcf(sites, chrom, path):
    # COSMIC-style: numeric chromosome name, read by the engine's _load_cosmic_snvs().
    num = chrom[3:] if chrom.lower().startswith("chr") else chrom
    plain = path[:-3]
    with open(plain, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for s in sorted(sites, key=lambda x: x["pos"]):
            fh.write("%s\t%d\t.\t%s\t%s\t.\t.\t.\n" % (num, s["pos"], s["ref"], s["alt"]))
    pysam.tabix_compress(plain, path, force=True)
    os.remove(plain)
    for stale in [f for f in os.listdir(os.path.dirname(path))
                  if f.startswith(os.path.basename(path)) and f.endswith(".snv.tsv")]:
        os.remove(os.path.join(os.path.dirname(path), stale))     # engine's per-chrom cache


# --------------------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------------------
def link_reference(reference, outdir):
    """Symlink the FASTA (+ .fai/.dict) into outdir/ref so index files can be built there."""
    if reference.endswith(".gz"):
        raise InputError("please give an uncompressed FASTA (gunzip %s)" % reference)
    refdir = os.path.join(outdir, "ref")
    os.makedirs(refdir, exist_ok=True)
    link = os.path.join(refdir, os.path.basename(reference))
    for src, dst in ((reference, link), (reference + ".fai", link + ".fai"),
                     (os.path.splitext(reference)[0] + ".dict", os.path.splitext(link)[0] + ".dict")):
        if os.path.exists(src) and not os.path.lexists(dst):
            os.symlink(os.path.abspath(src), dst)
    if not os.path.exists(link + ".fai"):
        pysam.faidx(link)
    return link


def subset_annotation(annotation, chrom, outdir):
    ext = ".gtf" if re.search(r"\.gtf(\.gz)?$", annotation, re.I) else ".gff3"
    out = os.path.join(outdir, "annotation" + ext)
    names = set(chrom_aliases(chrom))
    n_gene = 0
    with open_text(annotation) as fin, open(out, "w") as fout:
        for ln in fin:
            if ln.startswith("#"):
                fout.write(ln)
                continue
            f = ln.split("\t", 3)
            if f[0] == chrom:
                fout.write(ln)
                n_gene += len(f) > 2 and f[2] == "gene"
            elif f[0] in names:
                raise InputError("the annotation calls the chromosome %r but the BAM calls it %r"
                                 % (f[0], chrom))
    if n_gene == 0:
        raise InputError("no 'gene' lines for %s in %s" % (chrom, annotation))
    return out


def check_allelic_ratios(path, outdir):
    """Path of an .rds file with the allelic-ratio distribution used for allele-specific expression.

    An .rds file (numeric vector, as used for the 20261110 datasets) is used as is; a text file
    with one ratio per line is converted to .rds. Values must lie between 0 and 1.
    """
    if not os.path.exists(path):
        raise InputError("--allelic-ratios: file not found: %s" % path)
    if path.lower().endswith(".rds"):
        out = os.path.abspath(path)
        code = ("x <- as.double(readRDS(commandArgs(TRUE)[1])); x <- x[is.finite(x)]; "
                "cat(length(x), min(x), max(x))")
        src = out
    else:
        out = os.path.join(outdir, "allelic_ratios.rds")
        code = ("x <- scan(commandArgs(TRUE)[1], quiet = TRUE); x <- x[is.finite(x)]; "
                "saveRDS(x, commandArgs(TRUE)[2]); cat(length(x), min(x), max(x))")
        src = os.path.abspath(path)
    res = subprocess.run(["Rscript", "-e", code, src, out], stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE, universal_newlines=True)
    try:
        n, lo, hi = res.stdout.split()[:3]
        n, lo, hi = int(n), float(lo), float(hi)
    except ValueError:
        raise InputError("--allelic-ratios: cannot read %s as an .rds numeric vector or a text file "
                         "with one ratio per line (%s)" % (path, res.stderr.strip()[-200:]))
    if n == 0 or lo < 0 or hi > 1:
        raise InputError("--allelic-ratios: %s must contain ratios between 0 and 1 (found %d values, "
                         "range %g-%g)" % (path, n, lo, hi))
    log("     allelic-ratio distribution: %d values from %s" % (n, path))
    return out


def prepare(bam, barcodes, reference, annotation, chrom, outdir, allelic_ratios=None,
            genetic_variants_database=None, rna_editing_database=None,
            somatic_database=None,
            snps=None, indels=None, editing=None, somatic=None, no_somatic=False,
            cell_labels=None, sample_name=None, threads=4, seed=2026):
    if not chrom.lower().startswith("chr"):
        raise InputError("scVarSim needs chr-style chromosome names (chr1, chr2, ...), "
                         "as in GENCODE / UCSC / 10x references; got %r" % chrom)
    outdir = os.path.abspath(outdir)
    os.makedirs(outdir, exist_ok=True)
    vdir = os.path.join(outdir, "variants")
    os.makedirs(vdir, exist_ok=True)
    logfile = os.path.join(outdir, "prepare.log")
    rng = np.random.RandomState(seed)
    if not allelic_ratios:
        raise InputError("give --allelic-ratios (the allelic-ratio distribution, e.g. "
                         "scvarsim_resources/allelic_ratio_all_pooled.rds)")
    for name, val in (("--bam", bam), ("--barcodes", barcodes), ("--ref", reference),
                      ("--annotation", annotation)):
        if not os.path.exists(val):
            raise InputError("%s: file not found: %s" % (name, val))

    # what has to come from the variant calls?
    need_snps, need_indels, need_edit = snps is None, indels is None, editing is None
    need_som = somatic is None and not no_somatic
    if (need_snps or need_indels) and not genetic_variants_database:
        raise InputError("give --genetic-variants-database to infer germline SNPs/indels from the BAM, or give your "
                         "own lists with --snps and --indels")
    if need_edit and not rna_editing_database:
        raise InputError("give --rna-editing-database to infer RNA editing sites from the BAM, or your own "
                         "list with --editing")
    somatic_database = [somatic_database] if isinstance(somatic_database, str) else (somatic_database or [])
    if need_som and not somatic_database:
        raise InputError("give --somatic-database (e.g. the COSMIC VCF files) to infer somatic "
                         "mutation sites from the BAM, your own list with --somatic, or --no-somatic")
    for f in somatic_database:
        if not os.path.exists(f):
            raise InputError("--somatic-database: file not found: %s" % f)

    ref = link_reference(os.path.abspath(reference), outdir)
    sizes = os.path.join(outdir, "genome.sizes")
    sh("cut -f1,2 %s > %s" % (sh_quote(ref + ".fai"), sh_quote(sizes)))
    chrom_len = dict(l.split("\t")[:2] for l in open(sizes).read().split("\n") if l)
    if chrom not in chrom_len:
        raise InputError("%s is not a sequence in the reference FASTA" % chrom)
    chrom_len = int(chrom_len[chrom])
    pool = check_allelic_ratios(allelic_ratios, outdir)
    cells = read_barcodes(barcodes, os.path.join(outdir, "barcodes.txt"))
    populations = None
    if cell_labels:
        if not os.path.exists(cell_labels):
            raise InputError("--cell-labels: file not found: %s" % cell_labels)
        populations = read_cell_labels(cell_labels, cells, os.path.join(outdir, "cell_labels.txt"))
        log("     cell populations from %s: %s" % (cell_labels, ", ".join(
            "%s (%d cells)" % (k, populations[k]) for k in sorted(populations))))
    ann = subset_annotation(annotation, chrom, outdir)
    if editing:                     # fail early on cell-population problems in the editing file
        ed = read_table(editing, "RNA editing")
        col = next((c for c in POPULATION_ALIASES if c in ed.columns), None)
        named = sorted({clean_label(x) for x in ed[col].dropna() if str(x).strip()}) if col else []
        if named and populations is None:
            raise InputError("your editing file assigns sites to cell populations (%s); give the "
                             "cell population of every cell with --cell-labels" % ", ".join(named))
        unknown = [x for x in named if populations is not None and x not in populations]
        if unknown:
            raise InputError("editing file: cell population(s) %s are not in %s (known: %s)"
                             % (", ".join(unknown), cell_labels, ", ".join(sorted(populations))))
    in_bam, read_len = prepare_bam(os.path.abspath(bam), chrom, outdir, threads, logfile, seed)

    calls = []
    if need_snps or need_indels or need_som:
        calls = call_variants(in_bam, ref, chrom, chrom_len, outdir, threads, logfile)
    else:
        log("2/3  SNP, indel and somatic lists were given; skipping variant calling")
    log("3/3  labelling variants")
    positions = {c["pos"] for c in calls}
    src = {}

    # ---- germline SNPs / indels (priority 1) ------------------------------------------
    db = db_keys(genetic_variants_database, chrom, positions) if (need_snps or need_indels) else set()
    snp_sites, indel_sites = [], []
    for c in calls:
        if (c["pos"], c["ref"], c["alt"]) not in db:
            continue
        n = c["ref_reads"] + c["alt_reads"]
        if c["alt_reads"] == 0:
            continue
        # allele frequency over all cells: > 0.9 homozygous, otherwise one random haplotype
        hap = "homo" if c["alt_reads"] / float(n) > HOM_AF else str(rng.randint(2))
        site = {"pos": c["pos"], "ref": c["ref"], "alt": c["alt"], "hap": hap}
        if len(c["ref"]) == 1 and len(c["alt"]) == 1:
            snp_sites.append(site)
        elif len(c["ref"]) != len(c["alt"]):
            indel_sites.append(site)
    if need_snps:
        src["snps"] = "variant calls in the genetic-variant database (%s)" % os.path.basename(genetic_variants_database)
    else:
        snp_sites = user_germline(snps, chrom, "snv", rng)
        src["snps"] = "your file %s" % snps
    if need_indels:
        src["indels"] = "variant calls in the genetic-variant database (%s)" % os.path.basename(genetic_variants_database)
    else:
        indel_sites = user_germline(indels, chrom, "indel", rng)
        src["indels"] = "your file %s" % indels
    germline_pos = {s["pos"] for s in snp_sites}
    for s in indel_sites:
        germline_pos.update(range(s["pos"], s["pos"] + max(1, len(s["ref"]))))
    called_germline = {(c["pos"], c["ref"], c["alt"]) for c in calls
                       if (c["pos"], c["ref"], c["alt"]) in db}

    # ---- RNA editing (priority 2) ------------------------------------------------------
    if need_edit:
        log("     counting reference and edited reads at the RNA editing database sites (samtools mpileup)")
        dar = rna_editing_database_sites(rna_editing_database, chrom)
        edit_sites = [s for s in editing_database_sites(in_bam, ref, chrom, dar, outdir)
                      if (s["pos"], s["ref"], s["alt"]) not in called_germline
                      and s["pos"] not in germline_pos]
        src["editing"] = "database sites with >= 3 reference and >= 3 edited reads (%s)" % os.path.basename(rna_editing_database)
    else:
        edit_sites = [s for s in user_editing(editing, chrom, in_bam) if s["pos"] not in germline_pos]
        src["editing"] = "your file %s" % editing
    edit_pos = {s["pos"] for s in edit_sites}
    assigned = [s for s in edit_sites if s.get("population")]
    if assigned:
        if populations is None:
            raise InputError("your editing file assigns sites to cell populations; give the cell "
                             "populations of all cells with --cell-labels")
        unknown = sorted({s["population"] for s in assigned} - set(populations))
        if unknown:
            raise InputError("editing file: cell population(s) %s are not in %s (known: %s)"
                             % (", ".join(unknown), cell_labels, ", ".join(sorted(populations))))

    # ---- somatic candidates (priority 3) -----------------------------------------------
    som = {"coding": [], "noncoding": []}
    if no_somatic:
        src["somatic"] = "none (--no-somatic)"
    elif need_som:
        free = [c for c in calls if len(c["ref"]) == 1 and len(c["alt"]) == 1
                and (c["pos"], c["ref"], c["alt"]) not in called_germline
                and c["pos"] not in germline_pos and c["pos"] not in edit_pos]
        free_pos = {c["pos"] for c in free}
        keys = set()
        for path in somatic_database:
            keys |= db_keys(path, chrom, free_pos, snv_only=True)
        in_cds = cds_classifier(ann, chrom)
        for c in free:
            if (c["pos"], c["ref"], c["alt"]) in keys:
                som["coding" if in_cds(c["pos"]) else "noncoding"].append(
                    {"pos": c["pos"], "ref": c["ref"], "alt": c["alt"]})
        src["somatic"] = "variant calls in the somatic mutation database (%s)" % ", ".join(
            os.path.basename(p) for p in somatic_database)
    else:
        for s in user_somatic(somatic, chrom, ann):
            if s["pos"] not in germline_pos and s["pos"] not in edit_pos:
                som[s["class"]].append(s)
        src["somatic"] = "your file %s" % somatic

    # ---- check REF bases against the genome ---------------------------------------------
    fa = pysam.FastaFile(ref)
    seq = fa.fetch(chrom).upper()
    fa.close()

    def ref_ok(sites, label):
        good = [s for s in sites if seq[s["pos"] - 1:s["pos"] - 1 + len(s["ref"])] == s["ref"]]
        if len(good) < len(sites):
            log("     WARNING: %d %s site(s) skipped: REF does not match the genome "
                "(wrong genome build or chromosome?)" % (len(sites) - len(good), label))
        return good

    snp_sites = ref_ok(snp_sites, "SNP")
    indel_sites = ref_ok(indel_sites, "indel")
    edit_sites = ref_ok(edit_sites, "RNA editing")
    som = {k: ref_ok(v, "somatic") for k, v in som.items()}

    # ---- write ---------------------------------------------------------------------------
    files = {"snps": os.path.join(vdir, "snps.vcf.gz"),
             "indels": os.path.join(vdir, "indels.vcf.gz"),
             "editing": os.path.join(vdir, "rna_editing_sites.tsv"),
             "somatic_coding": os.path.join(vdir, "somatic_candidates_coding.vcf.gz"),
             "somatic_noncoding": os.path.join(vdir, "somatic_candidates_noncoding.vcf.gz")}
    write_germline_vcf(snp_sites, chrom, chrom_len, files["snps"])
    write_germline_vcf(indel_sites, chrom, chrom_len, files["indels"])
    write_editing_table(edit_sites, chrom, files["editing"])
    pop_file = None
    assigned = [s for s in edit_sites if s.get("population")]     # after the REF check
    if assigned:
        pop_file = os.path.join(vdir, "rna_editing_cell_populations.tsv")
        pd.DataFrame([{"Region": chrom, "Position": s["pos"], "Strand": s["strand"],
                       "cell_population": s["population"]} for s in assigned]).to_csv(
            pop_file, sep="\t", index=False)
    write_somatic_vcf(som["coding"], chrom, files["somatic_coding"])
    write_somatic_vcf(som["noncoding"], chrom, files["somatic_noncoding"])

    counts = {"germline SNPs": len(snp_sites), "germline indels": len(indel_sites),
              "RNA editing sites": len(edit_sites),
              "somatic candidates (coding)": len(som["coding"]),
              "somatic candidates (noncoding)": len(som["noncoding"])}
    lvl = [s["level"] for s in edit_sites]
    outside = sum(1 for v in lvl if v < 0.01 or v > 0.99)
    manifest = {
        "scvarsim_version": __version__, "chrom": chrom,
        "sample_name": sample_name or re.sub(r"\W+", "_", os.path.basename(bam).split(".")[0]),
        "bam": rel(in_bam, outdir), "barcodes": "barcodes.txt", "n_cells": len(cells),
        "reference": rel(ref, outdir), "annotation": rel(ann, outdir),
        "genome_sizes": rel(sizes, outdir), "read_length": int(read_len),
        "snps": rel(files["snps"], outdir), "indels": rel(files["indels"], outdir),
        "editing": rel(files["editing"], outdir),
        "somatic_coding": rel(files["somatic_coding"], outdir),
        "somatic_noncoding": rel(files["somatic_noncoding"], outdir),
        "simulate_somatic": not no_somatic,
        "cell_labels": "cell_labels.txt" if populations else None,
        "cell_populations": populations,
        "editing_cell_populations": rel(pop_file, outdir) if pop_file else None,
        "allelic_ratio_pool": pool,
        "sources": src, "counts": counts, "seed": seed,
    }
    with open(os.path.join(outdir, "scvarsim_inputs.json"), "w") as fh:
        json.dump(manifest, fh, indent=2)

    lines = ["", "  %-32s %8s   %s" % ("variant list", "sites", "source"),
             "  %-32s %8d   %s" % ("germline SNPs", counts["germline SNPs"], src["snps"]),
             "  %-32s %8d   %s" % ("germline indels", counts["germline indels"], src["indels"]),
             "  %-32s %8d   %s" % ("RNA editing sites", counts["RNA editing sites"], src["editing"]),
             "  %-32s %8d   %s" % ("somatic candidates (coding)",
                                   counts["somatic candidates (coding)"], src["somatic"]),
             "  %-32s %8d" % ("somatic candidates (noncoding)",
                              counts["somatic candidates (noncoding)"]), ""]
    if assigned:
        lines.append("  %d RNA editing site(s) are specific to one cell population (from your editing "
                     "file); the others are edited in every cell." % len(assigned))
    if outside:
        lines.append("  note: %d editing site(s) have a level outside 0.01-0.99; the simulator "
                     "skips them (same rule as the 20261110 data)." % outside)
    if need_snps or need_indels:
        lines.append("  germline calls with allele frequency > %.1f are homozygous; the others are "
                     "placed on a random haplotype." % HOM_AF)
    lines.append("  cells: %d   read length: %d   output: %s" % (len(cells), read_len, outdir))
    with open(os.path.join(outdir, "summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    for ln in lines:
        log(ln)
    return manifest


def rel(path, base):
    return os.path.relpath(path, base)
