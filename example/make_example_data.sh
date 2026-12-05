#!/bin/bash
# How scvarsim_example.tar.gz and scvarsim_resources.tar.gz were made (for the record; users
# simply download them, see README.md). Run inside the scvarsim conda environment.
#
# Inputs (not distributed here):
#   STARSOLO_BAM   STARsolo 2.7.10b alignment of GM12878 10x 3' v2 (SRA SRR8551677) to
#                  GRCh38 / GENCODE v42, chr19 only (CB, UB tags; not deduplicated)
#   BARCODES       STARsolo Solo.out/Gene/filtered/barcodes.tsv (7,238 cells)
#   GENOME_FA      GRCh38.p13.genome.fa (GENCODE primary assembly)
#   GFF3           gencode.v42.primary_assembly.basic.annotation.gff3
#   DARNED_HG38    DARNED (hg19) lifted over to hg38
#   ASE_POOL       allelic_ratio_all_pooled.rds
set -euo pipefail
: "${STARSOLO_BAM:?}" "${BARCODES:?}" "${GENOME_FA:?}" "${GFF3:?}" "${DARNED_HG38:?}" "${ASE_POOL:?}"
REGION=chr19:45000001-46000000
EX=scvarsim_example
RS=scvarsim_resources
mkdir -p "$EX" "$RS"

# reads of the called cells in the region; header reduced to chr19, local paths removed
sort "$BARCODES" > cells.txt
{ samtools view -H --no-PG "$STARSOLO_BAM" | grep -vE '^@(PG|CO)' | awk -F'\t' '!/^@SQ/ || $2=="SN:chr19"'
  printf '@CO\tscVarSim example: GM12878 10x Chromium 3prime v2 (SRA SRR8551677), STARsolo 2.7.10b alignment to GRCh38 (GENCODE v42); reads of the 7238 called cells in chr19:45000001-46000000\n'
  samtools view --no-PG -D CB:cells.txt "$STARSOLO_BAM" "$REGION"
} | samtools view --no-PG -b -o "$EX/GM12878_chr19_example.bam" -
samtools index "$EX/GM12878_chr19_example.bam"
gzip -c cells.txt > "$EX/barcodes.tsv.gz"

samtools faidx "$GENOME_FA" chr19 > "$EX/chr19.fa"

# GENCODE genes overlapping the region, with all their child features
awk -F'\t' 'BEGIN{OFS="\t"} /^#/{ if ($0 ~ /^##gff-version/) print; next }
  $1=="chr19" && $3=="gene" && $4<=46000000 && $5>=45000001 { match($9,/gene_id=[^;]+/); g[substr($9,RSTART,RLENGTH)]=1 }
  { if ($1=="chr19") { match($9,/gene_id=[^;]+/); id=substr($9,RSTART,RLENGTH); if (id in g) print } }' \
  "$GFF3" | gzip -c > "$EX/gencode.v42.basic.chr19_example.gff3.gz"

# dbSNP build 151 common variants around the region (remote tabix query of the NCBI file)
tabix -h https://ftp.ncbi.nih.gov/snp/organisms/human_9606_b151_GRCh38p7/VCF/00-common_all.vcf.gz \
  19:44900000-46100000 | bgzip -c > "$EX/dbsnp_b151_common_chr19_example.vcf.gz"
tabix -p vcf "$EX/dbsnp_b151_common_chr19_example.vcf.gz"

gzip -c "$DARNED_HG38" > "$RS/DARNED_hg38.txt.gz"
cp "$ASE_POOL" "$RS/allelic_ratio_all_pooled.rds"

# demonstration somatic mutation database: single-nucleotide variant calls of the example that
# scvarsim prepare does not assign to germline variants or RNA editing sites, excluding A>G and
# T>C substitutions (potential A-to-I editing) and calls within 100 bp of another such call
COMMON=(--bam "$EX/GM12878_chr19_example.bam" --barcodes "$EX/barcodes.tsv.gz" --ref "$EX/chr19.fa"
        --annotation "$EX/gencode.v42.basic.chr19_example.gff3.gz" --chrom chr19
        --allelic-ratios "$RS/allelic_ratio_all_pooled.rds"
        --genetic-variants-database "$EX/dbsnp_b151_common_chr19_example.vcf.gz"
        --rna-editing-database "$RS/DARNED_hg38.txt.gz" --threads 4)
scvarsim prepare "${COMMON[@]}" --no-somatic --out demo_calls
bcftools view -v snps demo_calls/bcftools_calls.vcf.gz -Oz -o all_snv_calls.vcf.gz
scvarsim prepare "${COMMON[@]}" --somatic-database all_snv_calls.vcf.gz --out demo_unassigned
python3 - demo_unassigned/variants/somatic_candidates.vcf.gz "$EX/somatic_database_demo_chr19_example.vcf" <<'PYEOF'
import gzip, sys
recs = [l.rstrip("\n").split("\t") for l in gzip.open(sys.argv[1], "rt") if not l.startswith("#")]
pos = sorted(int(r[1]) for r in recs)
clustered = lambda p: any(q != p and abs(q - p) <= 100 for q in pos)
keep = [r for r in recs if (r[3], r[4]) not in (("A", "G"), ("T", "C")) and not clustered(int(r[1]))]
with open(sys.argv[2], "w") as fh:
    fh.write("##fileformat=VCFv4.2\n##source=scVarSim example data: demonstration somatic mutation "
             "database for the example region. It lists single-nucleotide variant calls of the "
             "example BAM file that are not assigned to germline variants (dbSNP) or RNA editing "
             "sites, excluding A>G and T>C substitutions (potential A-to-I RNA editing) and calls "
             "within 100 bp of another such call. It illustrates the workflow and is not a catalog "
             "of somatic mutations.\n##contig=<ID=chr19,length=58617616>\n"
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for r in sorted(keep, key=lambda r: int(r[1])):
        fh.write("chr19\t%s\t.\t%s\t%s\t.\t.\t.\n" % (r[1], r[3], r[4]))
PYEOF
bgzip -f "$EX/somatic_database_demo_chr19_example.vcf"
tabix -f -p vcf "$EX/somatic_database_demo_chr19_example.vcf.gz"

tar -czf scvarsim_example.tar.gz "$EX"
tar -czf scvarsim_resources.tar.gz "$RS"
