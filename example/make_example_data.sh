#!/bin/bash
# How scvarsim_example.tar.gz and scvarsim_resources.tar.gz were made (for the record; users
# simply download them, see TUTORIAL.md). Run inside the scvarsim conda environment.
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

tar -czf scvarsim_example.tar.gz "$EX"
tar -czf scvarsim_resources.tar.gz "$RS"
