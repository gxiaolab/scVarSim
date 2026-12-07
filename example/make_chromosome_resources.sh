#!/bin/bash
# How the per-chromosome reference downloads scvarsim_GRCh38_<chr>.tar.gz were made (for the
# record; users download them, see tutorials/default_simulation.md). Run inside the scvarsim
# conda environment.
#
# Inputs (not distributed here):
#   GENOME_FA   GRCh38.p13.genome.fa (GENCODE release 42)
#   GFF3        gencode.v42.primary_assembly.basic.annotation.gff3
# dbSNP build 151 common variants are downloaded from NCBI.
set -euo pipefail
: "${GENOME_FA:?}" "${GFF3:?}"
O=${O:-$PWD}
DBSNP_URL=https://ftp.ncbi.nih.gov/snp/organisms/human_9606_b151_GRCh38p7/VCF/00-common_all.vcf.gz
CHROMS="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY"

mkdir -p $O/source $O/build $O/bundles
cd $O/source
if [ ! -s 00-common_all.vcf.gz.tbi ]; then
  wget -q -O 00-common_all.vcf.gz "$DBSNP_URL"
  wget -q -O 00-common_all.vcf.gz.tbi "$DBSNP_URL.tbi"
fi
ls -la 00-common_all.vcf.gz*
[ "$(stat -c %s 00-common_all.vcf.gz)" = 1592589437 ] || { echo "dbSNP download incomplete"; exit 1; }

# GENCODE annotation: one pass, one file per chromosome (header + that chromosome's records)
cd $O/build
awk -v list="$CHROMS" 'BEGIN { n = split(list, a, " "); for (i = 1; i <= n; i++) keep[a[i]] = 1 }
  /^##sequence-region/ { if ($2 in keep) seqreg[$2] = $0; next }
  /^#/ { if (!started) hdr = hdr $0 "\n"; next }
  { started = 1; c = $1; if (!(c in keep)) next
    f = "gff_" c ".gff3"; if (!(c in opened)) { printf "%s%s\n", hdr, seqreg[c] > f; opened[c] = 1 }
    print > f }' "$GFF3"

build_one() {
  set -euo pipefail
  CHR=$1; NUM=${CHR#chr}; D=$O/build/scvarsim_GRCh38_$CHR
  rm -rf $D && mkdir -p $D
  samtools faidx "$GENOME_FA" $CHR > $D/$CHR.fa && samtools faidx $D/$CHR.fa
  gzip -c $O/build/gff_$CHR.gff3 > $D/gencode.v42.basic.$CHR.gff3.gz
  tabix -h $O/source/00-common_all.vcf.gz $NUM | bgzip -c > $D/dbsnp_b151_common_$CHR.vcf.gz
  tabix -p vcf $D/dbsnp_b151_common_$CHR.vcf.gz
  cat > $D/README.txt <<EOF
scVarSim reference bundle, GRCh38, $CHR
=================================================
$CHR.fa(.fai)                       GRCh38.p13 sequence of $CHR (GENCODE release 42,
                                     GRCh38.p13.genome.fa)
gencode.v42.basic.$CHR.gff3.gz      GENCODE v42 primary-assembly basic annotation
                                     (gencode.v42.primary_assembly.basic.annotation.gff3), $CHR
dbsnp_b151_common_$CHR.vcf.gz(.tbi) NCBI dbSNP build 151 common variants (00-common_all.vcf.gz,
                                     GRCh38p7), chromosome $NUM; NCBI chromosome names ("$NUM"),
                                     which scvarsim matches to "$CHR"

Use with scvarsim prepare:
  --ref $CHR.fa --annotation gencode.v42.basic.$CHR.gff3.gz --chrom $CHR
  --genetic-variants-database dbsnp_b151_common_$CHR.vcf.gz
The allelic-ratio distribution and the DARNED RNA editing database are genome-wide and are
provided in scvarsim_resources.tar.gz.
EOF
  tar -C $O/build -cf - scvarsim_GRCh38_$CHR | pigz -p 2 > $O/bundles/scvarsim_GRCh38_$CHR.tar.gz
  echo "$CHR  fa $(cut -f2 $D/$CHR.fa.fai)  genes $(zcat $D/gencode.v42.basic.$CHR.gff3.gz | awk -F'\t' '$3=="gene"' | wc -l)  dbSNP $(zcat $D/dbsnp_b151_common_$CHR.vcf.gz | grep -vc '^#')  bundle $(du -h $O/bundles/scvarsim_GRCh38_$CHR.tar.gz | cut -f1)"
}
export -f build_one; export O GENOME_FA
echo $CHROMS | tr ' ' '\n' | xargs -P 4 -I{} bash -c 'build_one {}'
rm -f $O/build/gff_*.gff3
ls -la $O/bundles; du -ch $O/bundles/*.tar.gz | tail -1
(cd $O/bundles && md5sum scvarsim_GRCh38_*.tar.gz > md5sums.txt)

