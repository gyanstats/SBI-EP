#!/bin/bash
# Extracts the YRI and LWK individuals and all of chromosome 1 from the 1000 Genomes 30x phased panel
# (GRCh38), keeping the biallelic SNPs that vary among these individuals:
#
#     bash extract_YRI_LWK.sh /path/to/1kGP_high_coverage_Illumina.chr1.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
#
# Needs bcftools, and the .tbi next to the input. Writes YRI_LWK_chr1.vcf.gz and its .tbi into this folder.
#
# Individuals: popinfo_YRI_LWK.txt (sample and population, as dadi's make_data_dict_vcf reads it), the 108 YRI and
# 99 LWK of the 2504 unrelated individuals (the 3202 also hold the YRI trio children, which are left out).
# Region: all of chr1, as Cousins & Durvasula (2025) took whole chromosomes. The centromere and the duplicated
# regions are left out by the masks, which make_msmc_input.py applies (the strict mask and the B-map file).
# The masks are not applied here.
set -euo pipefail
IN=${1:?usage: bash extract_YRI_LWK.sh <chr1 phased panel .vcf.gz>}
REGION=chr1
DIR=$(cd "$(dirname "$0")" && pwd)
OUT=$DIR/YRI_LWK_chr1.vcf.gz

# The individuals and the region (-a drops ALT alleles none of them carries), then the biallelic SNPs with at
# least one ALT allele among them; INFO is cut to AC and AN, which bcftools recomputes for these individuals
bcftools view -r "$REGION" -S <(cut -f1 "$DIR/popinfo_YRI_LWK.txt") -a -Ou "$IN" \
    | bcftools view -v snps -m2 -M2 -c 1 -Ou \
    | bcftools annotate -x ^INFO/AC,INFO/AN -Oz -o "$OUT"
bcftools index -t "$OUT"
echo "$OUT: $(bcftools index -n "$OUT") SNPs, $(bcftools query -l "$OUT" | wc -l) individuals, $(du -h "$OUT" | cut -f1)"
