#!/bin/bash
set -euo pipefail

OUTDIR="/data/users/mvaldivia/2627-UNIBE-CANCER-GENOMICS/ad2881_prioritization"
INPUT_VCF="/data/courses/cancergenomics/2026/VEP/input/Panagiotis_Chouvardas_2026/AD2881.PASS.vcf.gz"
VEP_SIF="/data/courses/cancergenomics/2026/VEP/vep.sif"
VEP_DATA="/data/courses/cancergenomics/2026/VEP/vep_data"

echo "Counting variants in input VCF..."
TOTAL_VCF=$(zgrep -vc "^#" "$INPUT_VCF")
echo "Total PASS variants in AD2881.PASS.vcf.gz: $TOTAL_VCF"

echo "Running VEP + ClinVar (--pick --everything)..."
apptainer exec \
  --bind "${VEP_DATA}:/vep_data" \
  --bind "/data:/data" \
  "$VEP_SIF" vep \
  --dir /vep_data \
  --cache \
  --offline \
  --species homo_sapiens \
  --assembly GRCh38 \
  --format vcf \
  --force_overwrite \
  --fork 4 \
  --pick \
  --everything \
  --custom /vep_data/clinvar/clinvar.vcf.gz,ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN \
  --input_file "$INPUT_VCF" \
  --output_file "${OUTDIR}/AD2881_PASS_vep_clinvar.txt" \
  --stats_file "${OUTDIR}/AD2881_PASS_vep_clinvar_summary.html"

echo "Running filter_vep..."
apptainer exec \
  --bind "/data:/data" \
  "$VEP_SIF" filter_vep \
  -i "${OUTDIR}/AD2881_PASS_vep_clinvar.txt" \
  -o "${OUTDIR}/AD2881_PASS_vep_clinvar_filtered.txt" \
  --force_overwrite \
  --filter "(IMPACT is HIGH or IMPACT is MODERATE) or (SIFT match deleterious or PolyPhen match probably_damaging) or (ClinVar_CLNSIG match pathogenic)"

ANNOT_N=$(grep -vc "^#" "${OUTDIR}/AD2881_PASS_vep_clinvar.txt")
FILT_N=$(grep -vc "^#" "${OUTDIR}/AD2881_PASS_vep_clinvar_filtered.txt")
echo "Annotated rows (--pick): $ANNOT_N"
echo "Filtered rows: $FILT_N"
