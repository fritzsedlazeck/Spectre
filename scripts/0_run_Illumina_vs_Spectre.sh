#!/bin/bash
VERSION="42.b"
COVERAGE_THRESHOLD=30
SPECTRE_VCF="/1000G/analysis/spectre_output/${VERSION}/population_r0.8_cov_bigger_${COVERAGE_THRESHOLD}_${VERSION}/population_mode_1k_vienna.vcf.gz"
#OUTPUT
OUTPUT_DIR="/1000G/analysis/spectre_output/${VERSION}/mosdepth_population_r0.8_cov_bigger_${COVERAGE_THRESHOLD}_${VERSION}"
mkdir -p $OUTPUT_DIR

# Filtering Illumina VCF
# Filter Illumina VCF of being 10kbp or bigger (Updated VCF added chr infront of the chromosome names)
bcftools view -i '(ALT~"<CN[0-9]>" || ALT="<CNV>" || ALT="<DEL>" || ALT="<DUP>") && abs(INFO/END - POS) >= 10000' \
-O z -o ${OUTPUT_DIR}/Illumina_filtered.vcf.gz 1000G/analysis/illumina_cnvs/grch38/ALL.wgs.mergedSV.v8.20130502.svs.genotypes.GRCh38.updated.vcf.gz
tabix ${OUTPUT_DIR}/Illumina_filtered.vcf.gz

# Filter for Blacklist regions  
bcftools view -T ^/Users/philippe/projects/Spectre/data/grch38_blacklist_spectre.bed -oz -o ${OUTPUT_DIR}/Illumina_blacklist_filtered.vcf.gz ${OUTPUT_DIR}/Illumina_filtered.vcf.gz
tabix ${OUTPUT_DIR}/Illumina_blacklist_filtered.vcf.gz

# Filter for MDR regions
bcftools view -T ^/Users/philippe/projects/Spectre/data/grch38.mdr.bed -oz -o ${OUTPUT_DIR}/Illumina_complete_filtered.vcf.gz ${OUTPUT_DIR}/Illumina_blacklist_filtered.vcf.gz
tabix ${OUTPUT_DIR}/Illumina_complete_filtered.vcf.gz

# Filter for autosomes only
bcftools view -t ^chrX,chrY -O z -o ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY.vcf.gz ${OUTPUT_DIR}/Illumina_complete_filtered.vcf.gz
tabix ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY.vcf.gz

# Normalize VCF to account for multiple CN types in the ALT column  
bcftools norm -m -any -O z -o ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm.vcf.gz ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY.vcf.gz
tabix ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm.vcf.gz

# Filter out CN2 variants
bcftools view -e 'ALT="<CN2>"' -O z -o ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2.vcf.gz ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm.vcf.gz
tabix ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2.vcf.gz


ILLUMINA_VCF="${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2.vcf.gz"

# 1) Find shared samples between two VCF files
comm -12 \
  <(bcftools query -l $ILLUMINA_VCF | sort) \
  <(bcftools query -l $SPECTRE_VCF | sort) \
  > $OUTPUT_DIR/shared_samples.txt


# Filter for shared samples between Illumina and Spectre VCFs
bcftools view -S $OUTPUT_DIR/shared_samples.txt -O z -o ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples.vcf.gz ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2.vcf.gz 
tabix ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples.vcf.gz

# Filter out variants that have all samples with 0|0
bcftools view -i 'COUNT(FMT/GT="0|0") != N_SAMPLES' -O z -o ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf.gz ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples.vcf.gz
tabix ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf.gz

# ALT ONLY
# Split CNVs into DEL (CN0-CN1) and DUP (CN3-9) dataset purely based on ALT field
bcftools view -i '(ALT~"<CN[0-1]>")' -O z -o ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DEL.vcf.gz ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf.gz
tabix ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DEL.vcf.gz

bcftools view -i '(ALT~"<CN[3-9]>")' -O z -o ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DUP.vcf.gz ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf.gz
tabix ${OUTPUT_DIR}/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DUP.vcf.gz

echo "====== Illumina filtering DONE ======"

### Filter Spectre VCF for shared samples and no empty variants
# Preparing Spectre Population VCF file

bcftools view -f PASS,LOW_SNV $SPECTRE_VCF > $OUTPUT_DIR/population_mode_1k_vienna_PASS.vcf

# Filter for autosomes only
bcftools view -t ^chrX,chrY -O v -o ${OUTPUT_DIR}/population_mode_1k_vienna_PASS_autosomesONLY.vcf ${OUTPUT_DIR}/population_mode_1k_vienna_PASS.vcf


bcftools view -S $OUTPUT_DIR/shared_samples.txt --force-samples  --trim-alt-alleles \
 $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY.vcf \
 > $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples.vcf

bcftools view -i 'COUNT(FMT/ID="NULL") != N_SAMPLES' \
 $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples.vcf \
 > $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants.vcf
#echo "Spectre CNVs [ALL]:"
#bcftools view -H $OUTPUT_DIR/population_mode_1k_vienna_PASS_SharedSamples_NoEmptyVariants.vcf | wc -l

bcftools view  -i '(FILTER="PASS" || FILTER="LOW_SNV") && (SVTYPE="DEL" || (SVTYPE="CNV" && ALT="<DEL>"))' \
 $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants.vcf \
 > $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants_DEL.vcf
#echo "Spectre CNVs [DEL]:"
#bcftools view -H $OUTPUT_DIR/population_mode_1k_vienna_PASS_SharedSamples_NoEmptyVariants_DEL.vcf | wc -l

bcftools view  -i '(  FILTER="PASS" || FILTER="LOW_SNV"  )&& (SVTYPE="DUP" || (SVTYPE="CNV" && ALT="<DUP>"))' \
 $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants.vcf \
 > $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants_DUP.vcf


#echo "Spectre CNVs [DUP]:"
#bcftools view -H $OUTPUT_DIR/population_mode_1k_vienna_PASS_SharedSamples_NoEmptyVariants_DUP.vcf | wc -l

#. Prepare Illumina Population VCF file
bcftools view -S $OUTPUT_DIR/shared_samples.txt --force-samples  --trim-alt-alleles \
  $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2.vcf.gz  \
 > $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples.vcf

bcftools view -i 'COUNT(FMT/GT="0|0") != N_SAMPLES' \
 $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples.vcf \
 > $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf
#echo "Illumina CNVs [ALL]:"
#bcftools view -H $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf | wc -l

bcftools view -i '(FILTER="PASS" || FILTER="LOW_SNV") && (SVTYPE="DEL" || (SVTYPE="CNV" && ALT="<DEL>"))' \
 $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf \
 > $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DEL.vcf

#echo "Illumina CNVs [DEL]:"
#bcftools view -H $OUTPUT_DIR/complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DEL.vcf | wc -l

bcftools view -i '(FILTER="PASS" || FILTER="LOW_SNV") && (SVTYPE="DUP" || (SVTYPE="CNV" && ALT="<DUP>"))' \
 $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf \
 > $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DUP.vcf
#echo "Illumina CNVs [DUP]:"
#bcftools view -H $OUTPUT_DIR/complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DUP.vcf | wc -l


### Analysis
echo "====== Counting variants in Illumina and Spectre filtered VCFs ======"
echo "Shared samples between Illumina and Spectre VCFs: "
wc -l $OUTPUT_DIR/shared_samples.txt

echo "====== Counting variants in Illumina filtered VCFs ======"
echo "No. in Illumina Population VCF (ALL variants): "
bcftools view -H $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf.gz | wc -l
echo "No. in Illumina Population VCF (DEL variants): "
bcftools view -H $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DEL.vcf.gz | wc -l
echo "No. in Illumina Population VCF (DUP variants): "
bcftools view -H $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DUP.vcf.gz | wc -l

echo "====== Counting variants in Spectre filtered VCFs ======"
echo "No. in Spectre Population VCF (ALL variants): "
bcftools view -H $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants.vcf | wc -l
echo "No. in Spectre Population VCF (DEL variants): "
bcftools view -H $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants_DEL.vcf | wc -l
echo "No. in Spectre Population VCF (DUP variants): "
bcftools view -H $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants_DUP.vcf | wc -l

# Comparing the two VCF for all variants, DEL and DUP. With just overlap, reciprocal overlap of 0.2, 0.5 and 0.8
echo "====== Counting variants in OVERLAP ======"
## General overlap:
bedtools intersect -u -header -b $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf.gz \
  -a $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants.vcf \
  > $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY.vcf
echo "ANY variants ANY overlap: "
bcftools view -H $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY.vcf | wc -l

bedtools intersect -u -header -b $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DEL.vcf.gz \
  -a $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants_DEL.vcf \
  > $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DEL.vcf
echo "DEL variants ANY overlap: "
bcftools view -H  $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DEL.vcf | wc -l

bedtools intersect -u -header -b $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DUP.vcf.gz \
  -a $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants_DUP.vcf \
  > $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DUP.vcf
echo "DUP variants ANY overlap: "
bcftools view -H  $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DUP.vcf | wc -l


## Reciprocal overlap 0.2
bedtools intersect -u -r -f 0.2 -header -b $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf.gz \
  -a $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants.vcf \
  > $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_r0.2.vcf
echo "ANY variants r0.2 overlap: "
bcftools view -H  $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_r0.2.vcf | wc -l

bedtools intersect -u -r -f 0.2 -header -b $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DEL.vcf.gz \
  -a $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants_DEL.vcf \
  > $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DEL_r0.2.vcf
echo "DEL variants r0.2 overlap: "
bcftools view -H  $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DEL_r0.2.vcf | wc -l

bedtools intersect -u -r -f 0.2 -header -b $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DUP.vcf.gz \
  -a $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants_DUP.vcf \
  > $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DUP_r0.2.vcf
echo "DUP variants r0.2 overlap: "
bcftools view -H  $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DUP_r0.2.vcf | wc -l


## Reciprocal overlap 0.5
bedtools intersect -u -r -f 0.5 -header -b $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf.gz \
  -a $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants.vcf \
  > $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_r0.5.vcf
echo "ANY variants r0.5 overlap: "
bcftools view -H  $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_r0.5.vcf | wc -l

bedtools intersect -u -r -f 0.5 -header -b $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DEL.vcf.gz \
  -a $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants_DEL.vcf \
  > $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DEL_r0.5.vcf
echo "DEL variants r0.5 overlap: "
bcftools view -H  $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DEL_r0.5.vcf | wc -l

bedtools intersect -u -r -f 0.5 -header -b $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DUP.vcf.gz \
  -a $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants_DUP.vcf \
  > $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DUP_r0.5.vcf
echo "DUP variants r0.5 overlap: "
bcftools view -H  $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DUP_r0.5.vcf | wc -l


## Reciprocal overlap 0.8
bedtools intersect -u -r -f 0.8 -header -b $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants.vcf.gz \
  -a $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants.vcf \
  > $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_r0.8.vcf
echo "ANY variants r0.8 overlap: "
bcftools view -H  $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_r0.8.vcf | wc -l

bedtools intersect -u -r -f 0.8 -header -b $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DEL.vcf.gz \
  -a $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants_DEL.vcf \
  > $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DEL_r0.8.vcf
echo "DEL variants r0.8 overlap: "
bcftools view -H  $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DEL_r0.8.vcf | wc -l

bedtools intersect -u -r -f 0.8 -header -b $OUTPUT_DIR/Illumina_complete_filtered_autosomesONLY_norm_noCN2_SharedSamples_NoEmptyVariants_DUP.vcf.gz \
  -a $OUTPUT_DIR/population_mode_1k_vienna_PASS_autosomesONLY_SharedSamples_NoEmptyVariants_DUP.vcf \
  > $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DUP_r0.8.vcf
echo "DUP variants r0.8 overlap: "
bcftools view -H  $OUTPUT_DIR/overlap_v2_PASS_autosomesONLY_DUP_r0.8.vcf | wc -l

echo $OUTPUT_DIR