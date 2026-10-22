import subprocess
import os

BASE_DIR = "/mnt/d/HUST/Project 1/Project1_HUST_2026"
OUTPUT_DIR = f"{BASE_DIR}/data"
RAW_VCF_DIR = f"{OUTPUT_DIR}/raw_vcf"

merged_vcf = f"{OUTPUT_DIR}/merged_192.vcf.gz"
annotated_vcf = f"{OUTPUT_DIR}/annotated_192.vcf.gz"
plink_out = f"{OUTPUT_DIR}/aims_dosage_192"

print("1. Concatenating 192 VCF files...")
cmd_concat = f'bcftools concat -a "{RAW_VCF_DIR}"/rs*.vcf.gz -Oz -o "{merged_vcf}"'
subprocess.run(cmd_concat, shell=True, executable="/bin/bash", check=True)

print("2. Annotating IDs as CHROM:POS...")
cmd_annot = f'bcftools annotate --set-id \'%CHROM:%POS\' "{merged_vcf}" -Oz -o "{annotated_vcf}"'
subprocess.run(cmd_annot, shell=True, executable="/bin/bash", check=True)

print("3. Converting to PLINK dosage matrix (192 SNPs)...")
cmd_plink = (
    f'plink1.9 --vcf "{annotated_vcf}" '
    f'--double-id '
    f'--recode A '
    f'--out "{plink_out}"'
)
subprocess.run(cmd_plink, shell=True, executable="/bin/bash", check=True)

raw_file = f"{plink_out}.raw"
if os.path.exists(raw_file):
    print(f"\nSuccessfully generated {raw_file} ({os.path.getsize(raw_file)} bytes)!")
else:
    print("Error: aims_dosage_192.raw was not created!")
