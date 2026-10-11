import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

BASE_DIR = "/mnt/d/HUST/Project 1/Project1_HUST_2026"
SNP_INFO_PATH = f"{BASE_DIR}/data/reference/FROGAncestryCalc/SNPInfo/55_aisnps_alleles.txt"
OUTPUT_DIR = f"{BASE_DIR}/data"
RAW_VCF_DIR = f"{OUTPUT_DIR}/raw_vcf"
EBI_URL = "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"

os.makedirs(RAW_VCF_DIR, exist_ok=True)

# 1. Read 55 SNPs
snps = []
with open(SNP_INFO_PATH, "r", encoding="utf-8") as f:
    lines = [l.strip().split("\t") for l in f if l.strip()]

for row in lines[1:]:
    uid, rsid, chrom, pos, alleles = row[0], row[1], row[2], row[3], row[4]
    snps.append((rsid, chrom, pos))

print(f"Loaded {len(snps)} SNPs to extract.")

def extract_snp(item):
    rsid, chrom, pos = item
    out_vcf = f"{RAW_VCF_DIR}/{rsid}.vcf.gz"
    
    if os.path.exists(out_vcf) and os.path.getsize(out_vcf) > 1000:
        return rsid, True, "Already exists"
    
    remote_vcf = f"{EBI_URL}/ALL.chr{chrom}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    cmd = (
        f'tabix -h "{remote_vcf}" {chrom}:{pos}-{pos} 2>/dev/null | '
        f'bcftools view -v snps -m2 -M2 -Oz -o "{out_vcf}" && '
        f'bcftools index -f "{out_vcf}"'
    )
    
    for attempt in range(1, 4):
        try:
            res = subprocess.run(cmd, shell=True, executable="/bin/bash", capture_output=True, timeout=60)
            if res.returncode == 0 and os.path.exists(out_vcf) and os.path.getsize(out_vcf) > 1000:
                return rsid, True, f"Success (attempt {attempt})"
        except subprocess.TimeoutExpired:
            print(f"[{rsid}] Timeout on attempt {attempt}")
        time.sleep(1)
        
    return rsid, False, "Failed after 3 attempts"

print("Starting extraction with ThreadPoolExecutor (4 workers)...")
start_time = time.time()
successful = 0
failed = []

with ThreadPoolExecutor(max_workers=4) as executor:
    futures = {executor.submit(extract_snp, snp): snp for snp in snps}
    for idx, fut in enumerate(as_completed(futures), 1):
        rsid, ok, msg = fut.result()
        if ok:
            successful += 1
            print(f"[{idx}/{len(snps)}] {rsid}: {msg}")
        else:
            failed.append(rsid)
            print(f"[{idx}/{len(snps)}] {rsid}: ERROR - {msg}")

elapsed = time.time() - start_time
print(f"\nExtraction completed in {elapsed:.1f}s. Success: {successful}/{len(snps)}, Failed: {len(failed)}")

if failed:
    print("Retrying failed SNPs sequentially...")
    for item in [s for s in snps if s[0] in failed]:
        rsid, ok, msg = extract_snp(item)
        if ok:
            print(f"Retry success for {rsid}")
            failed.remove(rsid)
        else:
            print(f"Retry failed for {rsid}")

print(f"\nFinal count: {len(snps) - len(failed)}/{len(snps)} extracted.")

# 2. Concat and annotate
merged_vcf = f"{OUTPUT_DIR}/merged_55.vcf.gz"
annotated_vcf = f"{OUTPUT_DIR}/annotated_55.vcf.gz"

print("Concatenating VCF files...")
cmd_concat = f'bcftools concat -a "{RAW_VCF_DIR}"/rs*.vcf.gz -Oz -o "{merged_vcf}"'
subprocess.run(cmd_concat, shell=True, executable="/bin/bash", check=True)

print("Annotating IDs as CHROM:POS...")
cmd_annot = f'bcftools annotate --set-id \'%CHROM:%POS\' "{merged_vcf}" -Oz -o "{annotated_vcf}"'
subprocess.run(cmd_annot, shell=True, executable="/bin/bash", check=True)

# 3. PLINK recode A
print("Converting to PLINK dosage matrix...")
plink_out = f"{OUTPUT_DIR}/aims_dosage"
cmd_plink = (
    f'plink1.9 --vcf "{annotated_vcf}" '
    f'--double-id '
    f'--recode A '
    f'--out "{plink_out}"'
)
subprocess.run(cmd_plink, shell=True, executable="/bin/bash", check=True)

raw_file = f"{plink_out}.raw"
if os.path.exists(raw_file):
    print(f"Successfully generated {raw_file} ({os.path.getsize(raw_file)} bytes)!")
else:
    print("Error: aims_dosage.raw was not created!")
