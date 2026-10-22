import os
import json
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

BASE_DIR = "/mnt/d/HUST/Project 1/Project1_HUST_2026"
COORDS_PATH = f"{BASE_DIR}/data/combined_192_grch37.json"
OUTPUT_DIR = f"{BASE_DIR}/data"
RAW_VCF_DIR = f"{OUTPUT_DIR}/raw_vcf"
EBI_URL = "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"

os.makedirs(RAW_VCF_DIR, exist_ok=True)

with open(COORDS_PATH, "r", encoding="utf-8") as f:
    coords_dict = json.load(f)

print(f"Loaded {len(coords_dict)} GRCh37 mapped SNPs to extract.")

def extract_snp(item):
    rsid, info = item
    chrom = info["chrom"]
    pos = info["pos"]
    out_vcf = f"{RAW_VCF_DIR}/{rsid}.vcf.gz"
    
    # Check if file exists and has records
    if os.path.exists(out_vcf) and os.path.getsize(out_vcf) > 500:
        check = subprocess.run(f'bcftools view -H "{out_vcf}" | wc -l', shell=True, capture_output=True, text=True)
        if check.stdout.strip() == "1":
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
            if res.returncode == 0 and os.path.exists(out_vcf) and os.path.getsize(out_vcf) > 500:
                check = subprocess.run(f'bcftools view -H "{out_vcf}" | wc -l', shell=True, capture_output=True, text=True)
                if check.stdout.strip() == "1":
                    return rsid, True, f"Extracted (attempt {attempt})"
        except subprocess.TimeoutExpired:
            pass
        time.sleep(1)
        
    return rsid, False, f"Failed at Chr {chrom}:{pos}"

print("Starting extraction with ThreadPoolExecutor (8 workers)...")
start_time = time.time()
successful = 0
failed = []

with ThreadPoolExecutor(max_workers=8) as executor:
    futures = {executor.submit(extract_snp, item): item[0] for item in coords_dict.items()}
    for idx, fut in enumerate(as_completed(futures), 1):
        rsid, ok, msg = fut.result()
        if ok:
            successful += 1
            if "Extracted" in msg:
                print(f"[{idx}/{len(coords_dict)}] {rsid}: {msg}")
        else:
            failed.append((rsid, msg))
            print(f"[{idx}/{len(coords_dict)}] {rsid}: ERROR - {msg}")

elapsed = time.time() - start_time
print(f"\nExtraction completed in {elapsed:.1f}s. Valid: {successful}/{len(coords_dict)}, Failed: {len(failed)}")

if failed:
    print(f"Failed count: {len(failed)}")
    for f_rsid, f_msg in failed[:10]:
        print(f"  {f_rsid}: {f_msg}")
    raise RuntimeError("Extraction did not succeed for all SNPs!")

# 2. Concat and annotate 192 SNPs
merged_vcf = f"{OUTPUT_DIR}/merged_192.vcf.gz"
annotated_vcf = f"{OUTPUT_DIR}/annotated_192.vcf.gz"

print("\nConcatenating 192 VCF files...")
cmd_concat = f'bcftools concat -a "{RAW_VCF_DIR}"/rs*.vcf.gz -Oz -o "{merged_vcf}"'
subprocess.run(cmd_concat, shell=True, executable="/bin/bash", check=True)

print("Annotating IDs as CHROM:POS...")
cmd_annot = f'bcftools annotate --set-id \'%CHROM:%POS\' "{merged_vcf}" -Oz -o "{annotated_vcf}"'
subprocess.run(cmd_annot, shell=True, executable="/bin/bash", check=True)

# 3. PLINK recode A
print("Converting to PLINK dosage matrix (192 SNPs)...")
plink_out = f"{OUTPUT_DIR}/aims_dosage_192"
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
