import urllib.request
from collections import Counter
import os

url_panel = 'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel'
panel_save_path = 'data/integrated_call_samples_v3.20130502.ALL.panel'
ped_save_path = 'data/metadata.ped'

print(f'Downloading panel from: {url_panel}...')
req = urllib.request.Request(url_panel, headers={'User-Agent': 'Mozilla/5.0'})
with urllib.request.urlopen(req) as resp:
    panel_data = resp.read().decode('utf-8')

# Save raw panel
with open(panel_save_path, 'w', encoding='utf-8') as f:
    f.write(panel_data)
print(f'Saved original panel file to {panel_save_path}')

# Parse panel
panel_lines = [l.strip().split('\t') for l in panel_data.split('\n') if l.strip()]
panel_dict = {}
for row in panel_lines[1:]:
    sample, pop, super_pop, gender = row[0], row[1], row[2], row[3]
    panel_dict[sample] = {
        'Individual ID': sample,
        'Population': pop,
        'Super_Population': super_pop,
        'Gender': gender
    }

print(f'Total panel entries parsed: {len(panel_dict)}')

# Read aims_dosage.raw
with open('data/aims_dosage.raw', 'r', encoding='utf-8') as f:
    raw_lines = [l.strip().split() for l in f if l.strip()]
raw_header = raw_lines[0]
raw_samples = [r[1] for r in raw_lines[1:]]

matched = [s for s in raw_samples if s in panel_dict]
print(f'Matched raw samples with panel: {len(matched)} / {len(raw_samples)}')

# Write data/metadata.ped matching instruction.md specifications
with open(ped_save_path, 'w', encoding='utf-8') as f:
    f.write("Individual ID\tPopulation\tSuper_Population\tGender\n")
    for s in raw_samples:
        info = panel_dict[s]
        f.write(f"{info['Individual ID']}\t{info['Population']}\t{info['Super_Population']}\t{info['Gender']}\n")

print(f'Saved verified metadata file to {ped_save_path}!')

# Statistics
dist = Counter(panel_dict[s]['Super_Population'] for s in raw_samples)
print('\n--- Super_Population distribution in 2504 samples ---')
for k, v in dist.most_common():
    print(f'  {k}: {v} samples ({v/len(raw_samples)*100:.2f}%)')

sub_dist = Counter(panel_dict[s]['Population'] for s in raw_samples)
print(f'\nTotal sub-populations: {len(sub_dist)}')
print('Sample sub-populations:', list(sub_dist.keys())[:10])
