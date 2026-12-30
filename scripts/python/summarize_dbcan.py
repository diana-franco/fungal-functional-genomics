import os
import glob
import re
import argparse
from collections import Counter, defaultdict

parser = argparse.ArgumentParser(
    description="Summarize dbCAN annotations across orthogroups."
)

parser.add_argument(
    "output_dir",
    help="Directory containing dbCAN orthogroup results."
)

args = parser.parse_args()
output_dir = os.path.abspath(args.output_dir)

if not os.path.isdir(output_dir):
    parser.error(f"Directory not found: {output_dir}")

print("Analyzing CAZyme families across all processed orthogroups...")

all_families = Counter()
orthogroups_with_cazymes = 0
family_classes = defaultdict(int)
orthogroup_data = []

# Process all results
for og_dir in glob.glob(f'{output_dir}/OG*'):
    if not os.path.isdir(og_dir):
        continue
        
    og_name = os.path.basename(og_dir)
    overview_file = os.path.join(og_dir, 'overview.txt')
    
    if os.path.exists(overview_file) and os.path.getsize(overview_file) > 0:
        families_in_og = set()
        
        try:
            with open(overview_file, 'r') as f:
                for line in f:
                    if line.startswith('Gene ID') or not line.strip():
                        continue
                    
                    # Extract CAZyme families
                    fields = line.strip().split('\t')
                    for field in fields[1:]:
                        if field and field != '-':
                            families = re.findall(r'\b(GH|GT|PL|CE|CBM|AA)\d+\b', field)
                            families_in_og.update(families)
                            
        except Exception as e:
            continue
        
        if families_in_og:
            orthogroups_with_cazymes += 1
            all_families.update(families_in_og)
            
            for family in families_in_og:
                family_class = re.match(r'([A-Z]+)', family).group(1)
                family_classes[family_class] += 1
            
            orthogroup_data.append({
                'orthogroup': og_name,
                'families': ';'.join(sorted(families_in_og)),
                'count': len(families_in_og)
            })

print(f"\nFinal CAZyme Analysis Results:")
print(f"==============================")
print(f"Orthogroups with CAZyme families: {orthogroups_with_cazymes:,}")
print(f"Unique CAZyme families detected: {len(all_families)}")

if all_families:
    print(f"\nTop 20 CAZyme families:")
    for family, count in all_families.most_common(20):
        print(f"  {family}: {count:,} orthogroups")
    
    print(f"\nCAZyme family class summary:")
    for class_name in ['GH', 'GT', 'PL', 'CE', 'CBM', 'AA']:
        if class_name in family_classes:
            print(f"  {class_name}: {family_classes[class_name]:,} total hits")

# Save summary data
summary_file = f'{output_dir}/cazyme_summary.txt'
with open(summary_file, 'w') as f:
    f.write(f"CAZyme Annotation Summary\n")
    f.write(f"=========================\n")
    f.write(f"Orthogroups with CAZyme families: {orthogroups_with_cazymes}\n")
    f.write(f"Unique CAZyme families: {len(all_families)}\n\n")
    f.write(f"Top families:\n")
    for family, count in all_families.most_common(10):
        f.write(f"{family}: {count}\n")

print(f"\nSummary saved to: {summary_file}")
