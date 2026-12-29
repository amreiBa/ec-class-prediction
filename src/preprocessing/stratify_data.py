# stratify regarding first EC Number and EC/Non-EC

from Bio import SeqIO
import random
import os
from collections import defaultdict

# Input/output paths
input_fasta = "fully_cleaned.fasta"
output_fasta = "combined_with_split.fasta"

# Read sequences and collect labels
data = []

for record in SeqIO.parse(input_fasta, "fasta"):
    header = record.description
    ec_label = "nan"
    if "|" in header:
        parts = header.split("|")
        ec_number = parts[-1].strip()
        if ec_number.lower() != "nan":
            ec_label = ec_number.split(".")[0]

    label = f"{ec_label}_enzyme" if ec_label != "nan" else "non_enzyme"
    data.append({"record": record, "label": label})

print(f"Total records: {len(data)}")

# Organize by label for stratification
label_buckets = defaultdict(list)
for item in data:
    label_buckets[item["label"]].append(item)

def stratified_split(bucket, train_ratio=0.7, val_ratio=0.15, test_ratio=0.15):
    random.shuffle(bucket)
    n = len(bucket)
    n_train = int(n * train_ratio)
    n_val = int(n * val_ratio)
    train = bucket[:n_train]
    val = bucket[n_train:n_train + n_val]
    test = bucket[n_train + n_val:]
    return train, val, test

# Split and tag records
final_records = []

for label, bucket in label_buckets.items():
    if len(bucket) < 10:
        print(f" Warning: Only {len(bucket)} records for {label}. Splitting may be uneven.")
    train, val, test = stratified_split(bucket)

    for item in train:
        item["record"].description += " SET=train"
        final_records.append(item["record"])

    for item in val:
        item["record"].description += " SET=validation"
        final_records.append(item["record"])

    for item in test:
        item["record"].description += " SET=test"
        final_records.append(item["record"])

print(f"Total records written: {len(final_records)}")

# Write combined FASTA with split labels
SeqIO.write(final_records, output_fasta, "fasta")

print(f"Combined FASTA with split labels saved as '{output_fasta}'.")
