# remove extreme sequences

from Bio import SeqIO
import matplotlib.pyplot as plt
from collections import Counter
import numpy as np
import pandas as pd
import seaborn as sns

def enzyme_stats(entries):
    ec_classes = []
    enzyme_count = 0
    non_enzyme_count = 0

    for record in entries:
        header = record.description
        if "|" in header:
            parts = header.split("|")
            ec_number = parts[-1].strip()
            if ec_number.lower() != "nan":
                ec_classes.append(ec_number.split(".")[0])
                enzyme_count += 1
            else:
                non_enzyme_count += 1
        else:
            non_enzyme_count += 1

    return enzyme_count, non_enzyme_count, Counter(ec_classes)

# input and output
input_fasta = "ml_filtered_non_redundant.fasta"
output_fasta = "fully_cleaned.fasta"

# read sequences and calculate lengths
records = list(SeqIO.parse(input_fasta, "fasta"))
lengths = [len(record.seq) for record in records]

# Step 2: Enzyme stats before filtering
enzymes_before, non_enzymes_before, ec_dist_before = enzyme_stats(records)

print("Before filtering:")
print(f"  Enzymes: {enzymes_before}")
print(f"  Non-Enzymes: {non_enzymes_before}")

print("Before filtering:")
print(f"  Shortest sequence: {min(lengths)} bp")
print(f"  Longest sequence: {max(lengths)} bp")

# Seaborn-Stil global setzen
sns.set(style="darkgrid")

# Plot 1: Vor dem Filtern
plt.figure(figsize=(7, 4))
ax = sns.histplot(lengths, bins=30, color="steelblue")
ax.set_xlabel("Amount of Amino Acids")
ax.set_ylabel("Count")
ax.set_title("Distribution of Sequence Lengths", weight="bold")
plt.savefig("length_before_filter.png", dpi=300, bbox_inches="tight")
plt.show()

# calculate lengths boundaries
lower_bound = np.percentile(lengths, 5)
upper_bound = np.percentile(lengths, 95)

# filter sequences
filtered_records = [
    record for record in records
    if lower_bound <= len(record.seq) <= upper_bound
]

# save into new fasta
SeqIO.write(filtered_records, output_fasta, "fasta")

filtered_lengths= [len(record.seq) for record in filtered_records]


print("After filtering:")
print(f"  Shortest sequence: {min(filtered_lengths)} bp")
print(f"  Longest sequence: {max(filtered_lengths)} bp")

# plot sequence lengths
plt.figure(figsize=(7, 4))
ax = sns.histplot(filtered_lengths, bins=30, color="steelblue")
ax.set_xlabel("Amount of Amino Acids")
ax.set_ylabel("Count")
ax.set_title("Distribution of Sequence Lengths after Trimming", weight="bold")
plt.savefig("length_after_filter.png", dpi=300, bbox_inches="tight")
plt.show()

print(f"{len(filtered_records)} von {len(records)} Sequenzen gespeichert in '{output_fasta}'.")
