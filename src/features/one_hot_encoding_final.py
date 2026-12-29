import numpy as np
from sklearn.preprocessing import OneHotEncoder

#read file and extract seqs
with open("combined_with_split.fasta") as f:
    seq = ""
    list_seqs = []
    for line in f:
        if not line.startswith(">"):
            seq += line.strip()
        if line.startswith(">"):
            if seq:
                list_seqs.append(seq)
                seq = ""
    list_seqs.append(seq)

array_seqs = np.array(list_seqs)

#encoding
encoded_matrices = []
alphabet = list("ABCDEFGHIKLMNOPQRSTUVWXYZ")
enc = OneHotEncoder(categories=[alphabet], dtype=int, sparse_output=False) #[alphabet]-> list of lists, dtype = int -> default is float64

for seq in array_seqs: #for every seq
    chars = np.array(list(seq)).reshape(-1,1)
    encoded_seq = enc.fit_transform(chars)
    encoded_matrices.append(encoded_seq) #matrices of all seqs

print(encoded_matrices)
