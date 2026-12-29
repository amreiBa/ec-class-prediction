from collections import Counter
import pandas as pd


##### read dataset #####
dataset = "only_enzymes_without_sim_34.fasta" #"combined_with_split.fasta"

# lists for entries,ec,seqs -> more efficient than appending df everytime
entries = []
ec_numbers = []
sequences = []

sequence = ""

with open(dataset, encoding="utf-8") as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            if sequence:
                sequences.append(sequence)
                entries.append(current_entry)
                ec_numbers.append(current_ec)
                sequence = ""

            index_of_pipe = line.index("|")
            current_entry = line[1:index_of_pipe].strip()
            #current_ec = line[index_of_pipe+1:line.index(" ")].strip()
            current_ec = line[index_of_pipe+1:].strip()
        else:
            sequence += line

    # for last entry
    if sequence:
        sequences.append(sequence)
        entries.append(current_entry)
        ec_numbers.append(current_ec)

##### dataframe #####
df  = pd.DataFrame({"Entries":entries, "EC-Numbers":ec_numbers, "Sequences":sequences})
print(df)

##### final df #####

AAs = "ABCDEFGHIKLMNOPQRSTUVWXYZ" # AAs we allow (incl B,O,U,X,Z)

#lists for df_encoded
lengths_list = []
ec_firsts_list = []
compositions_list = []

for index, row in df.iterrows():
    help = sorted(Counter(row["Sequences"]).items())  # sorted list with tupel (AA, count) #.items -> otherwise only AAs would be stored

    length = len(row["Sequences"]) # length of current seq
    lengths_list.append(length) # list with lengths

    ec_first = row["EC-Numbers"][:1] # first digit of current ec
    if ec_first == "n":
        ec_firsts_list.append("-")
    else:
        ec_firsts_list.append(ec_first)

##### checking witch AAs are in seq and dividing them through length #####
    i = 0
    composition = []  # list for compositions of AAs

    for _, char in enumerate(AAs):
        if char == help[i][0]:
            composition.append(help[i][1] / length)
            i = i+1
            if i+1 > len(help):
                while len(composition) < 25:
                    composition.append(0)
                break
        else:
            composition.append(0)

    compositions_list.append(composition)

##### df_encoded #####
df_encoded = pd.DataFrame({"Entry":entries, "EC-Numbers":ec_firsts_list, "Composition":compositions_list, "Sequence length":lengths_list}) #entires, ec, comp, seq len

#print(df_encoded)

df_encoded.to_csv("only_enzymes_without_sim_34_encoded.csv", index=False, encoding="utf-8") # index=False -> index will not be in file
