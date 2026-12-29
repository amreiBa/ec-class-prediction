import pandas as pd
from Levenshtein import ratio

INPUT_PATH = "data/uniprotkb_cc_function_exp_AND_reviewed_2025_07_04.tsv"
OUTPUT_PATH = "data/new_dataset.tsv"
VALID_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWYXUBZO")


def check_duplicates(df: pd.DataFrame, column: str) -> None:
    """Print total vs. unique value counts for a given column."""
    total = len(df[column])
    unique = df[column].nunique(dropna=False)
    print(f"Column '{column}': {total} total, {unique} unique")


def find_duplicated_sequences(df: pd.DataFrame) -> set[int]:
    """Identify and print duplicate protein sequences, returning their row indices."""
    sequences = df["Sequence"]
    printed_entries = set()
    duplicated_indices = set()

    for i, seq1 in enumerate(sequences):
        for j in range(i + 1, len(sequences)):
            if seq1 == sequences.iloc[j]:
                entry = df.iloc[j]["Entry"]
                if entry not in printed_entries:
                    print(f"{entry} duplicated")
                    printed_entries.add(entry)
                duplicated_indices.add(df.index[j])

    return duplicated_indices


def remove_duplicated_sequences(df: pd.DataFrame, output_path: str = OUTPUT_PATH) -> pd.DataFrame:
    """Remove duplicate sequences and save the cleaned dataset as TSV."""
    duplicated_indices = find_duplicated_sequences(df)
    cleaned_df = df.drop(index=duplicated_indices) if duplicated_indices else df.copy()
    cleaned_df.to_csv(output_path, sep="\t", index=False)
    return cleaned_df


def check_similar_sequences(df: pd.DataFrame, threshold: float = 0.9) -> None:
    """Print pairs of sequences exceeding the Levenshtein similarity threshold."""
    sequences = df["Sequence"]
    printed_entries = set()

    for i, seq1 in enumerate(sequences):
        for j in range(i + 1, len(sequences)):
            if ratio(seq1, sequences.iloc[j]) > threshold:
                entry = df.iloc[j]["Entry"]
                entry2 = df.iloc[i]["Entry"]
                if entry not in printed_entries:
                    print(f"{entry} very similar to {entry2}")
                    printed_entries.add(entry)


def check_amino_acids(df: pd.DataFrame) -> None:
    """Print entries containing characters outside the valid amino acid set."""
    for entry, seq in zip(df["Entry"], df["Sequence"]):
        for char in seq:
            if char not in VALID_AMINO_ACIDS:
                print(f"{entry}: invalid amino acid '{char}'")


def check_starts_with_m(df: pd.DataFrame) -> None:
    """Count and print entries whose sequence does not start with methionine (M)."""
    counter = 0
    for entry, seq in zip(df["Entry"], df["Sequence"]):
        if not seq.startswith("M"):
            print(f"{entry}: does not start with M")
            counter += 1
    print(f"Total sequences not starting with M: {counter}")


def check_enzyme_ratio(df: pd.DataFrame) -> None:
    """Print counts and ratio of enzymes vs. non-enzymes based on EC number presence."""
    not_enzymes = df["EC number"].isna().sum()
    enzymes = df["EC number"].notna().sum()
    print(f"Not enzymes: {not_enzymes}")
    print(f"Enzymes: {enzymes}")
    if not_enzymes:
        print(f"Ratio (enzymes / non-enzymes): {enzymes / not_enzymes:.4f}")


def validate_ec_numbers(df: pd.DataFrame) -> None:
    """Validate format of EC numbers (1-7.x.x.x, allowing '-' or 'n<num>')."""
    ec_list = list(df["EC number"])
    for raw_ec in ec_list:
        if pd.isna(raw_ec):
            continue
        if ";" in raw_ec:
            ec_list.append(raw_ec[raw_ec.index(";") + 2:])
            raw_ec = raw_ec[:raw_ec.index(";")]

        parts = raw_ec.split(".")
        for i in range(4):
            try:
                num = int(parts[i])
                if i == 0 and num not in range(1, 8):
                    print(f"{raw_ec}: first digit not in range 1-7")
            except (ValueError, IndexError):
                if i >= len(parts) or (parts[i] != "-" and "n" not in parts[i]):
                    print(f"{raw_ec}: wrong format")


def count_first_ec_classes(df: pd.DataFrame) -> None:
    """Count occurrences of each EC main class (1-7)."""
    counts = {str(i): 0 for i in range(1, 8)}
    ec_list = list(df["EC number"])

    for raw_ec in ec_list:
        if pd.isna(raw_ec):
            continue
        if ";" in raw_ec:
            ec_list.append(raw_ec[raw_ec.index(";") + 2:])
            raw_ec = raw_ec[:raw_ec.index(";")]

        first_digit = raw_ec.split(".")[0]
        if first_digit in counts:
            counts[first_digit] += 1

    for ec_class, count in counts.items():
        print(f"{ec_class}: {count}")


if __name__ == "__main__":
    dataframe = pd.read_csv(INPUT_PATH, sep="\t")

    # validation checks:
    # check_duplicates(dataframe, "Entry")
    # check_duplicates(dataframe, "Sequence")
    # check_amino_acids(dataframe)
    # check_starts_with_m(dataframe)
    # check_enzyme_ratio(dataframe)
    # validate_ec_numbers(dataframe)
    # count_first_ec_classes(dataframe)
    # check_similar_sequences(dataframe)

    remove_duplicated_sequences(dataframe)
