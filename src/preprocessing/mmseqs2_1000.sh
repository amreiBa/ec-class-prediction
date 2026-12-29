#!/bin/bash
# MMseqs2 homology removal script to create a non-redundant FASTA dataset.
# Usage: ./mmseqs2_1000.sh <input.fasta> [similarity_threshold] [coverage_threshold]

set -euo pipefail

if [ $# -lt 1 ]; then
    echo "Usage: $0 <input_fasta> [similarity_threshold] [coverage_threshold]"
    echo "Defaults: similarity=0.3, coverage=0.8"
    exit 1
fi

INPUT_FASTA="$1"
SIMILARITY_THRESHOLD="${2:-0.3}"
COVERAGE_THRESHOLD="${3:-0.8}"
OUTPUT_PREFIX="ml_filtered"
OUTPUT_DIR="${OUTPUT_PREFIX}_results"
TEMP_FASTA=""

if [ ! -f "$INPUT_FASTA" ]; then
    echo "Error: Input file '$INPUT_FASTA' not found." >&2
    exit 1
fi

cleanup() {
    rm -f all_ids.tmp rep_ids.tmp
    if [ -n "$TEMP_FASTA" ] && [ -f "$TEMP_FASTA" ]; then
        rm -f "$TEMP_FASTA"
    fi
}
trap cleanup EXIT

# Convert 3-line format (header, sequence, labels) to standard FASTA if detected
FIRST_THREE_LINES=$(head -3 "$INPUT_FASTA")
if echo "$FIRST_THREE_LINES" | grep -q "^>.*" && echo "$FIRST_THREE_LINES" | tail -1 | grep -q "^[I]*$"; then
    echo "Detected 3-line format; converting to standard FASTA..."
    TEMP_FASTA="${INPUT_FASTA}.temp_standard.fasta"
    awk '
        BEGIN { seq_count = 0 }
        /^>/ {
            if (seq_count > 0) print ""
            print $0
            seq_count++
            next
        }
        seq_count > 0 && NR % 3 == 2 { print $0 }
    ' "$INPUT_FASTA" > "$TEMP_FASTA"
    INPUT_FASTA_PROCESSED="$TEMP_FASTA"
else
    INPUT_FASTA_PROCESSED="$INPUT_FASTA"
fi

SIM_PERCENT=$(echo "$SIMILARITY_THRESHOLD * 100" | bc -l | cut -d. -f1)
COV_PERCENT=$(echo "$COVERAGE_THRESHOLD * 100" | bc -l | cut -d. -f1)
INPUT_FULL_PATH=$(realpath "$INPUT_FASTA_PROCESSED")
ORIGINAL_COUNT=$(grep -c "^>" "$INPUT_FASTA_PROCESSED")

echo "MMseqs2 Homology Removal"
echo "  Input:      $INPUT_FASTA ($ORIGINAL_COUNT sequences)"
echo "  Similarity: ${SIMILARITY_THRESHOLD} (${SIM_PERCENT}%)"
echo "  Coverage:   ${COVERAGE_THRESHOLD} (${COV_PERCENT}%)"

mkdir -p "$OUTPUT_DIR"
cd "$OUTPUT_DIR"

# 1. Create database and cluster sequences
mmseqs createdb "$INPUT_FULL_PATH" "${OUTPUT_PREFIX}_db"
mmseqs cluster "${OUTPUT_PREFIX}_db" "${OUTPUT_PREFIX}_clu" tmp \
    --min-seq-id "$SIMILARITY_THRESHOLD" \
    -c "$COVERAGE_THRESHOLD" \
    --cluster-mode 0

# 2. Extract representative (non-redundant) sequences and cluster table
mmseqs result2repseq "${OUTPUT_PREFIX}_db" "${OUTPUT_PREFIX}_clu" "${OUTPUT_PREFIX}_rep"
mmseqs result2flat "${OUTPUT_PREFIX}_db" "${OUTPUT_PREFIX}_db" "${OUTPUT_PREFIX}_rep" "${OUTPUT_PREFIX}_non_redundant.fasta"
mmseqs createtsv "${OUTPUT_PREFIX}_db" "${OUTPUT_PREFIX}_db" "${OUTPUT_PREFIX}_clu" "${OUTPUT_PREFIX}_clusters.tsv"

# 3. Export removed sequence IDs
mmseqs createtsv "${OUTPUT_PREFIX}_db" "${OUTPUT_PREFIX}_db" "${OUTPUT_PREFIX}_db" "${OUTPUT_PREFIX}_all_ids.tsv"
mmseqs createtsv "${OUTPUT_PREFIX}_db" "${OUTPUT_PREFIX}_db" "${OUTPUT_PREFIX}_rep" "${OUTPUT_PREFIX}_rep_ids.tsv"
cut -f1 "${OUTPUT_PREFIX}_all_ids.tsv" | sort > all_ids.tmp
cut -f1 "${OUTPUT_PREFIX}_rep_ids.tsv" | sort > rep_ids.tmp
comm -23 all_ids.tmp rep_ids.tmp > "${OUTPUT_PREFIX}_removed_ids.txt"

# 4. Compute statistics and write summary report
MMSEQS_VERSION=$(mmseqs version 2>/dev/null || echo "unknown")
FINAL_COUNT=$(grep -c "^>" "${OUTPUT_PREFIX}_non_redundant.fasta")
REMOVED_COUNT=$((ORIGINAL_COUNT - FINAL_COUNT))
REDUCTION_PERCENT=$(echo "scale=2; ($REMOVED_COUNT * 100) / $ORIGINAL_COUNT" | bc -l)
RETENTION_PERCENT=$(echo "scale=2; ($FINAL_COUNT * 100) / $ORIGINAL_COUNT" | bc -l)

cut -f1 "${OUTPUT_PREFIX}_clusters.tsv" | sort | uniq -c | sort -nr > "${OUTPUT_PREFIX}_cluster_sizes.txt"
TOTAL_CLUSTERS=$(cut -f1 "${OUTPUT_PREFIX}_clusters.tsv" | sort -u | wc -l)
SINGLETONS=$(grep -c "^\s*1 " "${OUTPUT_PREFIX}_cluster_sizes.txt" || echo "0")
MAX_CLUSTER_SIZE=$(head -1 "${OUTPUT_PREFIX}_cluster_sizes.txt" | awk '{print $1}')
AVG_CLUSTER_SIZE=$(echo "scale=2; $ORIGINAL_COUNT / $TOTAL_CLUSTERS" | bc -l)

cat > "${OUTPUT_PREFIX}_summary.txt" << EOF
MMseqs2 Homology Removal Summary
Date: $(date)
MMseqs2 Version: $MMSEQS_VERSION
Input File: $INPUT_FASTA

Parameters:
- Similarity threshold: ${SIMILARITY_THRESHOLD} (${SIM_PERCENT}%)
- Coverage threshold:   ${COVERAGE_THRESHOLD} (${COV_PERCENT}%)

Sequence Statistics:
- Original sequences: $ORIGINAL_COUNT
- Final sequences:    $FINAL_COUNT
- Removed sequences:  $REMOVED_COUNT
- Reduction:          ${REDUCTION_PERCENT}%
- Retention:          ${RETENTION_PERCENT}%

Cluster Statistics:
- Total clusters:       $TOTAL_CLUSTERS
- Singleton clusters:   $SINGLETONS
- Largest cluster size: $MAX_CLUSTER_SIZE
- Average cluster size: $AVG_CLUSTER_SIZE
EOF

echo ""
echo "Done. Results written to ${OUTPUT_DIR}/"
echo "  Original: $ORIGINAL_COUNT | Final: $FINAL_COUNT | Removed: $REMOVED_COUNT (${REDUCTION_PERCENT}%)"
echo "  Output FASTA: ${OUTPUT_PREFIX}_non_redundant.fasta"
echo "  Summary:      ${OUTPUT_PREFIX}_summary.txt"
