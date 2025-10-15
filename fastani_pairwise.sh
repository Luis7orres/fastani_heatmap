#!/bin/bash

# Usage: ./fastani_pairwise.sh <genomes_directory> <output_directory> [threads]
# Example: ./fastani_pairwise.sh /path/to/genomes /path/to/output 12

# Check if required arguments are provided
if [ "$#" -lt 2 ]; then
    echo "Usage: $0 <genomes_directory> <output_directory> [threads]"
    echo "Example: $0 ../pipeline1/genomes/uncompressed ./ANI_results 12"
    exit 1
fi

# Input parameters
GENOMES_DIR="$1"
OUTPUT_DIR="$2"
THREADS="${3:-12}"  # Default to 12 threads if not specified

# Define output files
GENOME_LIST="${OUTPUT_DIR}/all_genomes.txt"
OUT_FILE="${OUTPUT_DIR}/fastani_output.tsv"

# Create output directory if it doesn't exist
mkdir -p "$OUTPUT_DIR"

# Check if genomes directory exists
if [ ! -d "$GENOMES_DIR" ]; then
    echo "Error: Genomes directory '$GENOMES_DIR' does not exist"
    exit 1
fi

# Search for GENOME_*.fna files
echo "Searching for GENOME_*.fna files in $GENOMES_DIR..."
find "$GENOMES_DIR" -type f -name "GENOME_*.fna" > "$GENOME_LIST"

# Check if any genomes were found
GENOME_COUNT=$(wc -l < "$GENOME_LIST")
if [ "$GENOME_COUNT" -eq 0 ]; then
    echo "Error: No GENOME_*.fna files found in $GENOMES_DIR"
    exit 1
fi

echo "Found $GENOME_COUNT genomes"
echo "Output will be saved to: $OUT_FILE"
echo "Using $THREADS threads"
echo "Starting pairwise ANI calculations..."

# Initialize output file
> "$OUT_FILE"

# Perform pairwise comparisons
TOTAL_COMPARISONS=$((GENOME_COUNT * (GENOME_COUNT - 1)))
CURRENT=0

while read -r g1; do
    while read -r g2; do
        if [[ "$g1" != "$g2" ]]; then
            CURRENT=$((CURRENT + 1))
            echo "Processing comparison $CURRENT of $TOTAL_COMPARISONS..."
            
            # Run fastANI
            fastANI -q "$g1" -r "$g2" --threads "$THREADS" --output tmp_ani.tsv 2>/dev/null
            
            # Append results if file was created
            if [ -f tmp_ani.tsv ]; then
                cat tmp_ani.tsv >> "$OUT_FILE"
                rm -f tmp_ani.tsv
            fi
        fi
    done < "$GENOME_LIST"
done < "$GENOME_LIST"

echo "Analysis complete!"
echo "Results saved in: $OUT_FILE"
echo "Genome list saved in: $GENOME_LIST"
