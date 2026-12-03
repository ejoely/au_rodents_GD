#!/bin/bash
# Run ABBA-BABA tests for all triads: samtools -> snp-sites -> Dsuite Dtrios,
# then compile the Dsuite *_tree.txt results into one CSV.
# Template: set the paths below for each analysis.
#
# Each sets file (.txt) lists four samples, one per line, with their roles:
# Species1, Species2, Species3, Outgroup.

# Define input/output directories
FASTA="path/to/alignment.fas"
TXT_DIR="path/to/ABBA_BABA_sets"       # sets files, one per triad
FASTA_OUTDIR="path/to/ABBA_BABA_fasta"
VCF_OUTDIR="path/to/ABBA_BABA_vcfs"
SETS_DIR="path/to/ABBA_BABA_sets"
RESULTS_DIR="path/to/ABBA_BABA_results"
TREE_FILE="path/to/fixed_tree.newick"  # 4-taxon tree: (((Species1,Species2),Species3),Outgroup);
DSUITE_PATH="path/to/Dsuite/Build"

# Loop through all .txt files in the directory
for FILE in "$TXT_DIR"/*.txt; do
    # Extract the filename without extension
    BASENAME=$(basename "$FILE" .txt)
    
    # Read species names from the file (assuming each file has 4 lines: Species1, Species2, Species3, Outgroup)
	read -r Species1 < <(cut -f1 "$FILE" | sed -n '1p')
	read -r Species2 < <(cut -f1 "$FILE" | sed -n '2p')
	read -r Species3 < <(cut -f1 "$FILE" | sed -n '3p')
	read -r Outgroup < <(cut -f1 "$FILE" | sed -n '4p')


    # Define output file paths
    FASTA_OUT="${FASTA_OUTDIR}/${BASENAME}.fasta"
    VCF_OUT="${VCF_OUTDIR}/${BASENAME}.vcf"
    SETS_FILE="${SETS_DIR}/${BASENAME}.txt"
    RESULTS_OUT="${RESULTS_DIR}/${BASENAME}"

    # Extract sequences using samtools faidx
    samtools faidx "$FASTA" "$Species1" "$Species2" "$Species3" "$Outgroup" > "$FASTA_OUT"
    echo "Extracted sequences saved to $FASTA_OUT"

    # Run snp-sites to generate a VCF file
    snp-sites -v -o "$VCF_OUT" "$FASTA_OUT"
    echo "SNP sites saved to $VCF_OUT"

    # Run Dsuite Dtrios
    "$DSUITE_PATH"/Dsuite Dtrios "$VCF_OUT" "$SETS_FILE" -o "$RESULTS_OUT" -t "$TREE_FILE"
    echo "Dsuite analysis completed for $BASENAME. Results saved to $RESULTS_OUT"  
done

# -------------------------------------
# CSV compilation for *_tree.txt files
# -------------------------------------

CSV_OUTPUT="${RESULTS_DIR}/combined_results.csv"

# Write CSV header
echo "Full_File_Name,Base_Name,P1,P2,P3,Dstatistic,Z-score,p-value,f4-ratio,BBAA,ABBA,BABA" > "$CSV_OUTPUT"

# Loop through all *_tree.txt files
for TREE_FILE in $(ls "$RESULTS_DIR"/*_tree.txt | sort -V); do
    FULL_FILENAME=$(basename "$TREE_FILE")  # Full file name
    BASENAME=$(basename "$TREE_FILE" _tree.txt)  # Extract base name

    # Extract the first non-header row with actual data and replace tabs with commas
    TREE_RESULT=$(awk 'NR>1 && NF>0 {print; exit}' "$TREE_FILE" | tr '\t' ',')  

    # Append results to CSV only if TREE_RESULT is not empty
    if [[ -n "$TREE_RESULT" ]]; then
        echo "$FULL_FILENAME,$BASENAME,$TREE_RESULT" >> "$CSV_OUTPUT"
    else
        echo "$FULL_FILENAME,$BASENAME,ERROR: No data found" >> "$CSV_OUTPUT"
    fi
done

echo "Results successfully compiled in $CSV_OUTPUT"