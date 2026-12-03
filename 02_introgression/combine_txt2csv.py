#!/usr/bin/env python3
"""
Combine Dsuite Dtrios result files (.txt, one per triad) into a single CSV,
ordered by the triad number in the file name (e.g. 1o12 -> 12).

Usage: python combine_txt2csv.py <results_folder> [output.csv]
Default output: vcfucsc_combined_dsuite.csv
"""
import os
import re
import sys
import pandas as pd

if len(sys.argv) < 2:
    sys.exit("Usage: python combine_txt2csv.py <results_folder> [output.csv]")

input_folder = sys.argv[1]
output_file = sys.argv[2] if len(sys.argv) > 2 else "vcfucsc_combined_dsuite.csv"

# Extract numeric order from filename (e.g., 1o12 -> 12)
def extract_number(filename):
    nums = re.findall(r'\d+', filename)
    return int(nums[-1]) if nums else 0

files = [f for f in os.listdir(input_folder) if f.endswith(".txt")]
files_sorted = sorted(files, key=extract_number)

print("Processing files in order:")
for f in files_sorted:
    print(f)

dfs = []
for f in files_sorted:
    df = pd.read_csv(os.path.join(input_folder, f), sep="\t")
    df["source_file"] = f  # track source file
    dfs.append(df)

combined_df = pd.concat(dfs, ignore_index=True)
combined_df.to_csv(output_file, index=False)

print(f"\nCombined CSV saved to: {output_file}")
