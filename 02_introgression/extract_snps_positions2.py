#!/usr/bin/env python3
"""
Extract SNPs from a concatenated multi-sample FASTA using a NEXUS partition file.
Outputs SNP alignments + a loci file with, for each SNP, its locus, its position
in the concatenated alignment and its number within the locus.

Modified from extract_snps.py by E. Roycroft
(https://github.com/eroycroft/genome_scripts).
"""

import random
import argparse
from Bio import SeqIO
from collections import defaultdict
import re

# IUPAC heterozygous codes
iupac_hetero = {
    'R': {'A','G'}, 'Y': {'C','T'}, 'S': {'G','C'}, 'W': {'A','T'},
    'K': {'G','T'}, 'M': {'A','C'}
}
valid_bases = {'A','C','G','T'}

def parse_args():
    parser = argparse.ArgumentParser(description="Extract SNPs with positional tracking")
    parser.add_argument("--fasta", required=True, help="Concatenated multi-sample FASTA")
    parser.add_argument("--partitions", required=True, help="NEXUS partition file")
    parser.add_argument("--out-prefix", required=True, help="Prefix for output files")
    parser.add_argument("--all-snps", action="store_true", help="Keep all SNPs per locus")
    parser.add_argument("--min-maf", type=int, default=1)
    parser.add_argument("--max-missing", type=float, default=0.2)
    parser.add_argument("--replicates", type=int, default=1)
    parser.add_argument("--seed", type=int)
    return parser.parse_args()

def get_alleles(char):
    if char in valid_bases:
        return {char}
    return iupac_hetero.get(char, set())

def parse_nexus_partitions(nexus_file):
    loci = {}
    with open(nexus_file) as f:
        for line in f:
            line = line.strip()
            if line.lower().startswith("charset"):
                m = re.match(r'charset\s+(\S+)\s*=\s*(\d+)-(\d+);', line, re.IGNORECASE)
                if m:
                    name, start, end = m.groups()
                    loci[name] = (int(start)-1, int(end)-1)
    return loci

def process_locus(seqs, samples, start, end, min_maf, max_missing):
    snps = []
    for i in range(start, end+1):
        col = [seqs[s][i] for s in samples]

        alleles = set()
        missing = 0
        for c in col:
            if c in valid_bases:
                alleles.add(c)
            elif c in iupac_hetero:
                alleles |= iupac_hetero[c]
            else:
                missing += 1

        if len(alleles) != 2:
            continue
        if missing / len(samples) > max_missing:
            continue

        counts = defaultdict(int)
        for c in col:
            for a in get_alleles(c):
                counts[a] += 1

        if len(counts) != 2 or min(counts.values()) < min_maf:
            continue

        snps.append((i, col))
    return snps

def encode_binary(col, alleles):
    allele1, allele2 = sorted(alleles)
    encoded = []
    for c in col:
        if c in ['N','-','X']:
            encoded.append("NA")
        elif c == allele1:
            encoded.append("0")
        elif c == allele2:
            encoded.append("2")
        elif c in iupac_hetero and iupac_hetero[c] == {allele1, allele2}:
            encoded.append("1")
        else:
            encoded.append("NA")
    return encoded

def main():
    args = parse_args()
    if args.seed is not None:
        random.seed(args.seed)

    records = list(SeqIO.parse(args.fasta, "fasta"))
    samples = [r.id for r in records]
    seqs = {r.id: str(r.seq).upper() for r in records}

    loci = parse_nexus_partitions(args.partitions)

    for r in range(1, args.replicates+1):
        nuc_data = defaultdict(list)
        bin_data = defaultdict(list)
        snp_info = []

        for locus_name, (start, end) in loci.items():
            snps = process_locus(seqs, samples, start, end,
                                 args.min_maf, args.max_missing)
            if not snps:
                continue

            chosen = snps if args.all_snps else [random.choice(snps)]

            locus_pos = 0
            for idx, col in chosen:
                locus_pos += 1

                alleles = set()
                for c in col:
                    alleles |= get_alleles(c)
                alleles = sorted(list(alleles))[:2]

                for s, c in zip(samples, col):
                    nuc_data[s].append(c)

                encoded = encode_binary(col, alleles)
                for s, e in zip(samples, encoded):
                    bin_data[s].append(e)

                # store: locus, position in concatenated alignment, SNP number within locus
                snp_info.append((locus_name, idx+1, locus_pos))

        # --- OUTPUTS ---

        # nucleotide fasta
        with open(f"{args.out_prefix}_rep{r}_nucleotides.fasta", "w") as out:
            for s in samples:
                out.write(f">{s}\n{''.join(nuc_data[s])}\n")

        # binary fasta
        with open(f"{args.out_prefix}_rep{r}_binary.fasta", "w") as out:
            for s in samples:
                out.write(f">{s}\n{''.join(bin_data[s])}\n")

        # loci file with positions
        with open(f"{args.out_prefix}_rep{r}_loci_positions.txt", "w") as out:
            out.write("locus\tconcat_pos\tlocus_pos\n")
            for locus, gpos, lpos in snp_info:
                out.write(f"{locus}\t{gpos}\t{lpos}\n")

        # csv
        with open(f"{args.out_prefix}_rep{r}_binary.csv", "w") as out:
            header = ["sample"] + [f"{l}_{p}" for l,_,p in snp_info]
            out.write(",".join(header) + "\n")
            for s in samples:
                out.write(",".join([s] + bin_data[s]) + "\n")

if __name__ == "__main__":
    main()
