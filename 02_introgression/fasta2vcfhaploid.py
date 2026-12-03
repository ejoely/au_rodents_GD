#!/usr/bin/env python3

"""
Convert the SNP FASTA and loci_positions.txt from extract_snps_positions2.py
into a haploid VCF (Dsuite-compatible).

CHROM = locus name, POS = position in the concatenated alignment.
Only biallelic sites are kept. Heterozygous (IUPAC) calls are written as missing.

Usage: python fasta2vcfhaploid.py <input.fasta> <loci_positions.txt> <output.vcf>
"""

import sys

# IUPAC mapping
IUPAC = {
    "A": ["A"], "C": ["C"], "G": ["G"], "T": ["T"],
    "R": ["A", "G"], "Y": ["C", "T"], "S": ["G", "C"],
    "W": ["A", "T"], "K": ["G", "T"], "M": ["A", "C"],
    "N": [], "-": []
}

def read_fasta(file):
    seqs = {}
    with open(file) as f:
        name = None
        seq = []
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(seq)
                name = line[1:]
                seq = []
            else:
                seq.append(line.upper())
        if name:
            seqs[name] = "".join(seq)
    return seqs


def read_loci_positions(file):
    loci = []
    positions = []

    with open(file) as f:
        next(f)  # skip header
        for line in f:
            parts = line.strip().split("\t")
            locus = parts[0]
            concat_pos = int(parts[1])

            loci.append(locus)
            positions.append(concat_pos)

    return loci, positions


def main(fasta, loci_file, output):

    seqs = read_fasta(fasta)
    loci, positions = read_loci_positions(loci_file)

    samples = list(seqs.keys())
    length = len(next(iter(seqs.values())))

    # sanity check
    if length != len(positions):
        raise ValueError(f"FASTA length ({length}) != number of SNPs in loci file ({len(positions)})")

    with open(output, "w") as out:

        # VCF header
        out.write("##fileformat=VCFv4.2\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
        out.write("\t".join(samples) + "\n")

        for i in range(length):

            locus = loci[i]
            pos = positions[i]

            allele_set = set()

            # collect alleles
            for s in samples:
                bases = IUPAC.get(seqs[s][i], [])
                allele_set.update(bases)

            # keep only biallelic SNPs
            if len(allele_set) != 2:
                continue

            alleles = sorted(list(allele_set))
            ref = alleles[0]
            alt = alleles[1]

            allele_index = {ref: "0", alt: "1"}

            genotypes = []

            for s in samples:
                base = seqs[s][i]
                bases = IUPAC.get(base, [])

                if len(bases) == 1:
                    gt = allele_index.get(bases[0], ".")
                else:
                    gt = "."

                genotypes.append(gt)

            # write haploid VCF line (GT = single value)
            out.write(f"{locus}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\tGT\t")
            out.write("\t".join(genotypes) + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python fasta2vcfhaploid.py <input.fasta> <loci_positions.txt> <output.vcf>")
        sys.exit(1)

    main(sys.argv[1], sys.argv[2], sys.argv[3])
