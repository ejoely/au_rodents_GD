#!/usr/bin/env python3
"""
Allele-frequency ABBA and BABA values per site from a VCF of one triad
(output of fasta2vcfhaploid.py), used as input for dstat_subsampling.R.

The first four samples in the VCF are used, in order: P1, P2, P3, outgroup.
Only sites with ABBA > 0 or BABA > 0 are written.

Output columns: species (P1:P2:P3:outgroup), locus, pos, abba, baba

Usage: python calc_dstat_mod_AF2.py --vcf triad.vcf --out triad.csv
"""
import argparse
import re

def parse_args():
    parser = argparse.ArgumentParser(
        description="Quantitative ABBA/BABA from VCF (uses first 4 samples in order)")
    parser.add_argument('--vcf', required=True)
    parser.add_argument('--out', required=True)
    return parser.parse_args()

def parse_genotype(gt_str, ref, alt):
    alleles = re.split('[|/]', gt_str)
    allele_map = [ref, alt]
    try:
        return [allele_map[int(a)] for a in alleles]
    except:
        return []

def main():
    args = parse_args()

    with open(args.vcf) as f, open(args.out, 'w') as out:
        out.write("species,locus,pos,abba,baba\n")

        for line in f:
            if line.startswith("##"):
                continue

            if line.startswith("#CHROM"):
                header = line.strip().split('\t')
                samples = header[9:]

                if len(samples) < 4:
                    raise ValueError("Need at least 4 samples")

                quartet = samples[:4]
                indices = [header.index(sp) for sp in quartet]
                name = ":".join(quartet)
                continue

            d = line.strip().split('\t')
            chrom, pos = d[0], d[1]
            ref, alt = d[3], d[4]

            genos = [parse_genotype(d[i], ref, alt) for i in indices]

            if any(len(g) == 0 for g in genos):
                continue

            # Biallelic check
            nuc = [a for g in genos for a in g]
            if len(set(nuc)) != 2:
                continue

            # Outgroup = 4th sample
            out_allele = genos[3][0]
            der = [x for x in set(nuc) if x != out_allele][0]

            freqs = [g.count(der)/len(g) for g in genos]

            abba = (1-freqs[0])*freqs[1]*freqs[2]*(1-freqs[3])
            baba = freqs[0]*(1-freqs[1])*freqs[2]*(1-freqs[3])

            if abba > 0 or baba > 0:
                out.write(f"{name},{chrom},{pos},{abba},{baba}\n")

if __name__ == "__main__":
    main()
