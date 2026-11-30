#!/usr/bin/env python3
"""Exploratory per-family features from cdet arrays (for designing the caller).

usage: family_features.py ARRAYS.tsv FASTA.fai_or_lengths.tsv [top_n]

Chromosomes = sequences >= 1 Mb. Loci = same-family arrays on one sequence
merged across gaps <= 100 kb. Prints, per family (largest first):
bp, chromosomes carrying a major locus (>= 20 kb) / all chromosomes,
concentration (mean share of the family's bp per chromosome in its largest
locus), loci per carrying chromosome, end share (bp within 3% of an end),
median major-locus size.
"""
import sys
from collections import defaultdict

GAP = 100_000
MAJOR = 20_000


def main():
    arrays, lens_path = sys.argv[1], sys.argv[2]
    top = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    lens = {}
    for l in open(lens_path):
        f = l.rstrip("\n").split("\t")
        lens[f[0]] = int(f[1])
    chroms = {c for c, n in lens.items() if n >= 1_000_000}
    rows = [l.rstrip("\n").split("\t") for l in open(arrays) if not l.startswith("#")]
    fam = defaultdict(lambda: defaultdict(list))
    cons = {}
    for r in rows:
        fam[r[5]][r[0]].append((int(r[1]), int(r[2])))
        cons[r[5]] = r[8]
    out = []
    for f, per in fam.items():
        tot = sum(e - s for iv in per.values() for s, e in iv)
        conc, nloci, majors, endbp, carrying = [], [], [], 0, 0
        for c, iv in per.items():
            if c not in chroms:
                continue
            iv.sort()
            loci = []
            for s, e in iv:
                if loci and s - loci[-1][1] <= GAP:
                    loci[-1][1] = max(loci[-1][1], e)
                    loci[-1][2] += e - s
                else:
                    loci.append([s, e, e - s])
            cbp = sum(x[2] for x in loci)
            big = max(loci, key=lambda x: x[2])
            n = lens[c]
            endbp += sum(min(e, int(0.03 * n)) - s for s, e in iv if s < 0.03 * n)
            endbp += sum(e - max(s, int(0.97 * n)) for s, e in iv if e > 0.97 * n)
            if big[2] >= MAJOR:
                carrying += 1
                conc.append(big[2] / cbp)
                nloci.append(sum(1 for x in loci if x[2] >= MAJOR))
                majors.append(big[2])
        chbp = sum(e - s for c, iv in per.items() if c in chroms for s, e in iv)
        out.append((tot, f, cons[f], carrying, len(chroms),
                    sum(conc) / len(conc) if conc else 0,
                    sum(nloci) / len(nloci) if nloci else 0,
                    endbp / chbp if chbp else 0,
                    sorted(majors)[len(majors) // 2] if majors else 0))
    out.sort(reverse=True)
    print("family\tcons\tbp\tcarry/chroms\tconc\tloci/chr\tend\tmedian_major")
    for t in out[:top]:
        print(f"{t[1]}\t{t[2]}\t{t[0]}\t{t[3]}/{t[4]}\t{t[5]:.2f}\t{t[6]:.1f}\t{t[7]:.2f}\t{t[8]}")


if __name__ == "__main__":
    main()
