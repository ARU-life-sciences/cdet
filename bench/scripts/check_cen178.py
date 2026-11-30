"""Check that BED intervals are CEN178 arrays: k-mer density at edges and tandem period inside.

usage: check_cen178.py FASTA BED
"""
import subprocess
import sys
from collections import Counter

CEN178 = ("AGTATAAGAACTTAAACCGCAACCGATCTTAAAAGCCTAAGTAGTGTTTCCTTGTTAGAAGACACAAAGCCAAAGACTC"
          "ATATGGACTTTGGCTACACCATGAAAGCTTTGAGAAGCAAGAAGAAGGTTGGTTAGTGTTTTGGAGTCGAATATGACTTG"
          "ATGTCATGTGTATGATTG")
K = 12


def rc(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


KMERS = set()
for s in (CEN178, rc(CEN178)):
    for i in range(len(s) - K + 1):
        KMERS.add(s[i:i + K])


def fetch(fa, chrom, s, e):
    """1-based inclusive region via mmft extract; returns uppercase sequence."""
    out = subprocess.run(["mmft", "extract", fa, f"{chrom}:{s}-{e}"], capture_output=True,
                         text=True, check=True).stdout
    return "".join(l.strip() for l in out.splitlines() if not l.startswith(">")).upper()


def density(seq):
    n = len(seq) - K + 1
    if n <= 0:
        return 0.0
    return sum(seq[i:i + K] in KMERS for i in range(n)) / n


def period(seq, lo=60, hi=420):
    best = []
    for d in range(lo, hi + 1):
        m = sum(1 for i in range(len(seq) - d) if seq[i] == seq[i + d])
        best.append((m / (len(seq) - d), d))
    best.sort(reverse=True)
    return best[:3]


def main():
    fa, bed = sys.argv[1], sys.argv[2]
    lens = dict(l.split("\t")[:2] for l in open(fa + ".fai"))
    for line in open(bed):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        chrom, s, e = f[0], int(f[1]), int(f[2])
        L = int(lens[chrom])
        W = 5000
        # edge profile: 5 kb bins from -20 kb to +20 kb around each edge (BED start s = 0-based)
        prof = []
        for edge in (s, e):
            row = []
            for off in range(-20000, 20000, W):
                a, b = max(1, edge + off + 1), min(L, edge + off + W)
                row.append(f"{density(fetch(fa, chrom, a, b)):.2f}")
            prof.append(" ".join(row))
        # interior: 10 kb bins every ~ (e-s)/20, fraction of bins with density > 0.2
        n = 20
        step = (e - s) // n
        inside = [density(fetch(fa, chrom, s + i * step + 1, s + i * step + 10000)) for i in range(n)]
        frac = sum(x > 0.2 for x in inside) / n
        mid = s + (e - s) // 2
        per = period(fetch(fa, chrom, mid + 1, mid + 4000))
        print(f"{chrom}\t{s}\t{e}\t{e - s}\tinterior_bins_cen178>0.2={frac:.2f}\tmedian_density="
              f"{sorted(inside)[n // 2]:.2f}\tperiod_top3={[(d, round(x, 2)) for x, d in per]}")
        print(f"   start edge (-20..+20 kb, 5 kb bins): {prof[0]}")
        print(f"   end   edge (-20..+20 kb, 5 kb bins): {prof[1]}")


if __name__ == "__main__":
    main()
