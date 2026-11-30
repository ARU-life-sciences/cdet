#!/usr/bin/env python3
"""Score cdet centromere calls against truth intervals.

usage: score_calls.py TRUTH.bed CENTROMERES.tsv KIND[,KIND...]

Per chromosome with truth: hit if the call overlaps any truth interval of
the kinds; bp Jaccard between the call and the union of truth intervals on
that chromosome; distance when missed. Then totals.
"""
import sys
from collections import defaultdict


def main():
    truth_path, calls_path, kinds = sys.argv[1], sys.argv[2], set(sys.argv[3].split(","))
    tr = defaultdict(list)
    for l in open(truth_path):
        t = l.rstrip("\n").split("\t")
        if len(t) >= 7 and t[6] in kinds:
            tr[t[0]].append((int(t[1]), int(t[2]), t[3]))
    calls = {}
    for l in open(calls_path):
        if l.startswith("#"):
            continue
        c = l.rstrip("\n").split("\t")
        calls[c[0]] = c
    hits = n = 0
    jac = []
    for chrom in sorted(tr, key=lambda x: (len(x), x)):
        iv = sorted(tr[chrom])
        n += 1
        c = calls.get(chrom)
        if not c or c[2] != "centromere":
            print(f"{chrom}\tMISS\tno call ({c[2] if c else 'absent'})")
            jac.append(0.0)
            continue
        s, e = int(c[3]), int(c[4])
        ov = sum(max(0, min(e, y) - max(s, x)) for x, y, _ in iv)
        tbp = sum(y - x for x, y, _ in iv)
        j = ov / (tbp + (e - s) - ov)
        jac.append(j)
        if ov > 0:
            hits += 1
            print(f"{chrom}\thit\tjaccard={j:.3f}\tcall={s}-{e}\ttruth={iv[0][0]}-{iv[-1][1]}\tconf={c[12]}")
        else:
            d = min(min(abs(s - y), abs(x - e)) for x, y, _ in iv)
            print(f"{chrom}\tMISS\tcall={s}-{e} {d} bp from truth\tconf={c[12]}")
    print(f"# kinds={','.join(sorted(kinds))} chromosomes={n} hits={hits} recall={hits / n:.3f} mean_jaccard={sum(jac) / n:.3f}")


if __name__ == "__main__":
    main()
