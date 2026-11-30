#!/usr/bin/env python3
"""Score cdet arrays against a truth BED.

usage: score_arrays.py TRUTH.bed ARRAYS.tsv KIND [--family F|auto] [--precision-kinds k1,k2]

For each truth interval of KIND: bp covered by arrays of the chosen family
(auto: the family covering most truth bp), bp of that family flagged as HOR,
and the family's best-covering HOR multiplicity. Then totals, and precision:
the share of the family's bp inside truth intervals of --precision-kinds
(default KIND).
"""
import argparse
import sys
from collections import Counter, defaultdict


def ov(a, b, c, d):
    return max(0, min(b, d) - max(a, c))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("truth")
    ap.add_argument("arrays")
    ap.add_argument("kind")
    ap.add_argument("--family", default="auto")
    ap.add_argument("--precision-kinds", default=None)
    ap.add_argument("-q", "--quiet", action="store_true", help="totals only")
    a = ap.parse_args()

    truth = [l.rstrip("\n").split("\t") for l in open(a.truth) if l.strip()]
    arrs = [l.rstrip("\n").split("\t") for l in open(a.arrays) if not l.startswith("#")]
    by = defaultdict(list)
    for r in arrs:
        by[r[0]].append((int(r[1]), int(r[2]), r))
    tr = [(t[0], int(t[1]), int(t[2]), t[3]) for t in truth if t[6] == a.kind]
    if not tr:
        sys.exit(f"no truth intervals of kind {a.kind}")

    fam = a.family
    if fam == "auto":
        c = Counter()
        for chrom, s, e, _ in tr:
            for x, y, r in by[chrom]:
                c[r[5]] += ov(s, e, x, y)
        fam = c.most_common(1)[0][0] if c else "-"

    tot = cov = horbp = 0
    for chrom, s, e, name in tr:
        hits = [(x, y, r) for x, y, r in by[chrom] if r[5] == fam and ov(s, e, x, y) > 0]
        f = sum(ov(s, e, x, y) for x, y, _ in hits)
        h = sum(ov(s, e, x, y) for x, y, r in hits if r[12] != "0")
        mult = Counter()
        for x, y, r in hits:
            if r[12] != "0":
                mult[f"{r[12]}x{r[13]}"] += ov(s, e, x, y)
        tot += e - s
        cov += f
        horbp += h
        if not a.quiet:
            top = mult.most_common(1)[0][0] if mult else "-"
            print(f"{chrom}\t{s}\t{e}\t{name}\t{e - s}\t{f / (e - s):.3f}\t{h / (e - s):.3f}\t{top}")

    pk = set((a.precision_kinds or a.kind).split(","))
    pt = defaultdict(list)
    for t in truth:
        if t[6] in pk:
            pt[t[0]].append((int(t[1]), int(t[2])))
    fbp = inside = 0
    for r in arrs:
        if r[5] != fam:
            continue
        x, y = int(r[1]), int(r[2])
        fbp += y - x
        inside += sum(ov(x, y, s, e) for s, e in pt[r[0]])
    print(
        f"# kind={a.kind} family={fam} intervals={len(tr)} truth_bp={tot} "
        f"recall_bp={cov / tot:.4f} hor_bp={horbp / tot:.4f} "
        f"family_bp={fbp} precision={inside / fbp if fbp else 0:.4f} (vs {','.join(sorted(pk))})"
    )


if __name__ == "__main__":
    main()
