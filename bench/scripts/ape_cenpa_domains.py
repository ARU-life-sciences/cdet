"""CENP-A truth for the five T2T apes on the Eichler lab's frozen repaired assemblies (primary haplotype per chromosome).

usage: python3 -I build_truth.py SPECIES REPAIRED_PREFIX PRIMARY_PREFIX OUT_BED OUT_TSV

Per chromosome, inside the lab's centromeric region:
- cenpa: the CENP-A domain from DiMeLo-seq (CENP-A minus no-antibody 6mA, 5 kb bins): the maximum-sum run of
  (signal - T), T = the region's median + 1.5, searched within the SF array +- 100 kb (on chimpanzee chr10 the
  region's strongest DiMeLo run lies 0.4 Mb outside the array, with weak CUT&RUN and no CDR). Independent of CpG methylation, so it can score 5mC-based cores.
- cdr: the CDR-Finder v1.3 cluster (CDRs chained across gaps <= 500 kb) with the highest DiMeLo mean (methylation-based).
- hor_array: the lab's SF array on the chromosome (the active alpha HOR array).
Checks reported per chromosome: DiMeLo and CUT&RUN (minQ1, CENP-A/IgG) mean inside the domain against the rest of the
region, and overlap of the DiMeLo domain with the CDR cluster. A domain is `cenpa` when DiMeLo inside - outside >= 1
and the domain overlaps a CDR or CUT&RUN inside >= 1.5x outside; otherwise `cenpa_weak` (not scored by default).
"""
import sys, collections, statistics
s, rep, pri, out_bed, out_tsv = sys.argv[1:6]
E = "/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/truth_downloads/primates/eichler"
W = "/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/apes_cenpa/data"
chroms = [l.split("\t")[0] for l in open(f"/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/assemblies/primates/{pri}.fasta.gz.fai")]
def bed(p):
    d = collections.defaultdict(list)
    for l in open(p):
        f = l.rstrip("\n").split("\t"); d[f[0]].append((int(f[1]), int(f[2])))
    return d
def bg(p):
    d = collections.defaultdict(list)
    for l in open(p):
        c, a, b, v = l.split(); d[c].append((int(a), int(b), float(v)))
    return d
reg = bed(f"{E}/{rep}.centromeric_regions.bed"); sf = bed(f"{E}/{rep}_SF_arrays.bed"); cdr = bed(f"{W}/{s}.cdr.bed")
cr = bg(f"{W}/{s}.cutnrun_minQ1.bg"); dm = bg(f"{E}/{s}_CENP-A_DiMeLo-seq_5kbp.bedgraph")
def inside(d, c, lo, hi): return [x for a, b, x in d.get(c, []) if a >= lo and b <= hi]
def mean(v): return sum(v) / len(v) if v else float("nan")
def outside(d, c, lo, hi, a0, b0): return [x for a, b, x in d.get(c, []) if a >= lo and b <= hi and (b <= a0 or a >= b0)]
def ov(a, b, c, d): return max(0, min(b, d) - max(a, c))
bedrows, tsv = [], []
for c in chroms:
    if c not in reg:
        continue
    lo, hi = reg[c][0]
    v = sorted((a, b, x) for a, b, x in dm.get(c, []) if a >= lo and b <= hi)
    med = statistics.median(x for _, _, x in v) if v else 0
    if sf.get(c):
        h0, h1 = min(a for a, _ in sf[c]) - 100_000, max(b for _, b in sf[c]) + 100_000
        v = [t for t in v if t[0] >= h0 and t[1] <= h1]
    T = med + 1.5
    best, cur, cs, dom = 0, 0, None, None
    for a, b, x in v:
        if cur <= 0: cur, cs = 0, a
        cur += x - T
        if cur > best: best, dom = cur, (cs, b)
    cl = []
    for a, b in sorted(cdr.get(c, [])):
        if cl and a - cl[-1][1] <= 500_000: cl[-1][1] = max(cl[-1][1], b); cl[-1][2] += 1
        else: cl.append([a, b, 1])
    cl.sort(key=lambda k: -mean(inside(dm, c, k[0], k[1])) if inside(dm, c, k[0], k[1]) else 0)
    cdr1 = cl[0] if cl else None
    row = dict(chrom=c, region=f"{lo}-{hi}", dimelo_median=round(med, 2))
    if dom:
        a, b = dom
        di, do = mean(inside(dm, c, a, b)), mean(outside(dm, c, lo, hi, a, b))
        ci, co = mean(inside(cr, c, a, b)), mean(outside(cr, c, lo, hi, a, b))
        jc = ov(a, b, cdr1[0], cdr1[1]) / (b - a + cdr1[1] - cdr1[0] - ov(a, b, cdr1[0], cdr1[1])) if cdr1 else 0
        strong = di - do >= 1 and (jc > 0 or ci >= 1.5 * co)
        kind = "cenpa" if strong else "cenpa_weak"
        bedrows.append((c, a, b, f"{c}_cenpa", kind))
        row.update(cenpa=f"{a}-{b}", cenpa_kb=round((b - a) / 1e3), kind=kind, dimelo_in=round(di, 2), dimelo_out=round(do, 2),
                   cutnrun_in=round(ci, 2), cutnrun_out=round(co, 2), cdr_jaccard=round(jc, 2))
    else:
        row.update(kind="none")
    if cdr1:
        bedrows.append((c, cdr1[0], cdr1[1], f"{c}_cdr{cdr1[2]}", "cdr"))
        row.update(cdr=f"{cdr1[0]}-{cdr1[1]}", cdr_n=cdr1[2], other_cdr_clusters=";".join(f"{k[0]}-{k[1]}" for k in cl[1:]) or "-")
    for a, b in sf.get(c, []):
        bedrows.append((c, a, b, f"{c}_hor", "hor_array"))
        row.update(hor_array=f"{a}-{b}", cenpa_in_hor=bool(dom and ov(dom[0], dom[1], a, b) > 0))
    tsv.append(row)
with open(out_bed, "w") as f:
    for c, a, b, n, k in sorted(bedrows, key=lambda r: (r[0], r[1])):
        f.write(f"{c}\t{a}\t{b}\t{n}\t0\t.\t{k}\n")
keys = list(dict.fromkeys(k for r in tsv for k in r))
with open(out_tsv, "w") as f:
    f.write("\t".join(keys) + "\n")
    for r in tsv: f.write("\t".join(str(r.get(k, "-")) for k in keys) + "\n")
n = len(tsv); k = collections.Counter(r["kind"] for r in tsv)
print(f"{s}: {n} chromosomes; {dict(k)}; DiMeLo domain overlaps CDR cluster on {sum(1 for r in tsv if r.get('cdr_jaccard', 0) > 0)}; "
      f"inside HOR array {sum(1 for r in tsv if r.get('cenpa_in_hor'))}; domain kb median {statistics.median(r['cenpa_kb'] for r in tsv if 'cenpa_kb' in r)}")
for r in tsv:
    if r["kind"] != "cenpa" or r.get("cdr_jaccard", 0) == 0:
        print("  ", {k_: r.get(k_) for k_ in ("chrom", "kind", "cenpa", "cenpa_kb", "dimelo_in", "dimelo_out", "cutnrun_in", "cutnrun_out", "cdr", "cdr_jaccard", "hor_array")})
