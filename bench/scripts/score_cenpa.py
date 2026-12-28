"""Score cdet calls (and, with --meth, their cores) against CENP-A/CENH3 domains.

usage: python3 -I score_cenpa.py TRUTH_BED PREFIX [--kind cenpa] [--array-kind hor_array] [-v]

Reads PREFIX.centromeres.tsv and, if present, PREFIX.meth.tsv. Per chromosome with a truth domain of --kind:
- hit: the call overlaps the domain (as `cdet eval --calls`);
- array: the call overlaps the chromosome's --array-kind interval (the active array), when the truth has one;
- covers: the call contains the whole domain;
- call_kb / domain_kb: sizes, and the share of the call that is domain (how much a call overshoots);
- core: with PREFIX.meth.tsv, whether the methylation core (20 or 50 kb window) lies inside the domain (any overlap).
Prints one summary line (and one line per chromosome with -v). Lines starting with '#' are skipped,
including the `#mm` provenance line and the header.
"""
import argparse
import collections
import os

ap = argparse.ArgumentParser()
ap.add_argument("truth")
ap.add_argument("prefix")
ap.add_argument("--kind", default="cenpa")
ap.add_argument("--array-kind", default="hor_array")
ap.add_argument("-v", action="store_true")
a = ap.parse_args()

dom, arr = collections.defaultdict(list), collections.defaultdict(list)
for line in open(a.truth):
    f = line.rstrip("\n").split("\t")
    if f[6] == a.kind:
        dom[f[0]].append((int(f[1]), int(f[2])))
    elif f[6] == a.array_kind:
        arr[f[0]].append((int(f[1]), int(f[2])))


def rows(p):
    hdr = None
    for line in open(p):
        if line.startswith("#mm"):
            continue
        if line.startswith("#"):
            hdr = line[1:].rstrip("\n").split("\t")
            continue
        yield dict(zip(hdr, line.rstrip("\n").split("\t")))


def ov(s, e, iv):
    return sum(max(0, min(e, b) - max(s, a)) for a, b in iv)


calls = {}
for r in rows(a.prefix + ".centromeres.tsv"):
    calls[r[next(iter(r))]] = r
meth = {}
if os.path.exists(a.prefix + ".meth.tsv"):
    for r in rows(a.prefix + ".meth.tsv"):
        meth[r["seq"]] = r

n = hit = in_arr = n_arr = covers = core_n = core_in = 0
share = []
for c in sorted(dom):
    n += 1
    iv = dom[c]
    dbp = sum(b - x for x, b in iv)
    r = calls.get(c)
    if not r or r["call"] != "centromere":
        if a.v:
            print(f"{c}\tmiss\tno call")
        continue
    s, e = int(r["start"]), int(r["end"])
    o = ov(s, e, iv)
    h = o > 0
    hit += h
    if arr.get(c):
        n_arr += 1
        in_arr += ov(s, e, arr[c]) > 0
    cv = all(s <= x and b <= e for x, b in iv)
    covers += cv
    share.append(o / (e - s))
    core = "-"
    m = meth.get(c)
    if m and m.get("core_start", "-") not in ("-", ""):
        cs, ce = int(m["core_start"]), int(m["core_end"])
        core_n += 1
        ci = ov(cs, ce, iv) > 0
        core_in += ci
        core = "in" if ci else "out"
    if a.v:
        print(f"{c}\t{'hit' if h else 'miss'}\tcall {s}-{e} ({(e - s) / 1e3:.0f} kb)\tdomain {iv[0][0]}-{iv[-1][1]} "
              f"({dbp / 1e3:.0f} kb)\tcovers={cv}\tdomain_share={o / (e - s):.3f}\tcore={core}\t{r.get('source', '')}")
share.sort()
med = share[len(share) // 2] if share else float("nan")
print(f"{os.path.basename(a.prefix)}\tkind={a.kind}\tchromosomes={n}\thits={hit}\tarray_hits={in_arr}/{n_arr}\t"
      f"covers={covers}\tmedian_domain_share={med:.3f}\tcores_in_domain={core_in}/{core_n}")
