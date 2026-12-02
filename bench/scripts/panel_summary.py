#!/usr/bin/env python3
"""Summarise a panel run: one row per genome from OUT/<id>.genome.tsv and
OUT/<id>.centromeres.tsv (plus the Hi-C line of OUT/<id>.log if present).

usage: panel_summary.py PANEL.tsv OUT_DIR > results.tsv
"""
import csv
import re
import sys


def main():
    panel, out = sys.argv[1], sys.argv[2]
    rows = list(csv.DictReader(open(panel), delimiter="\t"))
    cols = ["id", "species", "group", "class", "confidence", "called", "chromosomes", "satellite_class",
            "cen_family_len", "hic_contacts", "hic_satellite_call_OE", "hic_predicted_OE", "hic_end_OE",
            "hic_held_out_OE", "hic_random_OE", "hic_held_out_at_ends", "hic_informative",
            "repeat_kmers_chosen", "repeat_agreement", "repeat_at_ends", "repeat_informative", "hic_repeat_call_OE",
            "repeat_decision", "sources"]
    print("\t".join(cols))
    for r in rows:
        g, fams = {}, []
        try:
            for l in open(f"{out}/{r['id']}.genome.tsv"):
                f = l.rstrip("\n").split("\t")
                if l.startswith("#"):
                    continue
                if len(f) == 2:
                    g[f[0]] = f[1]
                elif len(f) >= 9 and f[0].startswith("F"):
                    fams.append(f)
        except FileNotFoundError:
            print("\t".join([r["id"], r["species"], r["group"], "MISSING"] + ["."] * (len(cols) - 4)))
            continue
        srcs = {}
        for l in open(f"{out}/{r['id']}.centromeres.tsv"):
            if l.startswith("#"):
                continue
            f = l.rstrip("\n").split("\t")
            srcs[f[13]] = srcs.get(f[13], 0) + 1
        cf, clen = g.get("centromeric_families", "-"), "-"
        if cf != "-":
            for f in fams:
                if f[0] == cf.split(",")[0]:
                    clen = f[1]
        contacts = g.get("hic_contacts", ".").split(" ")[0]
        m = re.match(r"([\d.]+) \(sd [\d.]+, \d+ splits; random interior bins ([\d.]+); (\d+)% ", g.get("hic_held_out_enrichment", ""))
        held, rnd, at_ends = (m.group(1), m.group(2), m.group(3) + "%") if m else (".", ".", ".")
        informative = g.get("hic_informative", ".").split(" ")[0]
        rm = re.match(r"(\d+) k-mers chosen per split; agreement on one place ([\d.]+) \(other k-mers ([\d.]+)\); (\d+)% of places at ends",
                      g.get("repeat_held_out", ""))
        rchosen, ragree, rends = (rm.group(1), f"{rm.group(2)} vs {rm.group(3)}", rm.group(4) + "%") if rm else (".", ".", ".")
        rinf = g.get("repeat_informative", ".").split(" ")[0]
        rdec = g.get("repeat_decision", ".")
        print("\t".join([r["id"], r["species"], r["group"], g.get("class", ""), g.get("confidence", ""),
                         g.get("called", ""), g.get("chromosomes", ""), g.get("satellite_class", ""), clen, contacts,
                         g.get("hic_satellite_call_enrichment", "."), g.get("hic_predicted_enrichment", "."),
                         g.get("hic_end_enrichment", "."), held, rnd, at_ends, informative,
                         rchosen, ragree, rends, rinf, g.get("hic_repeat_call_enrichment", "."), rdec,
                         ",".join(f"{k}:{v}" for k, v in sorted(srcs.items()))]))


if __name__ == "__main__":
    main()
