"""Build bench/truth/*.bed (BED6 + kind) from bench/truth_raw and validate against assembly .fai files.

usage: build_truth.py BENCH_DIR ASSEMBLY_DIR ARA_FAI
"""
import gzip
import re
import sys
from pathlib import Path

import pandas as pd

BENCH, ASM, ARA_FAI = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
RAW, OUT = BENCH / "truth_raw", BENCH / "truth"
OUT.mkdir(exist_ok=True)


def fai(path):
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(path)}


def natural(chrom):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", chrom)]


def write(name, rows, fai_path, order=None):
    """rows: (chrom, start0, end, name, kind). Validates names and bounds, writes sorted BED6+kind."""
    lens = fai(fai_path)
    bad = []
    for c, s, e, n, k in rows:
        if c not in lens:
            bad.append(f"{n}: chrom {c} not in FASTA")
        elif not (0 <= s < e <= lens[c]):
            bad.append(f"{n}: {c}:{s}-{e} outside 0..{lens[c]}")
    if bad:
        raise SystemExit(f"{name}: " + "; ".join(bad))
    rank = {c: i for i, c in enumerate(order or lens)}
    rows = sorted(rows, key=lambda r: (rank[r[0]], r[1], r[2]))
    with open(OUT / f"{name}.bed", "w") as fh:
        for c, s, e, n, k in rows:
            fh.write(f"{c}\t{s}\t{e}\t{n}\t0\t.\t{k}\n")
    kinds = pd.Series([r[4] for r in rows]).value_counts().to_dict()
    print(f"{name}: {len(rows)} rows on {len({r[0] for r in rows})} seqs, kinds {kinds}")


# --- Arabidopsis Kew-1 on ddAraThal4.1 (Wlodzimierz 2023 Supp Table 3) -------------------------
# Paper names Chr1-5 -> INSDC OW119596.1-OW119600.1 (ToL name_mapping: SUPER_1-5 = chromosomes 1-5;
# the paper's Kew-1 scaffold length 136,757,799 = sum of these five).
d = pd.read_excel(RAW / "wlodzimierz2023_nature_arabidopsis_S3_cen178_arrays.xlsx")
k = d[d["Accession"] == "Kew-1"]
ara_map = {f"Chr{i}": f"OW{119595 + i}.1" for i in range(1, 6)}
rows = []
for _, r in k.iterrows():
    n_reg = (k["chr"] == r["chr"]).sum()
    name = f"CEN{r['chr'][3:]}" + (f"_{int(r['region'])}" if n_reg > 1 else "")
    assert int(r["end"]) - int(r["start"]) == int(r["width"])
    # Table coordinates come from TRASH (R, 1-based inclusive); BED start = start - 1.
    # Kew-1 CEN2 in the table sits 35,040 bp (start) / 35,086 bp (end) before the CEN178 array edges
    # in ddAraThal4.1 (curated primary = release sequence), so shift it by the mean, +35,063 bp.
    shift = 35063 if r["chr"] == "Chr2" else 0
    rows.append((ara_map[r["chr"]], int(r["start"]) - 1 + shift, int(r["end"]) + shift, name, "array"))
write("ddAraThal4.1", rows, ARA_FAI)

# --- CHM13 v2.0 censat v2.1 ---------------------------------------------------------------------
rows = []
for line in open(RAW / "chm13v2.0_censat_v2.1.bed"):
    f = line.rstrip("\n").split("\t")
    c, s, e, n = f[0], int(f[1]), int(f[2]), f[3]
    cls = re.match(r"([A-Za-z0-9]+?)_", n).group(1)
    inner = re.search(r"\((.*)\)$", n)
    live = cls == "hor" and inner and all(x.endswith("L") for x in inner.group(1).split(","))
    kind = "active_hor" if live else "censat_" + ("other" if cls == "censat" else cls)
    rows.append((c, s, e, n, kind))
write("chm13v2.0", rows, ASM / "chm13v2.0.fa.gz.fai")

# --- S. cerevisiae R64 point centromeres (SGD features, 1-based inclusive) ------------------------
rep = [l.rstrip("\n").split("\t") for l in open(ASM / "sacCer_R64.assembly_report.txt") if not l.startswith("#")]
roman = {r[0]: r[6] for r in rep}
romans = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]
rows = []
for line in open(RAW / "scerevisiae_SGD_features.tab"):
    f = line.rstrip("\n").split("\t")
    if len(f) < 11 or f[1] != "centromere":
        continue
    a, b = int(f[9]), int(f[10])
    rows.append((roman[romans[int(f[8]) - 1]], min(a, b) - 1, max(a, b), f[3], "point"))
write("sacCer_R64", rows, ASM / "sacCer_R64.fa.gz.fai")

# --- S. pombe regional centromeres (PomBase GFF3, 1-based inclusive) -----------------------------
kinds = {"regional_centromere": "regional", "regional_centromere_central_core": "core",
         "regional_centromere_inner_repeat_region": "imr"}
rows = []
with gzip.open(RAW / "spombe_pombase.gff3.gz", "rt") as fh:
    for line in fh:
        f = line.split("\t")
        if len(f) > 8 and f[2] in kinds:
            ident = re.search(r"ID=([^;\n]+)", f[8]).group(1)
            rows.append((f[0], int(f[3]) - 1, int(f[4]), ident, kinds[f[2]]))
write("spombe_ASM294v2", rows, ASM / "spombe_ASM294v2.fa.gz.fai")

# --- C. albicans SC5314 A22, both haplotypes (CGD chromosomal_feature, 1-based inclusive) --------
rows = []
for line in open(RAW / "calbicans_A22_chromosomal_feature.tab"):
    if line.startswith("!"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) > 6 and f[3] == "centromere":
        a, b = int(f[5]), int(f[6])
        hap = re.match(r"Ca22chr(\w+?)([AB])_", f[4])
        rows.append((f[4], min(a, b) - 1, max(a, b), f"CEN{hap.group(1)}{hap.group(2)}", "cenh3"))
write("calb_A22", rows, ASM / "calb_A22.fa.gz.fai")

# --- Maize Mo17 T2T: CentC arrays (Supp Table 8) + CENH3 domains (Supp Table 11), 0-based --------
rep = [l.rstrip("\n").split("\t") for l in open(ASM / "mo17_t2t.assembly_report.txt") if not l.startswith("#")]
mo_map = {r[0]: r[4] for r in rep}
x = pd.ExcelFile(RAW / "mo17_t2t_natgenet2023_supp_cenh3_centc.xlsx")
rows = []
t8 = pd.read_excel(x, "8", header=None, skiprows=3).iloc[:, :5].dropna()
for _, r in t8.iterrows():
    s, e = int(r[2]), int(r[3])
    assert e - s == int(r[4])
    rows.append((mo_map[r[1]], s, e, f"CentC_{int(r[0])}", "array"))
t11 = pd.read_excel(x, "11", header=None, skiprows=3).iloc[:, :4].dropna()
for _, r in t11.iterrows():
    s, e = int(r[1]), int(r[2])
    assert e - s == int(r[3])
    rows.append((mo_map[r[0]], s, e, f"CEN{r[0][3:]}", "cenh3"))
write("mo17_t2t", rows, ASM / "mo17_t2t.fa.gz.fai")

# --- CAP atlas TE centromeres on ToL assemblies (193centromeres repo *_cent.coord, SUPER_N names) --
# Regions drawn by the atlas authors (rounded to 1 kb); mapped to INSDC names via ToL name_mapping.
import subprocess
cap = pd.read_csv(RAW / "cap_atlas_te_centromere_coords.tsv", sep="\t")
for tolid, out in (("drGeuUrba1", "drGeuUrba1.1"), ("drAilAlti1", "drAilAlti1.1")):
    fa = Path(subprocess.run(["tol", "-f", tolid], capture_output=True, text=True, check=True).stdout.strip())
    nm = {l.split("\t")[1]: l.split("\t")[0] for l in open(fa.parent / fa.name.replace(".fa.gz", ".name_mapping.tsv"))}
    rows = [(nm[r.chrom], int(r.start), int(r.end), f"{r.chrom}_cen", "cen_region")
            for r in cap[cap.genome == tolid].itertuples()]
    write(out, rows, Path(str(fa) + ".fai"))

# --- Luzula sylvatica lpLuzSylv1.1: CENH3 units re-called from ENA ChIP reads (authors' assembly unobtainable) --
# luzula/recall_cenh3.sh on Lustre: SRR29833401 (CENH3) vs SRR29833397 (A-beads no-antibody control),
# bowtie2 --very-sensitive-local, MACS3 broad + epic2 consensus (each merged at 50 kb), units merged at 150 kb.
fa = Path(subprocess.run(["tol", "-f", "lpLuzSylv1"], capture_output=True, text=True, check=True).stdout.strip())
rows = []
for i, line in enumerate(open(RAW / "luzula_cenh3_units_recalled_lpLuzSylv1.1.bed"), 1):
    c, s, e = line.split("\t")[:3]
    rows.append((c, int(s), int(e), f"cenh3_unit_{i}", "cenh3"))
write("lpLuzSylv1.1", rows, Path(str(fa) + ".fai"))

# --- Einkorn TA299 / TA10622: CENH3 centromeres (Ahmed et al. 2023 Nature, Supp Table 6, in the SI PDF) --------
# Boundaries in Mb at 100 kb resolution on the authors' assemblies, = NCBI GCA_057428605.1 / GCA_057380995.1
# (all chromosome lengths equal the window ends of Supp Table 7). chrNA_<acc> -> CM accession via assembly report.
t6 = pd.read_csv(RAW / "ahmed2023_einkorn_supp_table6_cenh3_centromeres.tsv", sep="\t")
for acc in ("TA299", "TA10622"):
    rep = [l.rstrip("\n").split("\t") for l in open(ASM / f"einkorn_{acc}.assembly_report.txt") if not l.startswith("#")]
    ek_map = {r[0]: r[4] for r in rep}
    rows = [(ek_map[f"{r.chromosome}_{acc}"], round(r.start_mb * 1e6), round(r.end_mb * 1e6), f"CEN{r.chromosome[3:]}", "cenh3")
            for r in t6[t6.accession == acc].itertuples()]
    write(f"einkorn_{acc}", rows, ASM / f"einkorn_{acc}.fa.gz.fai")

# --- Donkey EquAss-T2T_v2 (RefSeq GCF_041296235.1): CENP-A domains RE-CALLED from SRA ChIP/input reads --------
# Li et al. 2026 Cell Genomics give no centromere coordinates. donkey_cenpa/ on Lustre (map_cenpa.sh, call_domains.py)
# maps the CENP-A ChIP and input of donkeys A-D (PRJNA385275, PRJNA1354467) with minimap2 -x sr; one domain per
# chromosome and individual; the row spans the individuals' domains. Name = EAS<n>_<satfree|sat_FAMILY>.
dk = pd.read_csv(RAW / "donkey_cenpa_domains_recalled_EquAss-T2T_v2.tsv", sep="\t")
rows = [(r.chrom, int(r.start), int(r.end), r.name, "cenh3") for r in dk.itertuples()]
write("donkey_t2t", rows, ASM / "donkey_t2t.fa.gz.fai")

# --- Horse T2T-horse1.0 (GCA_052818215.1): CENP-A domains RE-CALLED as for the donkey (horses D and S) --------
hs = pd.read_csv(RAW / "horse_cenpa_domains_recalled_T2T-horse1.0.tsv", sep="\t")
rows = [(r.chrom, int(r.start), int(r.end), r.name, "cenh3") for r in hs.itertuples()]
write("horse_t2t", rows, ASM / "horse_t2t.fa.gz.fai")

# --- Seven A. thaliana accessions: CENH3 domains RE-CALLED from ENA ChIP/input reads (held out) ----------------
# arabidopsis_cenh3/ on Lustre (map_cenh3.sh, call_domains.py with K = 2): the first 10M pairs of each CENH3 ChIP and
# input (PRJEB54889, Wlodzimierz et al. 2023; PRJEB94185, Genetics 2026) mapped with minimap2 -x sr to the accession's
# own GenBank assembly; one domain per chromosome from all reads (MAPQ >= 0), 10 kb bins. Name = <acc>_Chr<n>_cenh3.
at = pd.read_csv(RAW / "arabidopsis_cenh3_domains_recalled_PRJEB54889_PRJEB94185.tsv", sep="\t")
for acc, g in at.groupby("accession", sort=False):
    rows = [(r.chrom, int(r.start), int(r.end), f"{acc}_Chr{r.chr}_cenh3", "cenh3") for r in g.itertuples()]
    write(f"ath_{acc}", rows, ASM / "arabidopsis" / f"{acc}.fa.gz.fai")

# --- Five T2T apes, Eichler lab frozen repaired assemblies: CENP-A domains from DiMeLo-seq --------------------
# scripts/ape_cenpa_domains.py (one row per chromosome, the primary assembly's haplotype) on the lab's DiMeLo-seq
# 5 kb bedGraph, CUT&RUN (CENP-A/IgG, minQ1), CDR-Finder v1.3 calls and SF (active HOR) arrays; see SOURCES.md.
# The repaired assemblies (<asm>.rep.fa.gz, scripts/fetch_ape_repaired.sh) have the primary's chromosome names.
# Per chromosome: the DiMeLo domain (kind cenpa, or cenpa_weak if DiMeLo or CUT&RUN/CDR do not confirm it; none
# are weak), the CDR cluster with the highest DiMeLo mean (cdr), and the SF array (hor_array).
ap = pd.read_csv(RAW / "apes_cenpa_domains_t2t_primates_repaired.tsv", sep="\t", dtype=str)
for asm, g in ap.groupby("assembly", sort=False):
    rows = []
    for r in g.itertuples():
        s, e = map(int, r.cenpa.split("-"))
        rows.append((r.chrom, s, e, f"{r.chrom}_cenpa", r.kind))
        s, e = map(int, r.cdr.split("-"))
        rows.append((r.chrom, s, e, f"{r.chrom}_cdr{r.cdr_n}", "cdr"))
        s, e = map(int, r.hor_array.split("-"))
        rows.append((r.chrom, s, e, f"{r.chrom}_hor", "hor_array"))
    write(asm, rows, ASM / "primates" / f"{asm.removesuffix('_rep')}.rep.fa.gz.fai")

# --- Six T2T apes, primary assemblies (T2T-Primates v2.0, siamang v2.1): CenSat v2.0 annotation ---------
# GenomeArk <asm>_CenSat_v2.0.bb (CC0) converted with kentUtils bigBedToBed; BED9, both haplotypes, 0-based.
# The active alpha-satellite array of each chromosome is named active_hor(...) (colour 153,0,0); every other
# class becomes censat_<class> as for CHM13 ('/' and ',' -> '_'; the 32 bp StSat caps of Pan and Gorilla are
# censat_subTerm, the siamang's subterminal alpha censat_subTerm_mon_hor). The primary assemblies hold one
# haplotype per chromosome, so rows on the other haplotype are dropped.
APES = {
    "mGorGor1": ("mGorGor1_v2.0", "mGorGor1.pri.cur.20231122"),
    "mPanPan1": ("mPanPan1_v2.0", "mPanPan1.pri.cur.20231122"),
    "mPanTro3": ("mPanTro3_v2.0", "mPanTro3.pri.cur.20231122"),
    "mPonAbe1": ("mPonAbe1_v2.0", "mPonAbe1.pri.cur.20231205"),
    "mPonPyg2": ("mPonPyg2_v2.0", "mPonPyg2.pri.cur.20231122"),
    "mSymSyn1": ("mSymSyn1_v2.1", "mSymSyn1.pri.cur.20240514"),
}
for asm, (raw, fasta) in APES.items():
    fai_path = ASM / "primates" / f"{fasta}.fasta.gz.fai"
    seqs = fai(fai_path)
    rows = []
    for line in open(RAW / f"{raw}_CenSat_v2.0.bed"):
        f = line.rstrip("\n").split("\t")
        if f[0] not in seqs:
            continue
        cls = f[3].split("(")[0]
        kind = "active_hor" if cls == "active_hor" else "censat_" + cls.replace("/", "_").replace(",", "_")
        rows.append((f[0], int(f[1]), int(f[2]), f[3], kind))
    write(asm, rows, fai_path)

# --- Mouse T2T C57BL/6J and CAST/EiJ (Keane et al. 2025 Nat Genet; GCA_964188535.1, GCA_964188545.1) -----
# Telocentric: CENP-A sits on the minor satellite at one chromosome end, beside the pericentromeric major
# satellite. No CENP-A data, so the centromere is sequence-defined: minor_cen = the minor satellite array nearest
# the chromosome start, minor_other = the other minor satellite arrays. Arrays are made here
# (mouse_minor_sat_arrays_blast_X14462.tsv: BLAST of X14462, hits merged across < 20 kb, arrays covering >= 10 kb;
# per-chromosome totals 90-103% of the paper's Supp Table 10). cen_region = the paper's centromere region (Supp
# Table 13), mostly major satellite; on 12 CAST/EiJ chromosomes it starts after the minor satellite. Supp Table 13
# has end - start = size, so starts are taken as 0-based, as for Mo17.
MICE = {"mouse_C57BL6J_t2t": ("C57BL_6J", 0), "mouse_CASTEiJ_t2t": ("CAST_EiJ", 5)}
minor = pd.read_csv(RAW / "mouse_minor_sat_arrays_blast_X14462.tsv", sep="\t")
st13 = pd.read_excel(RAW / "keane2025_natgenet_mouse_t2t_supp_tables.xlsx", "ST13", header=None)
for asm, (strain, col) in MICE.items():
    rep = [l.rstrip("\n").split("\t") for l in open(ASM / "mouse" / f"{asm}.assembly_report.txt") if not l.startswith("#")]
    acc = {r[2]: r[4] for r in rep if r[1] == "assembled-molecule"}
    rows = []
    t = st13.iloc[:, col:col + 4].dropna()
    t = t[pd.to_numeric(t.iloc[:, 1], errors="coerce").notna()]  # data rows: numeric start (drops headers, Total)
    for _, r in t.iterrows():
        c, s, e = str(r.iloc[0]).removesuffix(".0"), int(r.iloc[1]), int(r.iloc[2])
        assert e - s == int(r.iloc[3])
        rows.append((acc[c], s, e, f"chr{c}_cen_region", "cen_region"))
    arrays = minor[minor.strain == strain].sort_values(["chrom", "start"])
    for chrom, g in arrays.groupby("chrom", sort=False):
        for i, (s, e, n) in enumerate(zip(g.start, g.end, g.name)):
            rows.append((chrom, int(s), int(e), f"{n}_minor_{i + 1}", "minor_cen" if i == 0 else "minor_other"))
    write(asm, rows, ASM / "mouse" / f"{asm}.fa.gz.fai")
