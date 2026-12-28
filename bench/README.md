# cdet benchmark data

Built 2026-11-30.
- `manifest.tsv` lists every benchmark assembly.
- `truth/<assembly>.bed` holds known centromere intervals for the assemblies that have them.
- `comparators.tsv` has timings for TRASH, TRASH_2, FasTAN and cdet.
- `panel/` holds a 26-genome Tree of Life panel run without truth.

## Scoring

```sh
cdet eval --truth truth/chm13v2.0.bed --kinds active_hor --arrays OUT.arrays.tsv \
          --precision-kinds active_hor,censat_hor,censat_dhor,censat_mon
cdet eval --truth truth/ddAraThal4.1.bed --kinds array --calls OUT.centromeres.tsv
cdet eval --truth truth/drGeuUrba1.1.bed --kinds cen_region --calls OUT.centromeres.tsv --tol 400000
```

- **Arrays:** bp recall of truth intervals by the best-matching family, the share of that family's bp inside truth (precision), and the share flagged HOR.
- **Calls:** chromosomes whose call overlaps truth, those within `--tol`, and mean bp Jaccard. `-v` gives one line per interval or chromosome.

`scripts/` has the earlier Python versions (`score_arrays.py`, `score_calls.py`). It also has `family_features.py`, the per-family features used to design the caller.

## ToL panel (`panel/`)

`panel.tsv` lists 26 chromosome-level ToL assemblies with Hi-C, one or two per group across 17 groups: mammals, birds, fish, a lizard, insect orders, molluscs, an annelid, a spider, a cnidarian, plants and a fungus. Each row gives the assembly FASTA, the aligned Hi-C CRAM and the lineage.

| File | Run |
|---|---|
| `results_aligned.tsv` | `cdet call --hic <aligned CRAM> --lineage …` |
| `results_raw.tsv` | `cdet call --hic-reads <raw CRAMs> --lineage …` |

Both summaries are written by `scripts/panel_summary.py PANEL OUT_DIR`. Per-genome outputs are under `/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/panel/`.

The panel has no truth. It checks consistency:
- classes;
- Hi-C agreement with satellite calls;
- that holocentric genomes show no centromere clustering.

## Files

- `manifest.tsv`: `assembly`, `species`, `fasta` (absolute path), `truth_bed` (relative to this directory, or `-`),
  `expected_class` (satellite / point / regional / holocentric / te / mixed / unknown), `source`, `notes`. `te` marks
  genomes without centromeric satellite (cdet's class `no satellite centromere`, or `hic (...)` with Hi-C); `mixed`
  has both satellite and satellite-free centromeres.
- `truth/*.bed`: BED6 + `kind`, no header: chrom, start (0-based), end, name, score 0, strand `.`, kind.
  Every chrom name exists in the manifest FASTA and every interval lies inside its sequence
  (checked by `scripts/build_truth.py`, which refuses to write otherwise).
- `truth_raw/`: original downloads, described in `truth_raw/SOURCES.md` (third-party files are not in the repository; that file says where to get each).
- `scripts/build_truth.py`: rebuilds all truth BEDs from `truth_raw/`. Run from any directory other than
  `truth_raw` (openpyxl lives in user site-packages, so use `python3 -E -P`, not `-I`):
  `python3 -E -P scripts/build_truth.py $PWD /lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/assemblies $(dirname $(tol -f ddAraThal4))/GCA_933208065.1.fa.gz.fai`
- `scripts/check_cen178.py FASTA BED`: CEN178 k-mer density at each interval edge and the dominant tandem period inside.
- `scripts/ano2bed.awk`: `ONEview X.1ano | awk -v OFS='\t' -f ano2bed.awk` turns FasTAN masks into BED (name = period, score = FasTAN X score).

Non-ToL assemblies are in `/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/assemblies/` as BGZF with `.fai` and
`.gzi` (sequence IDs kept as in the source, descriptions dropped; the apes in `primates/` as downloaded). ToL assemblies are used in place (`tol -f ID`).
`ddAraThal4.1.fa` there is an uncompressed copy made only because TRASH needs a plain `.fa`.

## Kinds

| kind | meaning | sets |
|---|---|---|
| `array` | centromeric satellite array as published | ddAraThal4.1 (CEN178), mo17_t2t (CentC) |
| `active_hor` | live alpha-satellite HOR array (CHM13: censat name `...H#L`, all members live; apes: CenSat `active_hor(...)`) | chm13v2.0, the six apes |
| `censat_<class>` | other CHM13 censat classes: hor, dhor, mon, hsat1A, hsat1B, hsat2, hsat3, bsat, gsat, ct (transition), rDNA, other (censat_*); apes add e.g. subTerm, mon_hor, subTerm_mon_hor, cenSat | chm13v2.0, the six apes |
| `cenh3` | CENH3/CENP-A/Cse4 ChIP-defined domain | mo17_t2t, calb_A22, einkorn_TA299, einkorn_TA10622, lpLuzSylv1.1, donkey_t2t, horse_t2t and the seven ath_ accessions (re-called) |
| `cenpa`, `cdr`, `hor_array` | CENP-A domain from DiMeLo-seq, the CDR cluster in it, and the active HOR (SF) array | the five `_rep` apes |
| `point` | point centromere (CDEI-III) | sacCer_R64 |
| `regional`, `core`, `imr` | S. pombe whole centromere, central core (cnt), inner repeats | spombe_ASM294v2 |
| `cen_region` | author-drawn centromere region (TE centromeres, CAP atlas; mouse: Keane et al. Supp Table 13, mostly major satellite) | drGeuUrba1.1, drAilAlti1.1, the two mice |
| `minor_cen`, `minor_other` | mouse minor satellite arrays found by BLAST: the one nearest the chromosome start (the telocentric centromere), and the rest | mouse_C57BL6J_t2t, mouse_CASTEiJ_t2t |

For locus scoring use `active_hor` (CHM13, apes), `cenpa` (repaired apes), `minor_cen` (mice), `array` (Arabidopsis), `cenh3` (Mo17, Candida, einkorn, donkey, horse, ath_), `point`, `regional`,
`cen_region`; for core scoring use `cenpa` (repaired apes), `cenh3` (Mo17) and `core` (S. pombe).

## Per-set provenance and caveats

**ddAraThal4.1 (Arabidopsis Kew-1).** Wlodzimierz et al. 2023 Supp Table 3 (MOESM5), rows for Kew-1 on
`ddAraThal4.1.primary.fa`. The file first saved as "S3" was actually Supp Table 1; both are now in `truth_raw` under
correct names. Name mapping: paper Chr1-5 = SUPER_1-5 = OW119596.1-OW119600.1 (ToL name_mapping; lengths rank the
same way, and the paper's Kew-1 total of 136,757,799 bp equals the sum of the five chromosomes). Coordinates are
taken as 1-based inclusive (TRASH/R), so BED start = start - 1; `width` = end - start in the table, so the difference
is 1 bp either way. Checked against the sequence with a CEN178 k-mer and lag-autocorrelation test: every interval
has a 178 bp period (356 bp dimer second) and 90-100% of interior 10 kb bins are CEN178-dense. CEN1, CEN3, CEN4_1
and CEN4_2 edges agree with the first and last CEN178 k-mer within 0.1-1.5 kb. **CEN2 is offset in the paper**: its
table interval starts 35,040 bp before the array and ends 35,086 bp before the array end, although the curated
primary FASTA the paper names is identical to the release (case aside). The truth BED shifts CEN2 by +35,063 bp (to
3,949,704-5,676,973); FasTAN independently puts the array start at 3,949,681. A separate 35 kb CEN178 block lies
11 kb beyond the CEN2 end and is not in the truth. CEN5 edges are sparse: the first CEN178 k-mer is ~3.5 kb inside the
start, the array is sparse for its first ~45 kb, and blocks continue to ~15.64 Mb past the 15.627 Mb end, so expect
up to ~15 kb disagreement there. No CENH3 data
for Kew-1 (CENH3 ChIP exists for Col-0, Ler-0, Cvi-0, Tanz-0).

**chm13v2.0.** censat v2.1 BED (newest on the T2T bucket), all 2,523 rows kept. 35 rows are `active_hor` (all
members of the bracketed HOR name end in `L`), covering 24 chromosomes; several chromosomes have the live array
split into 2-3 pieces by other satellites (chr3, chr4, chr5, chr8, chr16, chr19, chr21), and `hor_2_3`, which mixes
live and inactive HORs, stays `censat_hor`. FASTA is the T2T analysis set `chm13v2.0.fa.gz` (UCSC names chr1..chrM,
soft-masked, same sequence as GCA_009914755.4). Live HOR interiors show the 171/340 bp alpha-satellite period. No
CHM13 CDR BED exists publicly, so there is no `cdr` kind (see `truth_raw/SOURCES.md`).

**sacCer_R64.** SGD `centromere` features (1-based, C-strand rows have start > stop) mapped from chromosome numbers
to RefSeq NC_ names via the GCF_000146045.2 assembly report. CDEIII core (TCCGAA) found in 15/16 and CDEI
(CACRTG) in 13/16, as expected for known CDE variants.

**spombe_ASM294v2.** PomBase GFF3 and PomBase FASTA (names I, II, III); nuclear chromosome lengths and accessions are
identical in ASM294v2 and v3 (only MT changed). imr left/right are inverted repeats for cen1 and cen3 (checked).

**calb_A22.** CGD `centromere` features for haplotypes A and B (8 chromosomes x 2), 1-based; FASTA is the matching
CGD file `C_albicans_SC5314_version_A22-s09-m01-r01_chromosomes.fasta.gz`. Not checked against sequence (unique
sequence, no motif).

**mo17_t2t.** Supp Table 8 (17 CentC arrays) and Supp Table 11 (10 CENH3 ChIP domains, 10 kb bins). Coordinates are
0-based half-open (telomere rows in Supp Table 12 run 0..chromosome length). chr1-10 = CM039150.1-CM039159.1 from the
assembly report; lengths match. All CentC arrays show the 156 bp period in 6-20 of 20 sampled 3 kb windows, tracking
their reported CentC % (arrays are CentC/CRM mosaics). CEN5 and CEN8 CENH3 domains contain no CentC.

**drGeuUrba1.1, drAilAlti1.1.** CAP atlas TE-centromere regions (from the atlas code repo, rounded to 1 kb) mapped
SUPER_N to INSDC names with the ToL name_mapping. Base unknown (irrelevant at 1 kb rounding). Only names and bounds
were checked. Ailanthus SUPER_32 is the unplaced scaffold CAMPEX010000001.1.

**lpLuzSylv1.1 (Luzula sylvatica, holocentric).** The 358 published CENH3 units (Mata-Sucre et al. 2024, source data
Fig. 1f) are on the authors' own assembly (`Luzula_sylvatica_asm.hic.chr.FINAL.fasta`, Zenodo 14007621, HiC_scaffold_N
names). It is not lpLuzSylv1.1: its chromosomes are 6-7 Mb longer each (Chr1 84.5 vs SUPER_1 77.2 Mb; 468 vs 431 Mb in
total), and Zenodo returns 403 to every farm address, so the units could not be lifted. The truth BED is instead a
**re-call** on lpLuzSylv1.1 with the authors' own pipeline (their chip_seq_peak_calling notebook):
`luzula/recall_cenh3.sh` on Lustre maps ENA SRR29833401 (CENH3) and SRR29833397 (no-antibody A beads, their
control for the rabbit antibody) with `bowtie2 --very-sensitive-local` (92.6% / 97.0% aligned, mostly multi-mapping),
calls MACS3 `--broad` and epic2 peaks, merges each at 50 kb, keeps the overlapping consensus, and merges units at
150 kb. ENA has one CENH3 run, so their replicate intersection is skipped, and their chromatin-input control is only
on Zenodo. The result: 220 units, 35.0 Mb (paper: 358, 66.0 Mb), median 92 kb (paper 114 kb), 27-43 per chromosome
(paper 51-76). At the unit midpoint, 153 show the Lusy1 period (124 bp or multiples), 18 Lusy2 (174 bp) and 43 no
tandem signal (the paper reports 232 Lusy1, 96 Lusy2 and 33 satellite-free units), so Lusy2 units are
under-recalled. Treat this set as a lower bound on CENH3 occupancy, good for "is it holocentric and on which
satellite" but not for unit-level recall. BAMs are kept under `luzula/` on Lustre for re-calling.

**einkorn_TA299, einkorn_TA10622 (Triticum monococcum, TE centromeres).** Ahmed et al. 2023 Nature (PMC10447253),
Supp Table 6 in the SI PDF (MOESM1, p. 30): one CENH3 ChIP-seq centromere per chromosome, with boundaries drawn by
eye where CENH3 coverage rises and falls, at 100 kb resolution. Mb values are taken as 0-based window edges
(start = Mb x 10^6). The FASTAs are the KAUST HiFi + Omni-C assemblies as deposited at NCBI in 2026
(GCA_057428605.1 TA299_v1.1, GCA_057380995.1 TA10622_v1.1; the paper points to Dryad doi:10.5061/dryad.v41ns1rxj).
NCBI holds the seven pseudomolecules and drops chrUn. Every chromosome length equals the last window end in Supp
Table 7 (ChIP/input in 100 kb windows, two replicates), so the coordinates apply unchanged. chrNA_<acc> maps to CM
accessions through the assembly reports. Checked against Supp Table 7: windows above 5x mean ChIP/input lie inside
the intervals, except one stray window on each of three chromosomes. Runs of windows above 2x match the TA299 edges
within 0-200 kb (chr5A start: 500 kb). They match the TA10622 edges within 0.1-0.6 Mb, except where the weaker
TA10622 ChIP drops below 2x 1.5 Mb (CEN3A) and 0.8 Mb (CEN4A) before the published end. TA10622 CEN2A has the two
small gaps (123 bp) that the paper reports; the other 13 are gap-free. `cdet arrays` finds 1-6% tandem repeat in each
interval, the largest array 75 kb with 0.3-8 kb periods, which fits the paper's finding of no centromeric satellite
(91-97% TE, mostly RLG_Cereba). The Dryad CENH3 set (doi:10.5061/dryad.0p2ngf24b) exists as stated: peak BEDs
`CenH3_TA299_peaks.bed` and `CenH3_TA10622_peaks.bed` plus per-replicate BAMs. Dryad now needs an API token to
download, so the published table was used. The 12 ChIP runs are also on ENA PRJEB61155 (20-30 Gbp each).

**donkey_t2t (Equus asinus EquAss-T2T_v2, satellite-free and satellite centromeres).** RefSeq GCF_041296235.1
(NC_ names; = GenBank GCA_041296235.2 plus the mitochondrion), the donkey haplotype of a mule assembled by the
University of Kentucky. Li et al. 2026 Cell Genomics (doi:10.1016/j.xgen.2026.101307, PMC13477059) report, from
CENP-A ChIP-seq of four donkeys, 16 satellite-free and 15 satellite centromeres. The paper describes 37cen on EAS2
and EAS17, the only CENP-B-bound CENPB-sat array on EAS3, and SatC on most others; these data add EAS1 to 37cen. The paper gives no centromere coordinates (figures only).
Its Table S4 and the UKY resources page give only satellite arrays. The truth is therefore a **re-call**:
`donkey_cenpa/` on Lustre maps the CENP-A ChIP and input of the same four donkeys with `minimap2 -x sr`: A and B
from PRJNA385275 (Nergadze et al. 2018), C and D from PRJNA1354467 (this paper). It keeps primary read-1 positions
in 1 kb bins (no BAMs) and uses at most the first 8M pairs per run (all 14.5M for the donkey A ChIP).
`call_domains.py` sets expected ChIP = input x (ChIP total / input total) in 10 kb bins at MAPQ >= 0, so that
duplicated and satellite centromeres count. It first replaces single-bin artifacts (1 kb bins with > 1000 fragments
and > 20x their +-10 kb median; GC-rich, ChIP-only) by the local median. The domain per chromosome and individual is
the maximum-sum run of ChIP - 2 x expected. `merge_domains.py` calls a domain satellite-free when under 5% of it is
UKY-annotated satellite (RepeatMasker BEDs for 37cen, CENPB-sat, 2PI, 2PI-telo, EC137, SatA-D). Otherwise it clips the
domain to the arrays of its centromeric family. Genome-wide in donkey A, SatC is 7.6x, CENPB-sat 15x and 37cen 2.4x
enriched over input, but SatA, SatB and 2PI-telo are not (1.0-1.15x), so the megabase SatA pericentromeres of the
acrocentrics are excluded. Each BED row spans the domains of the individuals (all within 3 Mb of their median), and
the name gives the status: `EAS<n>_satfree` or `EAS<n>_sat_<family>`. All four individuals agree on every
chromosome. The 16 satellite-free centromeres are EAS4, 5, 7, 8, 9, 10, 11, 12, 13, 14, 16, 18, 19, 27, 30 and X:
the 16 whose CENP-A profiles the paper plots in Supp Figs 5 and 6 (Document S1; EAS8, 9, 16, 18 and 19 carry
duplications). The main-text lists leave out EAS9. Read by eye from those figures' Mb axes, every satellite-free row
matches the plotted domains, including donkey B's second peaks on EAS4 and EAS5 (29.2 and 55.95 Mb) and donkey D's
34.2 Mb peak on EAS12.
Satellite-free rows are 0.23-1.08 Mb, with fold enrichment 4-58 per individual. The exceptions are EAS12 (2.56 Mb,
because donkey D's domain runs to 34.3 Mb; the paper reports two donkey D epialleles 2.5 Mb apart there) and EAS8
(4.23 Mb, across its ~4 Mb duplication). Elsewhere domains move between individuals by up to a few hundred kb. Satellite rows are
array-level (0.12-5.6 Mb; SatC 11, 37cen 3, CENPB-sat 1), because multi-mapping reads cannot place CENP-A within an
array. Some unplaced contigs are enriched too, e.g. NW_027225519.1, 0.18 Mb at 53x. They are whole 420 bp-period
satellite arrays, are not in the truth, and carry under a fifth of a chromosome domain's excess reads. Use the
`satfree` rows for locus precision; `awk '$4 ~ /satfree/'` selects them. Per-individual domains and folds are in
`truth_raw/donkey_cenpa_domains_recalled_EquAss-T2T_v2.tsv`.

**horse_t2t (Equus caballus T2T-horse1.0, added 2026-12-17; held out).** GenBank GCA_052818215.1 (CM128049.1-
CM128082.1), China Agricultural University. Added after 0.4.0's caller changes (median dispersion, region rule,
`--skip-caps`), so it is a held-out check of them. Horse is mostly a 37cen-satellite genome with one known
satellite-free centromere (ECA11), and 18 of its 33 chromosomes (ECA14-31) are acrocentric, with the centromere at
the start. No paper gives T2T-horse1.0 centromere coordinates, so the truth is a re-call made as for the donkey
(`horse_cenpa/` on Lustre, same scripts): the CENP-A ChIP and input of four horses, A, C, D and S, from PRJNA385275
(Nergadze et al. 2018; first 8M pairs per run), mapped with `minimap2 -x sr`, with a maximum-sum domain per
chromosome and horse at ChIP - 2 x expected. Satellite arrays come from BLAST of GenBank horse satellites
(`truth_raw/horse_sat_arrays_blast_T2T-horse1.0.tsv`: 37cen X70916.1, 37c AY029358.1 and sat227 X63460.1, which
hit the same arrays and are merged as 37cen; cen1 AJ889250.1; EC137 JX026961.1; hits merged across < 20 kb,
arrays >= 10 kb). Only horses D and S make the truth. Their ChIPs are enriched (37cen 5.2x and 4.2x input
genome-wide, the ECA11 domain 31x and 39x), but those of A and C are barely enriched (37cen 1.55x and 1.65x). A
and C's domains mostly sit on small parts of the same arrays, but each also has a few narrow satellite-free domains
on chromosomes whose centromere is satellite in D and S (A: chr1 79.1 Mb, chr17 16.9 Mb; C: chr17 2.9 Mb, chrY 17
Mb), and these would make ECA17 a conflict. Their domains are listed in the `not_used` column. cen1 and EC137 are
not enriched in D or S (at most 1.3x), so 37cen is the only centromeric family. D and S agree on every chromosome:
32 satellite domains, clipped to their 37cen arrays (`ECA<n>_sat_37cen`, 0.42-11.9 Mb, array-level as for the
donkey), and ECA11 satellite-free (`ECA11_satfree`, 27.54-27.90 Mb), where A and C agree too (27.56-27.78). The
mitochondrion and unplaced contigs are not scored. cdet 0.4.0 hits 32/33 with or without `--skip-caps`
(mean Jaccard 0.88), missing only ECA11. 37cen's largest locus is at an end on 61% of its chromosomes, so
`--skip-caps` takes it for a cap. Before the median dispersion term (4a9769d) the flag set it aside, since it
abutted another satellite family on only 14 of 31 chromosomes, and calls fell to 7/33. Now more families score as
satellites, it abuts one on 18 of 31 (the rule needs half), and it is kept: a narrow margin.

**ath_Col0, ath_Ler0, ath_Cvi0, ath_Tanz1, ath_Rab1, ath_Elk3, ath_Jm0 (seven A. thaliana accessions, added
2026-12-27; held out).** Each accession's own GenBank assembly (GCA_023115395.1 for Col-0, GCA_946406525.1 Ler-0,
GCA_946414125.1 Cvi-0, GCA_946409825.1 Tanz-1, GCA_946406895.1 Rabacal-1, GCA_977880155.1 Elk-3, GCA_977880165.1 Jm-0;
in `assemblies/arabidopsis/`), with CENH3 ChIP and input from the same accession: Col-0, Ler-0, Cvi-0 and Tanz-1 from
Wlodzimierz et al. 2023 (PRJEB54889), Rabacal-1, Elk-3 and Jm-0 from a Genetics 2026 study (PRJEB94185). The papers
give no domain coordinates on these assemblies, so the truth is a **re-call**, as for the horse
(`arabidopsis_cenh3/` on Lustre): the first 10M pairs of each run mapped with `minimap2 -x sr` to the accession's
assembly, read-1 fragment starts in 1 kb bins, single-bin spikes replaced by the local median, then 10 kb bins and the
maximum-sum segment of ChIP - 2 x expected per chromosome, from all reads (MAPQ >= 0, since the arrays are where
MAPQ is lowest). Every chromosome has one clear domain: 5.7-57x input (Jm-0 2.8-4.8x), the runner-up segment at
least 1 Mb away holds under 1% of the excess on 34 of 35 chromosomes (6% on Rabacal-1 chromosome 3), and the
MAPQ >= 20 domains overlap them on all 35 (median Jaccard 0.84; wider on 32). Every domain is on a CEN178 array (178 bp period;
CEN178 k-mer density above 0.2 in at least 90% of its 5 kb bins), and no assembly gap lies within 280 kb of one. Domains are 1.05-5.7 Mb
(Rabacal-1 and Elk-3 2.5-5.7 Mb). CENH3 occupies part of each array: CEN178 runs on past the domain edges, so a call
of the whole array covers the domain but overshoots it. The set was scored only after the related-family and `--meth`
changes were frozen, and is the held-out test of them. Kew-1 (ddAraThal4.1) keeps its published CEN178 arrays.
Wlodzimierz et al. Supp Table 3 also lists CEN178 arrays for Col-0, Ler-0, Cvi-0, Rabacal-1 and Tanz-1, but on the
authors' assembly files, which are not the GenBank ones; they are not used.

**mGorGor1, mPanPan1, mPanTro3, mPonAbe1, mPonPyg2, mSymSyn1 (six T2T apes, added 2026-12-12).** Held out when added
(after the caller was tuned), but no longer: setting caps aside was then designed on gorilla, bonobo and chimpanzee, the
median in the dispersion term on the orangutans, and the dispersed-family rule (`HOLO_INTERIOR`) on the siamang. Gorilla, bonobo, chimpanzee, Sumatran and Bornean orangutan (T2T-Primates
v2.0) and siamang (v2.1). Truth is the CenSat v2.0 annotation from GenomeArk (`<asm>_CenSat_v2.0.bb`, CC0;
github.com/marbl/Primates), converted with kentUtils `bigBedToBed`. Each chromosome's active alpha-satellite HOR array
is named `active_hor(...)` and becomes kind `active_hor`; every other class becomes `censat_<class>` as for CHM13, with
`/` and `,` turned into `_`. The annotation covers both haplotypes. The FASTAs are GenomeArk's primary
assemblies (`*.pri.cur.*.fasta.gz`, md5-checked, in `assemblies/primates/`), which take one haplotype per chromosome,
so rows on the other haplotype are dropped. That leaves 25-27 `active_hor` rows on 25 chromosomes (26 in the siamang;
bonobo and chimpanzee chr4 are split). The bonobo and Sumatran orangutan FASTAs also hold 5 and 4 unlocalized
`_random` pieces, none with an active array. Gorilla, bonobo and chimpanzee have large 32 bp StSat (pCht) caps at most
chromosome ends (`censat_subTerm`). The siamang has subterminal alpha arrays (`censat_subTerm_mon_hor`), typically
3.8 Mb, larger than its active arrays (typically 1 Mb). In the orangutans the other alpha arrays are only classed
`mon/hor`. Score calls with `--kinds active_hor`. The CENP-A data for the five non-gibbon apes are used in the
`_rep` sets below, on the repaired assemblies.

**mGorGor1_rep, mPanPan1_rep, mPanTro3_rep, mPonAbe1_rep, mPonPyg2_rep (CENP-A on the repaired apes, added
2026-12-27; design data).** The Eichler lab publishes CENP-A DiMeLo-seq, CENP-A CUT&RUN, CDR-Finder v1.3 calls, ONT
CpG methylation and SF (active HOR) arrays for these five apes, but on their frozen repaired diploid assemblies, not
the GenomeArk primaries. `scripts/fetch_ape_repaired.sh` takes from each repaired assembly the chromosomes the primary
holds (same names, one haplotype each; HTTP range requests on the lab's single-line FASTA). The repairs change
sequence inside some centromeres, so these are separate assemblies with their own truth. `scripts/ape_cenpa_domains.py`
calls one CENP-A domain per chromosome from DiMeLo-seq alone (5 kb bins of CENP-A minus no-antibody 6mA): the
maximum-sum run above the centromeric region's median + 1.5, searched within the SF array +- 100 kb (on chimpanzee
chr10 the region's strongest run lies 0.4 Mb outside the array, with weak CUT&RUN and no CDR). DiMeLo is independent of
CpG methylation, so the domains can score `--meth` cores. A domain is `cenpa` if its DiMeLo mean exceeds the rest of
the region by at least 1 and it overlaps the CDR cluster or has CUT&RUN at least 1.5x the rest; all 125 pass (DiMeLo
difference at least 1.9; every domain overlaps a CDR cluster and lies in the SF array; CUT&RUN 1.5x on 120). Domains are
55-550 kb (median 210; chimpanzee median 145, Sumatran orangutan 280). Each BED also holds the CDR cluster (`cdr`, the
one with the highest DiMeLo mean, CDRs chained across 500 kb) and the SF array (`hor_array`). Score calls with
`--kinds cenpa`, and `scripts/score_cenpa.py TRUTH PREFIX` for hits, array hits and `--meth` cores inside the domain.
The caller's related-family rule and the `--meth` core window were designed on these, so they measure fit, not
held-out accuracy. The ONT CpG bedGraphs for `--meth` (from the lab's `<s>_ont2patched*.bw`) are on Lustre in
`cdet/apes_cenpa/meth/`.

**mouse_C57BL6J_t2t, mouse_CASTEiJ_t2t (mouse T2T, added 2026-12-16).** Keane et al. 2025 Nat Genet, GCA_964188535.1
and GCA_964188545.1 (NCBI, md5-checked, recompressed to BGZF in `assemblies/mouse/`). All chromosomes are
telocentric: CENP-A sits on the minor satellite (120 bp) at one end, next to the pericentromeric major satellite
(234 bp), and every chromosome here starts at that end. The paper has no CENP-A data, so the centromere is
sequence-defined. The minor satellite (GenBank X14462, 121 bp) was BLASTed against each assembly
(`cdet/mouse_caps/minor/blast.sh` on Lustre, blastn 2.16, evalue 1e-10). Hits were merged across gaps under 20 kb
and arrays covering at least 10 kb kept (`arrays.py`, giving `truth_raw/mouse_minor_sat_arrays_blast_X14462.tsv`).
Per-chromosome totals are 90-103% of the paper's Supp Table 10. The array nearest the chromosome start is
`minor_cen`, the others `minor_other`. C57BL/6J chr4 (1.7 kb), chr7 and chr18 have no minor satellite array; its chr11
array starts at 2.7 Mb, as the paper reports. In CAST/EiJ, chr1 and chr2 carry identical arrays (also identical in Supp
Table 10), which is probably a duplication in the assembly. `cen_region` rows are the paper's centromere regions (Supp
Table 13, end - start = size, so 0-based). They are mostly major satellite, and on 12 CAST/EiJ chromosomes they start
after the minor satellite, so they reward calls on the pericentromere. Score calls with `--kinds minor_cen`. These two
genomes are not held out: the `--skip-caps` abutment rule was set on them, and so was the rule that calls the
higher-scoring family's locus beside a larger one (`REGION_GAP`).

**Negatives / no-truth rows.** Pieris napi ilPieNapi1.2, Biston betularia ilBisBetu1.2, Vanessa cardui ilVanCard2.2
(holocentric Lepidoptera); Juncus effusus lpJunEffu1.1 (monocentric,
atlas class Satellite with 152 and 167 bp families); three holocentric *Rhynchospora* (added 2026-12-28, NCBI assemblies in `assemblies/rhynchospora/`), controls for the satellite-based holocentric test: without `--lineage`, R. breviuscula and R. pubera are classed holocentric from their Tyba satellite (42-45 loci per chromosome, 1-2% in the largest locus, against 11.3 and 33% for the siamang's alpha, the test's one false positive), and R. tenuis (2 chromosomes) is classed satellite. `truth_raw/cap_atlas_genome_classes.tsv` gives atlas classes
for 193 genomes as a silver standard for classification.

## Comparators

Outputs under `/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/comparators/<tool>/<assembly>/`; timings in
`comparators.tsv` (wall time from `/usr/bin/time`, max memory from LSF via `bdone`). The `trash/0.0.1-c3` module is
the original R TRASH (`TRASH_run.sh`, github.com/vlothec/TRASH), not TRASH_2. Its parallel unit is one sequence per
core, so it ran with 5 cores (5 chromosomes) and `--rmtemp`. FasTAN 0.8 needs a GDB for `-m`/`-p`, so each run is
`FAtoGDB` (fastga/1.2-c1) then `FasTAN -vamp -T2`; outputs are `.1aln`, `.1ano` and a BED made with `ano2bed.awk`.
FasTAN 0.8 ends every mask one unit short: its `.1ano` takes the end of the second-last copy, not the last (fixed
upstream in FASTAN 843d0ed, after 0.8; mmsat's `docs/notes/comparator_bugs.md`, F1). So these BEDs miss each array's
last unit, from 20 bp at a 20 bp period to 2 kb at 2 kb. Starts, timings and which arrays are found are unaffected;
nothing cdet reports uses the ends.

cdet rows time a frozen copy of the build of 2026-11-30 19:07 (`comparators/cdet/bin/cdet-0.1.0-7175663`) running
`cdet call -j 2`, in the same `yesterday` queue as FasTAN, so threads match. Nodes may still differ between jobs.

TRASH (job 942844) ran for 1 h 35 min at 5 cores (23,476 CPU-s, 4.62 GB LSF max) and wrote its main outputs
(`Summary.of.repetitive.regions...csv` with 427 regions, `all.repeats...csv`, GFF). It then exited 1 in the final
edit-distance step, because `--rmtemp` had already deleted the `_out` directory that step writes to (a TRASH bug).
Its timing therefore covers everything except that last step; rerun without `--rmtemp` for a clean exit.
(`comparators/trash/finalize_trash.sh` could not append the row from the compute node because `/software` is
read-only there, so the row was added by hand.)

TRASH_2 is github.com/vlothec/TRASH_2 at 735bb6edfd (2026-10-22; CAP pins the fork MellifluousJDG/TRASH_2 at
4074700), run as `Rscript TRASH.R -f ddAraThal4.1.fa -o OUT -p 8` with CAP's defaults (max_rep_size 1000,
min_rep_size 7). `comparators/trash2/run_trash2.sh` builds a throwaway conda env (R 4.4.3, Biostrings, msa,
mafft, hmmer; exact spec in `trash2/env_explicit.txt`) in node-local /tmp, to spare the team file quota, and must
`unset R_HOME`, since the farm's R_HOME breaks a Bioconductor post-link script. TRASH_2 finished in 6,036 s with
1,888 arrays; 84% of the time is step 06 (split regions into arrays), and it kept only 1.6 of 8 cores busy on
average. CPU-s and memory come from LSF, because the R parallel workers are detached and invisible to
`/usr/bin/time`.
