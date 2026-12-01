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
  `expected_class` (satellite / point / regional / holocentric / te / unknown), `source`, `notes`.
- `truth/*.bed`: BED6 + `kind`, no header: chrom, start (0-based), end, name, score 0, strand `.`, kind.
  Every chrom name exists in the manifest FASTA and every interval lies inside its sequence
  (checked by `scripts/build_truth.py`, which refuses to write otherwise).
- `truth_raw/`: original downloads, described in `truth_raw/SOURCES.md`.
- `scripts/build_truth.py`: rebuilds all truth BEDs from `truth_raw/`. Run from any directory other than
  `truth_raw` (openpyxl lives in user site-packages, so use `python3 -E -P`, not `-I`):
  `python3 -E -P scripts/build_truth.py $PWD /lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/assemblies $(dirname $(tol -f ddAraThal4))/GCA_933208065.1.fa.gz.fai`
- `scripts/check_cen178.py FASTA BED`: CEN178 k-mer density at each interval edge and the dominant tandem period inside.
- `scripts/ano2bed.awk`: `ONEview X.1ano | awk -v OFS='\t' -f ano2bed.awk` turns FasTAN masks into BED (name = period, score = FasTAN X score).

Non-ToL assemblies are in `/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/assemblies/` as BGZF with `.fai` and
`.gzi` (sequence IDs kept as in the source, descriptions dropped). ToL assemblies are used in place (`tol -f ID`).
`ddAraThal4.1.fa` there is an uncompressed copy made only because TRASH needs a plain `.fa`.

## Kinds

| kind | meaning | sets |
|---|---|---|
| `array` | centromeric satellite array as published | ddAraThal4.1 (CEN178), mo17_t2t (CentC) |
| `active_hor` | live alpha-satellite HOR array (censat name `...H#L`, all members live) | chm13v2.0 |
| `censat_<class>` | other CHM13 censat classes: hor, dhor, mon, hsat1A, hsat1B, hsat2, hsat3, bsat, gsat, ct (transition), rDNA, other (censat_*) | chm13v2.0 |
| `cenh3` | CENH3/CENP-A/Cse4 ChIP-defined domain | mo17_t2t, calb_A22, lpLuzSylv1.1 (re-called units) |
| `point` | point centromere (CDEI-III) | sacCer_R64 |
| `regional`, `core`, `imr` | S. pombe whole centromere, central core (cnt), inner repeats | spombe_ASM294v2 |
| `cen_region` | author-drawn centromere region (TE centromeres, CAP atlas) | drGeuUrba1.1, drAilAlti1.1 |

For locus scoring use `active_hor` (CHM13), `array` (Arabidopsis), `cenh3` (Mo17, Candida), `point`, `regional`,
`cen_region`; for core scoring use `cenh3` (Mo17) and `core` (S. pombe).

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

**Negatives / no-truth rows.** Pieris napi ilPieNapi1.2, Biston betularia ilBisBetu1.2, Vanessa cardui ilVanCard2.2
(holocentric Lepidoptera); Juncus effusus lpJunEffu1.1 (monocentric,
atlas class Satellite with 152 and 167 bp families). `truth_raw/cap_atlas_genome_classes.tsv` gives atlas classes
for 193 genomes as a silver standard for classification.

## Comparators

Outputs under `/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/comparators/<tool>/<assembly>/`; timings in
`comparators.tsv` (wall time from `/usr/bin/time`, max memory from LSF via `bdone`). The `trash/0.0.1-c3` module is
the original R TRASH (`TRASH_run.sh`, github.com/vlothec/TRASH), not TRASH_2. Its parallel unit is one sequence per
core, so it ran with 5 cores (5 chromosomes) and `--rmtemp`. FasTAN 0.8 needs a GDB for `-m`/`-p`, so each run is
`FAtoGDB` (fastga/1.2-c1) then `FasTAN -vamp -T2`; outputs are `.1aln`, `.1ano` and a BED made with `ano2bed.awk`.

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
