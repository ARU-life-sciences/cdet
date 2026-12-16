# Changelog

## Unreleased

- The dispersion term of the family score uses the median number of major loci per chromosome, not the mean, so a few chromosomes with many loci no longer sink a family. In the orangutans the alpha satellite has 1-4 loci on most chromosomes but 12-36 along the acrocentrics' short arms: it now scores 0.72-0.74 (was 0.20-0.22, below the satellite bar), the class goes from transposon to satellite, and active arrays hit go from 19 to 24/25 (Sumatran) and 20 to 23/25 (Bornean), mean Jaccard 0.16 to 0.79 and 0.19 to 0.78. Holocentric detection still uses the mean.
- When several families are centromeric, a chromosome's call is the major locus of the highest-scoring family among the major loci chained within 2 Mb of its largest locus (`REGION_GAP`), with a note and low confidence when that is not the largest. In the mouse the major satellite (pericentromeric, larger) sits beside the minor satellite (centromeric): C57BL/6J 12 -> 15/16 minor arrays; in CAST/EiJ the median above admits the major satellite too, and with this rule it goes 17 -> 16/20 (chr19 and chrX taken by major satellite over 2 Mb away). The donkey loses one CENP-A call (14 -> 13/31). The other 19 benchmark genomes keep byte-identical calls, with and without `--skip-caps`. Both changes together: 214 -> 223 of 366 truth chromosomes without the flag, 255 -> 264 with it.
- `PREFIX.genome.tsv`: the family table has a new last column, `median_loci`.
- `cdet call --skip-caps` (opt-in) sets aside subterminal satellite caps. These are families whose largest locus is at a chromosome end (within 1 Mb, or 5% of a shorter chromosome) on at least half their chromosomes; they are set aside only when another family still scores as a satellite. Active alpha arrays hit: chimpanzee 8 -> 25/25, gorilla 5 -> 24/25, bonobo 17 -> 22/25 (now classed satellite, not transposon). The other 16 benchmark genomes keep every hit and class. In the donkey, 4 wrong high-confidence calls on cap arrays become no call, so its high-confidence calls go from 7/17 right to 8/14. Without the flag, this change leaves calls identical to 0.3.0 on all 22 genomes. Caps are also kept when, on at least half their chromosomes, their largest locus lies within 250 kb of a major locus of a satellite family that is not a cap (a telocentric centromere beside its pericentromeric satellite). Without that, on the mouse T2T assemblies the minor satellite (the centromere) was set aside and calls moved onto the pericentromeric major satellite; with it, both mice's calls are identical to runs without the flag.
- `PREFIX.genome.tsv`: the family table has a new last column, `at_ends` (the share of the family's chromosomes whose largest locus is at an end); with `--skip-caps` there is also a `subterminal_caps` line.
- bench: six T2T apes added as truth (gorilla, bonobo, chimpanzee, Sumatran and Bornean orangutan, siamang; CenSat v2.0 active alpha HOR arrays on the primary assemblies). Without `--skip-caps` cdet hits 69 of 151 active arrays. Also the mouse T2T assemblies C57BL/6J and CAST/EiJ (Keane et al. 2025), telocentric: truth is the minor satellite array at each chromosome's start, found by BLAST (no CENP-A data), plus the paper's centromere regions. cdet hits 15/16 and 16/20 minor satellite arrays, with or without `--skip-caps` (12/16 and 17/20 before the two changes above).

## 0.3.0 (Aegagropila)

- mmsat now has its own repository (github.com/ARU-life-sciences/mmsat). cdet uses mmsat 0.2.1 from crates.io, which fixes a panic with a small `--min-len` (7 of 396 planted short-period cases crashed at `--min-len 10`). On the 16 benchmark genomes cdet's calls, genome summaries and families are identical to those with mmsat 0.1.
- `PREFIX.arrays.tsv` has a new last column, `detector`: `satellite` for the k-mer scan, `diverged` for arrays found with `--diverged`.
- `--trim-ends` (opt-in): trims each array's first and last copies to where they stop matching the consensus, instead of letting the ends run up to one period into the flanks. On the benchmark it costs no time, gives 2-13% fewer arrays and moves centromere edges by a median of 48 bp; no hit or class changes, and scores move only in the third decimal.
- `--diverged` (opt-in): also runs mmsat's neighbour-copy detector for arrays whose copies have diverged too far for the k-mer scan; those of at least `--min-len` are kept. On the benchmark it changes no hit or class, raises Mo17 array recall from 0.552 to 0.561, lowers the confidence of two calls (Kew-1 OW119599.1, Juncus OX326983.1), and makes runs about 4.5x slower (einkorn 15 min to over an hour).
- bench: FasTAN 0.8 ends every mask one unit short (fixed upstream after 0.8), so the FasTAN comparator BEDs miss each array's last unit; starts, timings and which arrays are found are unaffected.

## 0.2.0 (Poecilolepis)

- `cdet call --meth`: CpG methylation (5mC) from aligned reads with MM/ML (CRAM, BAM or SAM) or per-CpG tables (modkit bedMethyl, pb-CpG-tools, bedGraph). Scores each candidate locus against its flanks, tests methylation per genome on the calls that are certain without it, and if trusted chooses among satellite loci; reports each call's methylation core in `PREFIX.meth.tsv`. `--meth-mapq` sets the MAPQ floor.
- `--meth` changes few calls so far: in the donkey (one mule HiFi cell) 13 -> 15 of 31 CENP-A domains with Hi-C and 14 -> 15 without, measured on the genome its rules were tuned on. It cannot reach satellite-free centromeres, the public CHM13 CpG track fails its test, and it is untested on plants. The README's Limits section has the caveats.

## 0.1.0 (Heteromera)

First release of `cdet` and of `mmsat`, its satellite engine.

- `cdet call`: per-chromosome centromere calls from satellite arrays, from transposon families concentrated in one locus per chromosome, and from Hi-C nuclear clustering. Classifies the genome as satellite, transposon, Hi-C-only, holocentric or no satellite centromere.
- Hi-C input from aligned CRAM, BAM or SAM (`--hic`, via mmst 0.2.2) or from raw read pairs in CRAM or FASTQ (`--hic-reads`, placed by unique minimizers, duplicate pairs skipped). Hi-C informativeness is judged by an out-of-sample test, so genomes whose centromeres do not cluster are not moved by it. `--hic-max-nm` for hybrids.
- `cdet arrays`: satellite arrays only, with monomer consensus, period, higher-order repeats and homogeneity (`--monomers`).
- `cdet eval`: compares calls with a truth BED.
- Outputs per prefix: centromere calls, arrays, repeat and Hi-C evidence, and a run log (`PREFIX.log`) with every setting and decision.
- `mmsat`: standalone library for tandem-repeat array detection, consensus, monomer decomposition and higher-order-repeat structure; depends only on rayon.
