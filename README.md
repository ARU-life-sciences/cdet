# cdet

Fast centromere detection for eukaryotic genome assemblies, in pure Rust.

For each chromosome, cdet reports where the centromere is, how big it is and what it is made of. It covers satellite arrays (monomer, period, higher-order repeats, homogeneity), transposon-based centromeres (a repeat family concentrated in one locus per chromosome), and, given Hi-C, centromeres found from nuclear clustering alone, such as repeat-free ones. It also classifies the genome: satellite, Hi-C-only, holocentric, or no satellite centromere.

```sh
cdet call ASM.fa.gz -o out/ASM                                  # sequence only
cdet call ASM.fa.gz -o out/ASM --hic ALIGNED.cram               # + Hi-C from aligned reads (CRAM, BAM or SAM)
cdet call ASM.fa.gz -o out/ASM --hic-reads RAW1.cram,RAW2.cram  # + Hi-C from raw read pairs
cdet call ASM.fa.gz -o out/ASM --hic-reads R1.fq.gz,R2.fq.gz    # ... or from FASTQ pairs
cdet call ASM.fa.gz -o out/ASM --meth HIFI_5MC.bam              # + CpG methylation (aligned reads with MM/ML)
cdet call ASM.fa.gz -o out/ASM --meth CPG.bedmethyl.gz         # ... or per-CpG (modkit, pb-CpG-tools, bedGraph)
cdet call ASM.fa.gz -o out/ASM --lineage 'Insecta;Lepidoptera'  # + clade prior
cdet arrays ASM.fa.gz -o out/ASM [--monomers]                   # satellite arrays only
cdet eval --truth T.bed --kinds array --calls out/ASM.centromeres.tsv
```

FASTA may be plain, gzip, BGZF or zstd. Threads default to `$LSB_DJOB_NUMPROC`, else all cores (`-j`). `cdet <command> -h` lists every option.

## Install

Binaries for Linux (x86_64) and macOS are on the [releases page](https://github.com/ARU-life-sciences/cdet/releases). With Rust installed:

```sh
cargo install cdet
```

## Build

```sh
git clone https://github.com/ARU-life-sciences/cdet
cd cdet && cargo build --release                             # target/release/cdet
```

The satellite engine is [mmsat](https://docs.rs/mmsat), a standalone library with its own repository. The binary (`src/`) adds FASTA input via [mmft](https://docs.rs/mmft), the centromere caller and Hi-C. CRAM, BAM and SAM come through [mmst](https://docs.rs/mmst). Release builds use fat LTO.

## How it works

1. **Satellite arrays** ([mmsat](https://docs.rs/mmsat)):
   - one k-mer pass finds regions where k-mers recur nearby;
   - periods come from recurrence distances;
   - a de Bruijn cycle seeds each monomer consensus, which star-alignment voting then polishes;
   - bit-parallel wraparound DP cuts arrays into monomers;
   - k-mer containment between monomers finds HORs;
   - circular alignment groups arrays into families;
   - optional: `--trim-ends` trims each array's end copies to where they stop matching the consensus, and `--diverged` adds mmsat's neighbour-copy detector for arrays too diverged for the k-mer pass (about 4.5x slower; neither changed a call on the benchmark).
2. **Caller.**
   - Each satellite family is scored genome-wide: chromosomes carrying a major locus × concentration in one locus × locus size × penalty for many loci on a typical chromosome (the median, so a few chromosomes with many loci do not sink a family: the orangutan alpha satellite has 1-4 on most chromosomes and 12-36 along the acrocentrics' short arms). A centromeric family puts one large locus on most chromosomes; rDNA, knobs and subtelomeric satellites do not.
   - The best family's largest locus on each chromosome is the call. When several families are centromeric, the call is the major locus of the highest-scoring family within 2 Mb (chained) of the chromosome's largest locus: a centromeric satellite beside a larger pericentromeric one, as the mouse minor and major satellites. Such calls have the note "beside a larger locus" and are low confidence.
   - Subterminal satellite caps are set aside (`--keep-caps` keeps them; in 0.4.0 this was opt-in, with `--skip-caps`, which is still accepted). These are families scoring as satellites whose largest locus lies at a chromosome end (within 1 Mb, or 5% of a shorter chromosome) on at least half the chromosomes carrying them. They are kept when no other family scores as a satellite. They are also kept when, on at least half their chromosomes, their largest locus lies within 250 kb of a major locus of a satellite family that is not a cap. That is a telocentric centromere beside its pericentromeric satellite, as with the mouse minor and major satellites (see Limits). With `--keep-caps`, the 32 bp StSat caps of chimpanzee, gorilla and bonobo outsize their alpha-satellite centromeres and get called instead. Setting them aside, cdet hits 25/25, 24/25 and 22/25 active arrays, against 8, 5 and 17 with `--keep-caps`. On the other 16 benchmark genomes no hit or class changes. In the donkey, 4 wrong high-confidence calls on cap arrays become no call; high-confidence calls right go from 7/17 to 8/14.
   - A dominant family spread in many loci per chromosome signals satellite-based holocentromeres, if it keeps at least 15 major loci per chromosome beyond the outer 5% at each end (*Luzula sylvatica* 28, *Rhynchospora breviuscula* and *R. pubera* 39). With fewer it is taken for the centromeric satellite of a monocentric genome with subterminal blocks of it, as in the siamang (5): the genome is classed satellite at low confidence, and each chromosome is called, at low confidence, on the family's largest locus beyond those zones.
   - `--lineage` adds clade priors (Lepidoptera, Hemiptera, Cyperaceae, *Luzula* and others are holocentric; *Juncus* is not).
3. **Transposon families** (sequence only; `--no-repeats` skips it):
   - In the same FASTA pass, one canonical 21-mer in 32 is kept genome-wide (by hash, so every copy of a kept k-mer is kept).
   - For each interspersed k-mer (copies not within 1 kb of each other, unlike satellites), each chromosome's densest window (2% of it) is found. A k-mer of a centromeric family has most of its copies in one window on at least half the chromosomes.
   - Whether the genome has such a family is decided out of sample, as for Hi-C: k-mers chosen on half the chromosomes (20 random splits) must agree on one place per chromosome on the other half, beyond other k-mers as common (excess at least 0.15), with under 35% of those places at chromosome ends (subtelomeric repeats). Maize 0.33, einkorn 0.27, *Geum* 0.69, *Ailanthus* 0.82; *Arabidopsis* (satellite) 0.01, *Luzula* (holocentric) 0.10; *Pieris* 92% at ends; holocentric moths and the donkey (repeat-free centromeres) have no such family.
   - Candidates per chromosome: the concentrated k-mers' copies piled up, smoothed over 1% of the chromosome; up to three peaks.
   - Against satellite calls: if satellite loci sit at the repeat peaks on at least half the chromosomes (maize: CentC inside the CRM clusters), the satellite stands and repeats only fill chromosomes it missed; otherwise the repeat family wins (with Hi-C, the set whose loci cluster more), and a dispersed satellite no longer implies holocentromeres. A clade prior is never overridden.
4. **Hi-C** (optional): centromeres cluster in many nuclei, so they contact each other across chromosomes.
   - Contacts are binned, and each satellite call gets an observed/expected trans enrichment.
   - An iterative search finds, per chromosome, the bin most enriched for contacts with the other chromosomes' candidates. Chromosome ends are excluded, because telomeres cluster too. The search runs from two starts and keeps the more enriched solution, then refines at about a tenth of the bin size.
   - Whether Hi-C is informative is decided out of sample, so the search's own selection bias cannot pass for clustering. Chromosomes are split at random into halves (20 times). Loci found in one half from that half's contacts choose the other half's loci, and the score is the enrichment among the other half's loci, from contacts no step used. Hi-C counts if this beats random interior bins by at least 0.3, and if under 35% of the loci sit next to chromosome ends (telomere clustering). On the ToL panel, holocentric genomes score -0.03 to 0.06, and genomes with known clustering 0.4 to 5.8.
   - If informative, Hi-C confirms satellite or repeat calls, chooses among a chromosome's candidates, and calls centromeres where neither gives one. Repeat loci stay the call where Hi-C agrees (its peak within 2 Mb): they fit CENH3 domains better than the Hi-C peak. If the repeat calls themselves barely cluster (their O/E over random bins under half of Hi-C's held-out excess, as in *Eisenia*), Hi-C overrules them where they disagree; if they do cluster (*Plecotus*), disagreeing chromosomes keep the repeat call at low confidence. The genome's class confidence is high when Hi-C confirms at least three quarters of the calls.
   - Aligned reads may be CRAM (read selectively), BAM or SAM. `--hic-max-nm N` keeps reads with at most N differences from the assembly, for hybrids mapped to one parent (a mule on the donkey assembly).
   - Raw pairs (`--hic-reads`: unaligned CRAM, or FASTQ as R1,R2 file pairs) are placed by unique 21-mer minimizers of each mate's first 100 bp, with no alignment, about 2 µs per read. Exact duplicate pairs are skipped.
5. **CpG methylation** (optional, `--meth`): active centromeres are less methylated than inactive copies of the same satellite (the human CDR; in the donkey, CENP-A arrays 0.55 against 0.67 for the same families elsewhere).
   - Input: aligned reads carrying MM/ML (CRAM, BAM or SAM; e.g. `samtools fastq -T MM,ML reads.bam | minimap2 -y -ax map-hifi ASM.fa -`), or per-CpG methylation named `.bed`/`.bedmethyl` (modkit pileup, pb-CpG-tools) or `.bedgraph`/`.bg`, plain or gzip. Calls are binned at 5 kb; `--meth-mapq` sets the MAPQ floor (default 0, since satellite arrays need the MAPQ 0 reads).
   - Each candidate locus gets a step: methylation in the 500 kb flanks (outside arrays) minus inside its arrays.
   - Whether methylation is trusted is decided per genome: at least 5 calls per bin, genome mean at least 0.10, and on the chromosomes whose call is certain without it (largest locus, high confidence), methylation must pick that call at least 0.25 more often than chance, on at least 3 chromosomes.
   - If trusted, it only moves satellite calls among the centromeric families' loci. A size-only call is replaced by a candidate with a step at least 0.05, at least 0.05 above the call's, and lower methylation inside. Where Hi-C chose a smaller locus, methylation siding with the largest restores it. Calls that size and Hi-C agree on never move. Agreement adds `+meth` to the source.
   - Every call gets a core: the window inside it that falls furthest below the surrounding 1 Mb, 20 kb with deep data (reads at 10x or more, or a per-CpG table) and 50 kb with shallow reads. Methylation does not create calls: a genome-wide scan for the deepest dip does not find centromeres (in the donkey, the arms hold real dips as deep).
   - Expect few changes. In the donkey it fixed 2 of the 18 wrong calls with Hi-C and 1 of 17 without; most of the rest are satellite-free centromeres, which it cannot reach. Treat it as a tiebreaker between satellite arrays (see [Limits](#limits)).

## Outputs (`-o PREFIX`)

| File | Content |
|---|---|
| `PREFIX.centromeres.tsv` | One row per chromosome: `call` (centromere / none / holocentric; holocentric rows give the dispersed family's bp, family and unit, source `satellite` or `prior`, and a note with its arrays and spread along the chromosome, or the clade prior), start, end, satellite bp, family, period, HOR monomers and unit length, identity, `confidence` (high / medium / low), `source` (satellite / satellite+hic / repeats / repeats+hic / hic, with `+meth` where methylation agreed or chose), alternative loci, second locus bp, `repeat_peak_ratio` (the repeat peak against the next on the chromosome; `only` if alone) and `repeat_kmers`, `hic_start`/`hic_end` (Hi-C's own interval), note |
| `PREFIX.genome.tsv` | Genome class and confidence, prior, chromosomes called, centromeric families; the repeat scan (`repeat_kmers`, `repeat_held_out`, `repeat_informative` with the reason, `repeat_decision`); Hi-C enrichments (`hic_satellite_call_enrichment`, `hic_repeat_call_enrichment`, `hic_predicted_enrichment`, `hic_end_enrichment`, `hic_held_out_enrichment` with its random baseline and share of loci at ends, `hic_informative` with the reason); with `--meth`, `meth_input`, `meth_genome_mean`, `meth_certain_calls`, `meth_informative` with the reason and `meth_moved`; `subterminal_caps` (not with `--keep-caps`); `dispersed_family` when a dominant family is spread over many loci (holocentric or not, see Caller); then the family scores, whose last column `at_ends` is the share of the family's chromosomes with its largest locus at an end |
| `PREFIX.arrays.tsv` | One row per tandem array (0-based, half-open): family, strand, period, copies, identity, HOR multiplicity / unit / fraction / copy identity, GC, monomer consensus in its family's orientation, and the detector that found it (`satellite`, or `diverged` with `--diverged`) |
| `PREFIX.families.tsv` | One row per satellite family: consensus length, arrays, total bp, sequences, largest array, identity, HOR arrays, consensus |
| `PREFIX.hic.tsv` | With Hi-C, per chromosome: the satellite locus, the repeat locus and Hi-C's own locus, each with its trans enrichment against the other chromosomes' loci of the same kind; then the final call's source and interval, its distance from the Hi-C locus and whether they agree |
| `PREFIX.meth.tsv` | With `--meth`, per chromosome: the final call and source, methylation's decision (agrees / chose / restored / disagrees / not hypomethylated), the call's inside, flank and step methylation and calls, candidates and how many were scored, the candidate with the largest step, the call's core (start, end, depth) and the chromosome's deepest dip anywhere |
| `PREFIX.monomers.tsv` | With `--monomers`: every monomer copy and its identity |
| `PREFIX.holocentromeres.bed` | Holocentric genomes with a dispersed centromeric satellite (e.g. *Luzula*): that family's arrays (BED6; score = identity x 1000) |
| `PREFIX.log` | The run log (`--log FILE` puts it elsewhere), each line stamped with the clock time (UTC) and the time since the start: the provenance line, version and git commit, host and LSF job, every setting, how chromosomes were chosen, each satellite family's score breakdown, repeat candidates per chromosome, the Hi-C search, each decision with its reason, a per-chromosome table of call, source, confidence and evidence, progress every 30 s, and the wall time, CPU time and peak memory |

Each table, and the run log, starts with a provenance line, `#mm {json}`: the tool, version, git commit, command line and inputs, each input with its size and a fingerprint (xxh3 of the size and first and last MiB; `--provenance-full` hashes whole files). It has no date or host, so reruns give identical files. Readers that skip `#` lines (bedtools, `cdet eval`, DuckDB, pandas with `comment="#"`) are unaffected; `--no-provenance` or `MM_NO_PROVENANCE=1` leaves it out. `cdet eval` writes it too when its output goes to a file.

On stderr cdet prints a start line (version, command, threads, inputs and their sizes), each step with the time since the start, progress through the assembly, Hi-C and 5mC reads (redrawn on a terminal; every 30 s in an LSF log), and a summary with the wall time, CPU time, cores used and peak memory, the figure to size an LSF memory request from. `-q` leaves only warnings and errors, `-v` adds the details the run log holds, and `MM_LOG=quiet` or `MM_LOG=verbose` sets the level for every mm* tool in a pipeline. A failed run says how long it ran and what it used, then the error. This is the shared format of the mm* tools ([mm-io](https://docs.rs/mm-io)).

Chromosomes are the sequences whose FASTA description names a chromosome (ToL INSDC files do), else those at least 2% of the longest; `--min-chrom` overrides.

## Performance and accuracy

Benchmarks are in [bench/](bench/README.md); scoring uses `cdet eval`. Figures are from 2026-11-30; rows added later give their date.

| | |
|---|---|
| CHM13 active α-satellite HOR arrays | 99.9% bp recall, 99.9% precision; HOR units as published (DXZ1 12-mer, DYZ3 34-mer, D17Z1 16-mer) |
| *Arabidopsis* Kew-1 CEN178 arrays | 95% recall (gaps are ATHILA insertions), 96% precision; calls 5/5 |
| Centromere calls | CHM13 23/24 (chr3: a larger inactive array wins); maize Mo17 8/10 against CENH3 (CEN5 and CEN8 have no CentC) |
| TE centromeres, Hi-C only | *Ailanthus* 31/32, *Geum* 21/21 chromosomes overlap the CAP atlas regions |
| Six T2T apes, active α-satellite arrays (added 2026-12-12) | Chimpanzee 25/25, gorilla 24/25, bonobo 22/25 with caps set aside, which was designed on them (8, 5, 17 with `--keep-caps`); Sumatran and Bornean orangutan 24/25 and 23/25 (mean Jaccard 0.79 and 0.78), with the median dispersion term, which was designed on them (19 and 20 from the transposon route before); siamang 16/26 (mean Jaccard 0.55; added 2026-12-28) with the dispersed-family rule, which was designed on it (0/26 before, classed holocentric) |
| Five T2T apes, CENP-A domains from DiMeLo-seq on the repaired assemblies (added 2026-12-27; design data) | 117/125 (gorilla 24, bonobo 22, chimpanzee 25, both orangutans 23); with `--meth` and the lab's ONT CpG tracks, the core lies inside the 55-550 kb domain on 113 |
| *Arabidopsis*, seven accessions, CENH3 domains re-called from ChIP (held out, added 2026-12-27) | 35/35 with or without `--keep-caps`; calls cover the whole CEN178 array, of which CENH3 holds a part (mean Jaccard 0.44-0.99 per accession) |
| Mouse T2T (telocentric), minor satellite array at the chromosome start (added 2026-12-16) | C57BL/6J 15/16, CAST/EiJ 16/20, the same with `--keep-caps`; the rule that picks the better family beside a larger one was designed on them. Misses: a minor array 10 Mb in (C57BL/6J chr2), an interstitial minor array (CAST/EiJ chr1, chr2) and major satellite more than 2 Mb from the minor array (CAST/EiJ chr19, chrX) |
| Horse T2T, CENP-A domains re-called from two horses' ChIP (held out, added 2026-12-17) | 32/33 with or without `--keep-caps` (mean Jaccard 0.88); the miss is ECA11, the satellite-free centromere. Before the median dispersion term the cap rule set the 37cen satellite aside, as it starts 18 acrocentric chromosomes, and got 7/33 |
| Genome classes | 13/13 benchmark genomes; the 6 holocentric genomes in a 26-genome ToL panel show no centromere clustering |
| Speed, Kew-1 (135 Mb) | 2.7 s on 16 threads; 19 CPU-s, against FasTAN 69 and TRASH_2 9,852 |
| Speed, CHM13 (3.1 Gb) | about 1 min on 24 threads, 2.4 GB (1.1 GB on 4 threads) |
| Hi-C from raw pairs | Kew-1 352M pairs in 1 min 9 s, *Geum* 461M in 2 min 6 s (24 threads, whole `cdet call`) |
| CpG methylation | Donkey (one mule HiFi cell, ~1.7x per haplotype): 13 -> 15/31 CENP-A domains with Hi-C, 14 -> 15 without, none lost, in 0.2.0 (measured on the genome the rules were tuned on; see Limits; since 0.4.0's caller changes 14/31 both ways); cores inside the domain on 14 of 15 hits; mule BAM (7.6 GB) read in 32 s on 7 threads. CHM13 public CpG track: judged uninformative, calls unchanged |

## Limits

- **Only candidates.** Centromere identity is epigenetic. Sequence and Hi-C propose candidates, and cannot tell an active array from an inactive one. CpG methylation can in principle, but in practice it helps little (below).
- **CpG methylation helps little.** In the donkey it brought the calls from 13 to 15 of 31 with Hi-C and from 14 to 15 without. It cannot help the 15 satellite-free centromeres that make up most of the misses: it only moves satellite calls, and a genome-wide scan for the deepest methylation dips found 1 centromere in 31. At low depth many loci have too few calls to score (200 inside and 200 in the flanks), and an unscored locus can be neither chosen nor overruled: in donkey EAS15 the locus Hi-C chose was too small to score, so methylation could not restore the right one. The cores in `PREFIX.meth.tsv` are reported only; they do not change a call's coordinates.
- **CpG methylation is barely tested.** The donkey is the only genome with both 5mC and centromere truth it has been run on, at about 1.7x per haplotype from one mule HiFi cell. One of its rules (a new candidate must also be less methylated inside) was added after the first donkey run swapped a correct call for a wrong one, so the +2 is measured on the genome it was tuned on, and the thresholds have had no other genome to check them. The human control failed: the public CHM13 CpG track shows no centromere dip regions, so cdet judged it uninformative and changed nothing. It is untested on plants, where PacBio HiFi carries CpG calls only and CHG and CHH methylation go unused. Reads with hard clips are skipped, so minimap2's supplementary alignments are lost unless it is run with `-Y`.
- **Transposon-based centromeres** are called from sequence when one repeat family marks them (einkorn 7/7 CENH3 domains, *Geum* 21/21 and *Ailanthus* 31/32 CAP regions, all with the repeat loci). Peaks span the centromeric repeat region, which can be wider than the active domain (einkorn 10-15 Mb against 5 Mb CENH3) or sit beside it (maize CEN5 and CEN8, 1.5 Mb). Repeat-free centromeres can only come from Hi-C, and only where they cluster: in the donkey (mule Omni-C), Hi-C clustering finds 9 of 15 satellite centromeres but 4 of 16 satellite-free ones, with or without `--hic-max-nm 0`, so its young centromeres seem not to join the cluster.
- **Apes.** With `--keep-caps`, chimpanzee, gorilla and bonobo calls go to their subterminal StSat caps. In the orangutans the alpha satellite has 1-4 major loci on most chromosomes but 12-36 along the acrocentrics' short arms. While the dispersion term used the mean (10 loci per chromosome) it scored 0.20-0.22, below the satellite bar, and calls came from the transposon route (19 and 20 of 25 active arrays); with the median it scores 0.72-0.74 and the calls hit 24 and 23. The median was chosen on these two genomes. The siamang's alpha satellite lies in blocks at both ends of 23 of its 26 chromosomes, larger than its active arrays, with about 5 major loci per chromosome between them. Until the dispersed-family rule it was classed holocentric, with no calls. Setting aside each chromosome's outer 5% and calling the largest remaining locus hits 16 of 26 active arrays. The rule and its 5% were set on this one genome, and the count moves with the zone (in a prototype 11, 14, 15 and 19 for zones of 3, 4, 5 and 6%), so its calls are low confidence. Half the active arrays are 10-400 kb, and neither array size nor identity singles them out from the other interior alpha loci.
- **Setting caps aside and telocentric genomes.** On the mouse T2T assemblies (C57BL/6J and CAST/EiJ, Keane et al. 2025) the minor satellite, where the centromere is, sits at the chromosome end and looks like a cap. The pericentromeric major satellite also scores as a satellite, and its largest locus usually starts more than 1 Mb from the end. So the minor satellite is kept only through the 250 kb abutment rule. Its largest locus lies within 250 kb of a major-satellite locus on 16 of 16 chromosomes in C57BL/6J and 14 of 19 in CAST/EiJ (gaps up to 553 kb). With the rule, both mice's calls are identical to runs with `--keep-caps`. The threshold was set on these two genomes and the apes (ape caps: gorilla's nearest gap is 283 kb), with no held-out telocentric genome. A telocentric genome whose centromeric satellite lies further from its pericentromeric one would still lose it. The rule costs the donkey part of the cap rule's gain. Its cap family F5 lies within 250 kb of another satellite family on 7 of 13 chromosomes and is kept, so two satellite-free chromosomes get wrong high-confidence calls again. Scored against the minor satellite array at each chromosome's start (bench kind `minor_cen`), the mice hit 15/16 and 16/20 with the rule or with `--keep-caps` (12/16 and 17/20 before the median dispersion term and the region rule below), and 1/16 and 1/20 with the earlier rule. The paper's centromere regions (Supp Table 13), mostly major satellite, scored the earlier rule higher (CAST/EiJ 20/20 against 8/20): a loose region truth can reward the wrong answer.
- **Several centromeric families on one chromosome.** The mouse major satellite (pericentromeric) is a centromeric family beside the minor satellite in C57BL/6J, and in CAST/EiJ once the dispersion term uses the median (0.46 against a bar of 0.455). Its blocks are larger, so they took the calls. The region rule moves a call to the higher-scoring family's major locus within 2 Mb (chained) of the largest locus: C57BL/6J 12 -> 15/16 minor arrays. But in CAST/EiJ major-satellite blocks more than 2 Mb from the minor array still take chr19 and chrX (17 -> 16/20), and in the donkey the rule moves one CENP-A call to a higher-scoring family's locus 1.6 Mb away (14 -> 13/31). The rule and its 2 Mb were set on the mice. Only major loci (at least 20 kb) count: on *Juncus*' 9-12 Mb chromosomes, 1-3 kb arrays of its better family would otherwise take calls from 44-237 kb loci. Calls it moves are low confidence.
- **Holocentric genomes without a satellite** (e.g. Lepidoptera) need `--lineage`. Without it they can come out as low-confidence satellite calls.
- **Thresholds** were set on about a dozen genomes. Hi-C results vary slightly between runs, because the duplicate filter runs in parallel.
- **Hi-C CRAMs:** most ToL Hi-C CRAMs from 2022 to mid-2025 hold read 1 only (`bwa-mem2 -p` with two FASTQs). With `--hic` their contacts come from chimeric reads; `--hic-reads` on the raw pairs gives far more.

## Layout

| Path | |
|---|---|
| `src/` | `cdet` binary: `caller.rs`, `hic.rs`, `place.rs` (Hi-C read placer), `eval.rs` |
| `bench/` | truth sets, comparator timings, ToL panel, scoring scripts |

License: MIT.
