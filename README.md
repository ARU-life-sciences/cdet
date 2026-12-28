# cdet

cdet is a command-line tool that finds the centromeres in a eukaryotic genome assembly (FASTA) and writes one call per chromosome, plus a genome class, as TSV. It works from sequence (satellite arrays, transposon families) and can add Hi-C and CpG methylation. An *Arabidopsis* genome takes 19 CPU-seconds, against 9,852 for TRASH_2.

- Satellite centromeres: CHM13 23/24, five T2T apes 117/125 CENP-A domains.
- Held-out CENH3/CENP-A truth: seven *A. thaliana* 35/35, horse 32/33.
- Transposon centromeres: einkorn 7/7, *Ailanthus* 31/32, *Geum* 21/21.

## Install

```sh
cargo install cdet                                   # or a binary: https://github.com/ARU-life-sciences/cdet/releases
git clone https://github.com/ARU-life-sciences/cdet && cd cdet && cargo build --release   # target/release/cdet
```

Building needs Rust 1.91 or later. Release binaries are for Linux x86_64 and macOS (arm64, x86_64).

## Usage

```sh
mkdir -p out                                                    # cdet does not create the output folder
cdet call ASM.fa.gz -o out/ASM                                  # sequence only
cdet call ASM.fa.gz -o out/ASM --hic ALIGNED.cram               # + Hi-C from aligned reads (CRAM, BAM or SAM)
cdet call ASM.fa.gz -o out/ASM --hic-reads R1.fq.gz,R2.fq.gz    # + Hi-C from raw read pairs (FASTQ or unaligned CRAM)
cdet call ASM.fa.gz -o out/ASM --meth HIFI_5MC.bam              # + CpG methylation (aligned reads with MM/ML)
cdet call ASM.fa.gz -o out/ASM --meth CPG.bedmethyl.gz          # ... or per-CpG (modkit, pb-CpG-tools, bedGraph)
cdet call ASM.fa.gz -o out/ASM --lineage 'Insecta;Lepidoptera'  # + clade prior (holocentric clades)
cdet arrays ASM.fa.gz -o out/ASM --monomers                     # satellite arrays only, with every monomer
cdet eval --truth T.bed --kinds cenpa --calls out/ASM.centromeres.tsv   # score calls against truth
```

FASTA may be plain, gzip, BGZF or zstd. Threads default to all cores, or to an LSF job's slots; `-j` sets them.

| Command | What it does |
|---|---|
| `call` | Genome class and one centromere call per chromosome (runs `arrays` too) |
| `arrays` | Satellite arrays: monomer consensus, period, HORs, families |
| `eval` | Scores arrays or calls against truth intervals (BED6 plus a kind column) |
| `repeats` | Experimental: interspersed repeats concentrated in one locus per chromosome |

Options of `call` worth knowing (`cdet call -h` lists all):

| Option | Use |
|---|---|
| `--hic`, `--hic-reads` | Hi-C: confirms calls, chooses among candidates, finds centromeres without a satellite where they cluster |
| `--hic-max-nm N` | Keeps Hi-C reads with at most N differences, for a hybrid mapped to one parent |
| `--meth` | CpG methylation: chooses among satellite arrays and reports each call's least methylated core |
| `--lineage` | Taxon names separated by `;`, for the clade prior (e.g. Lepidoptera, Cyperaceae, *Luzula*: holocentric) |
| `--keep-caps` | Keeps subterminal satellite caps as candidates (by default they are set aside) |
| `--min-chrom` | Treats sequences of at least this many bp as chromosomes |
| `--no-repeats` | Skips the scan for a centromeric transposon family |
| `-q`, `-v`, `--log FILE` | Less or more on stderr; a run log elsewhere than `PREFIX.log` |

How each step works, with the evidence behind its rules: [docs/method.md](docs/method.md).

## Output

`call` and `arrays` write tables named after `-o PREFIX`. Coordinates are 0-based, half-open, as in BED. Nothing goes to stdout except `eval`'s scores.

| File | Content |
|---|---|
| `PREFIX.centromeres.tsv` | One row per chromosome: call (centromere, none or holocentric), start, end, satellite bp, family, period, HOR, identity, confidence, source (satellite, repeats, hic, with `+hic` or `+meth`), alternative loci, note |
| `PREFIX.genome.tsv` | Genome class and confidence, centromeric families, the repeat, Hi-C and methylation decisions with their reasons, and every family's score |
| `PREFIX.arrays.tsv` | One row per tandem array: family, strand, period, copies, identity, HOR structure, GC, monomer consensus |
| `PREFIX.families.tsv` | One row per satellite family: consensus, arrays, total bp, largest array, identity |
| `PREFIX.hic.tsv`, `PREFIX.meth.tsv` | With `--hic` or `--meth`: per chromosome, the evidence and the decision |
| `PREFIX.monomers.tsv` | With `--monomers`: every monomer copy and its identity |
| `PREFIX.holocentromeres.bed` | Holocentric genomes with a centromeric satellite: that family's arrays (BED6) |
| `PREFIX.log` | The run log: settings, each family's score, each decision and its reason |

Each table starts with a provenance line, `#mm {json}`: tool, version, command and input fingerprints, with no date, so reruns give identical files. `--no-provenance` leaves it out. Every column of every file: [docs/output.md](docs/output.md).

## Performance

| Truth (data) | Calls hitting the truth |
|---|---|
| CHM13 active α-satellite HOR arrays (CenSat) | 23/24 chromosomes; arrays 99.9% bp recall, 99.9% precision |
| *A. thaliana* Kew-1 CEN178 arrays | 5/5; arrays 95% recall, 96% precision |
| Seven *A. thaliana* accessions, CENH3 ChIP (held out) | 35/35 |
| Horse T2T, CENP-A ChIP (held out) | 32/33 (the miss is ECA11, which has no satellite) |
| Five T2T apes, CENP-A DiMeLo-seq | 117/125; with `--meth`, the core lies inside the domain on 113 |
| Six T2T apes, active α-satellite arrays (CenSat) | chimpanzee 25/25, gorilla 24/25, bonobo 22/25, orangutans 24/25 and 23/25, siamang 16/26 |
| Mouse T2T (telocentric), minor satellite arrays | C57BL/6J 15/16, CAST/EiJ 16/20 |
| Maize Mo17 and einkorn, CENH3 ChIP | Mo17 8/10 (CEN5 and CEN8 have no CentC); einkorn 7/7 from its transposon family |
| *Ailanthus* and *Geum*, CAP atlas regions | 31/32 and 21/21, from transposon families |
| Donkey T2T, CENP-A ChIP | 13/31 (15 of its centromeres have no satellite) |

A hit is a call overlapping the truth interval, scored with `cdet eval`; truth sets and scripts are in [bench/](bench/README.md), per-genome detail in [docs/accuracy.md](docs/accuracy.md). Speed: *A. thaliana* Kew-1 (135 Mb) takes 2.7 s on 16 threads, 19 CPU-s against 69 for FasTAN and 9,852 for TRASH_2. CHM13 (3.1 Gb) takes about 1 minute on 24 threads in 2.4 GB. A whole call with 352 million raw Hi-C read pairs (Kew-1) takes 1 min 9 s on 24 threads.

## Limitations

- Calls are candidates: sequence and Hi-C cannot tell an active array from an inactive copy (CHM13 chr3).
- Satellite calls span the whole array, often wider than the CENH3 or CENP-A domain (*A. thaliana* Jaccard 0.44-0.99).
- Centromeres without a satellite or repeat family come only from Hi-C, and only where they cluster (donkey: 4 of 16).
- CpG methylation has been tested on one genome (donkey, about 1.7x per haplotype) and moved few calls; plants are untested.
- Holocentric genomes without a satellite (e.g. Lepidoptera) need `--lineage`.
- Several rules were set on the genomes they are scored on (caps: apes and mice; the dispersed-family rule: the siamang); the held-out sets are the horse and the seven *A. thaliana* accessions.
- Most Tree of Life Hi-C CRAMs from 2022 to mid-2025 hold read 1 only; use `--hic-reads` on the raw pairs.

Each limitation, with its evidence: [docs/accuracy.md](docs/accuracy.md#limits).

## More

- Chromosomes are the sequences whose FASTA description names a chromosome, else those at least 2% of the longest.
- On stderr cdet prints a start line, each step, progress and a summary with wall time, CPU time and peak memory, the figure to size a cluster memory request from. `MM_LOG=quiet` or `MM_LOG=verbose` sets the level for every mm* tool in a pipeline.
- Hi-C results can vary slightly between runs, because the duplicate filter runs in parallel.
- `--trim-ends` and `--diverged` refine satellite arrays (the second is about 4.5 times slower); neither changed a call on the benchmark.

## Citation and related tools

- [mmsat](https://docs.rs/mmsat): the satellite array engine, a separate library.
- [mmft](https://docs.rs/mmft), [mmst](https://docs.rs/mmst), [mm-io](https://docs.rs/mm-io): FASTA, CRAM/BAM/SAM input, and the logging and provenance format.
- [TRASH_2](https://github.com/vlothec/TRASH_2) and [FasTAN](https://github.com/thegenemyers/FASTAN): satellite array finders, timed against cdet above.
- [CAP](https://github.com/vlothec/CAP): centromere atlas whose regions are the truth for *Ailanthus* and *Geum*.

## Licence

MIT.
