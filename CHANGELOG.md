# Changelog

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
