# Changelog

## 0.1.0 (Heteromera)

First release of `cdet` and of `mmsat`, its satellite engine.

- `cdet call`: per-chromosome centromere calls from satellite arrays, from transposon families concentrated in one locus per chromosome, and from Hi-C nuclear clustering. Classifies the genome as satellite, transposon, Hi-C-only, holocentric or no satellite centromere.
- Hi-C input from aligned CRAM, BAM or SAM (`--hic`, via mmst 0.2.2) or from raw read pairs in CRAM or FASTQ (`--hic-reads`, placed by unique minimizers, duplicate pairs skipped). Hi-C informativeness is judged by an out-of-sample test, so genomes whose centromeres do not cluster are not moved by it. `--hic-max-nm` for hybrids.
- `cdet arrays`: satellite arrays only, with monomer consensus, period, higher-order repeats and homogeneity (`--monomers`).
- `cdet eval`: compares calls with a truth BED.
- Outputs per prefix: centromere calls, arrays, repeat and Hi-C evidence, and a run log (`PREFIX.log`) with every setting and decision.
- `mmsat`: standalone library for tandem-repeat array detection, consensus, monomer decomposition and higher-order-repeat structure; depends only on rayon.
