# cdet

Fast centromere detection for eukaryotic genome assemblies, in Rust.

The workspace has two crates:

- `satin/`: a standalone library that finds satellite (tandem-repeat) arrays and describes their structure: monomer consensus, period, per-copy identity, higher-order repeats (HORs) and families across sequences. It depends only on rayon and takes sequences as bytes.
- `cdet` (this directory): the command-line tool. It reads FASTA with mmft and adds the centromere caller.

```
cdet arrays ASM.fa.gz -o PREFIX [--monomers]   # PREFIX.arrays.tsv, PREFIX.families.tsv
cdet call   ASM.fa.gz -o PREFIX [--lineage 'Insecta;Lepidoptera']
                                               # adds PREFIX.centromeres.tsv, PREFIX.genome.tsv
```

`docs/cdet_scoping.pdf` describes the design. `bench/` holds the benchmark set: `manifest.tsv`, truth BEDs and scoring scripts (`bench/scripts/score_arrays.py`, `score_calls.py`).
