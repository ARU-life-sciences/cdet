# cdet

Fast centromere detection for eukaryotic genome assemblies, in Rust.

The workspace has two crates:

- `satin/`: a standalone library that finds satellite (tandem-repeat) arrays and describes their structure: monomer consensus, period, per-copy identity, higher-order repeats (HORs) and families across sequences. It depends only on rayon and takes sequences as bytes.
- `cdet` (this directory): the command-line tool. It reads FASTA with mmft, CRAM with [mmst](../mmst), and adds the centromere caller and Hi-C evidence.

```
cdet arrays ASM.fa.gz -o PREFIX [--monomers]   # PREFIX.arrays.tsv, PREFIX.families.tsv
cdet call   ASM.fa.gz -o PREFIX [--lineage 'Insecta;Lepidoptera']
                                               # adds PREFIX.centromeres.tsv, PREFIX.genome.tsv
cdet call   ASM.fa.gz -o PREFIX --hic ALIGNED.cram        # Hi-C evidence from aligned reads
cdet call   ASM.fa.gz -o PREFIX --hic-reads RAW.cram      # or from raw read pairs, placed here
cdet eval   --truth T.bed --kinds array --calls PREFIX.centromeres.tsv [--arrays PREFIX.arrays.tsv]
```

Hi-C evidence comes from centromere clustering: trans contacts between centromeres. It checks the satellite calls and calls centromeres where no satellite does (TE-based centromeres). `--hic-reads` takes raw, unaligned read pairs (for example the Tree of Life `genomic_data/<specimen>/hic-arima2/*.cram`). Each mate's first 100 bases are placed by looking up the assembly's unique 21-mer minimizers (`src/place.rs`), with no alignment. That runs at about 3.5 million pairs a second on 24 threads, so a whole library takes two to three minutes. `--hic-mapper rammap` uses rammap's short-read chaining instead, which is about 50 times slower.

`docs/cdet_scoping.pdf` describes the design. `bench/` holds the benchmark set: `manifest.tsv`, truth BEDs and scoring scripts (`bench/scripts/score_arrays.py`, `score_calls.py`).
