# Raw truth sources (downloaded 2026-11-30 during cdet scoping and benchmark build)

Third-party files (journal supplements, database exports) are not in the
repository: download each into this directory from the source below, then
run `scripts/build_truth.py`. The files made here (`*_recalled_*`, the
einkorn table transcribed from Ahmed et al. 2023 Supp Table 6) are included,
as are the truth BEDs built from all of them (`bench/truth/`).

| File | Source | Content |
|---|---|---|
| wlodzimierz2023_nature_arabidopsis_S3_cen178_arrays.xlsx | Wlodzimierz et al. 2023 Nature, 41586_2023_6062_MOESM5_ESM = Supp Table 3 (fetched 2026-11-30 18:15) | CEN178 array regions (chr, region, start, end, width), 66 A. thaliana accessions; Kew-1 rows name `ddAraThal4.1.primary.fa` (= ToL ddAraThal4.1, GCA_933208065.1) |
| wlodzimierz2023_nature_arabidopsis_S1_assembly_metadata.xlsx | same paper, MOESM3 = Supp Table 1 | Assembly/sequencing metadata per accession. This file was first saved under the S3 name by mistake; renamed 2026-11-30. Kew-1 scaffold length 136,757,799 = sum of the five ddAraThal4.1 chromosomes |
| mo17_t2t_natgenet2023_supp_cenh3_centc.xlsx | Chen et al. 2023 Nat Genet Mo17 T2T, 41588_2023_1419_MOESM4_ESM | Supp Table 8 CentC arrays, Supp Table 11 CENH3 ChIP domains (GCA_022117705.1); 0-based (telomere rows run 0..chromosome length) |
| matasucre2024_luzula_sourcedata_fig1f_cenh3_units.xlsx | Mata-Sucre et al. 2024 Nat Commun, Source Data 41467_2024_53944_MOESM13_ESM | 358 CENH3 units (sheet Fig. 1f) on the authors' assembly (HiC_scaffold_1-6 = Chr5,3,2,6,4,1; 468 Mb, Zenodo 14007621, refused to farm downloads with 403). Not lpLuzSylv1.1, so not lifted |
| luzula_cenh3_units_recalled_lpLuzSylv1.1.bed | made here: /lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/luzula/recall_cenh3.sh, the authors' pipeline (github.com/437364/Repeat-based-holocentromeres-of-Luzula-sylvatica) on ENA PRJNA1135980 SRR29833401 (CENH3) vs SRR29833397 (A-beads no-antibody) | 220 CENH3 units on lpLuzSylv1.1, BED3, 0-based; single replicate, see bench/README.md |
| scerevisiae_SGD_features.tab | downloads.yeastgenome.org/curation/chromosomal_feature/SGD_features.tab | point centromeres (CEN features), R64, 1-based |
| spombe_pombase.gff3.gz | PomBase GFF3 | regional_centromere, central_core, inner repeats; nuclear sequence = ASM294v2 |
| calbicans_A22_chromosomal_feature.tab | CGD C_albicans_SC5314_A22_current_chromosomal_feature.tab (version A22-s09-m01-r01) | Cse4 centromeres, both haplotypes |
| chm13v2.0_censat_v2.1.bed | s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/chm13v2.0_censat_v2.1.bed (newest on the bucket, 2026-11-30) | T2T censat annotation, UCSC names, 0-based BED9; live HORs named `...H#L` |
| cap_atlas_genome_classes.tsv | github.com/vlothec/193centromeres te_and_gap_analysis/additional_info/dtol_plant_attributes.txt (code repo of the CAP atlas, bioRxiv 10.64898/2026.09.17.752431) | Per-genome centromere class for 193 atlas genomes (Satellite 78, Transposon 54, Holocentric 23, Holocentric+sat 6, Mixed 14, Unknown 18) with centromeric satellite names; silver-standard class labels (rows after 193 are blank) |
| cap_atlas_te_centromere_coords.tsv | same repo, additional_info/{drAilAlti1,drGeuUrba1,drMalDome5,drMalSylv7}_cent.coord, concatenated with a genome column | Author-drawn TE centromere regions (SUPER_N names, rounded to 1 kb). Geum and Ailanthus turned into truth BEDs; the Malus pair are not, because ToL has moved to drMalDome5.3 / drMalSylv7.3 and the coordinates' version is unknown |

| ahmed2023_einkorn_supp_table6_cenh3_centromeres.tsv | Ahmed et al. 2023 Nature (einkorn), Supplementary Information PDF 41586_2023_6389_MOESM1_ESM (static-content.springer.com, fetched 2026-12-01), Supp Table 6 on p. 30, transcribed | CENH3 ChIP-seq centromere boundaries (Mb, 100 kb resolution) for the 7 chromosomes of TA299 and TA10622 (chrNA_<acc> names). The SI PDF and MOESM4 (Supp Table 7: ChIP/input per 100 kb window, both replicates) are kept on Lustre in `cdet/truth_downloads/einkorn/paper/` |
| donkey_cenpa_domains_recalled_EquAss-T2T_v2.tsv | made here: /lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/donkey_cenpa/ (`map_cenpa.sh`, `call_domains.py`, `merge_domains.py`; inputs in `samples.tsv`) from CENP-A ChIP + input of donkeys A, B (PRJNA385275: SRR5515970/SRR5516015, SRR5515973/SRR5515972) and C, D (PRJNA1354467: SRR35896954/SRR35896953, SRR35896952/SRR35896951), mapped to RefSeq GCF_041296235.1; satellite arrays from equinegenomics.uky.edu `EquidT2TResources/EquAss-T2T_v2_*_chr.bed` (copies in `cdet/truth_downloads/donkey/uky_satellites/`); paper full text and supplement zip (Europe PMC PMC13477059: Document S1 = mmc1.pdf with Supp Figs 5-6, image-only PDFs) in `cdet/truth_downloads/donkey/paper/` | One CENP-A domain per chromosome (31 rows, NC_ names): span of the four individuals' domains, status satellite-free or satellite family, and each individual's domain and fold enrichment; see bench/README.md |
| horse_cenpa_domains_recalled_T2T-horse1.0.tsv | made here: /lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/horse_cenpa/ (`map_cenpa.sh` / `map_cenpa3.sh`, `call_domains.py`, `merge_domains.py ... DS`; inputs in `samples.tsv`; `fetch_prefix.sh` and `fetch_range.sh` fetched four of the eight runs' first 8M pairs on farm22, because ENA downloads from compute nodes kept failing at the proxy) from CENP-A ChIP + input of horses A, C, D and S (PRJNA385275, Nergadze et al. 2018: SRR5515968/SRR5515969, SRR5515991/SRR5515980, SRR5516014/SRR5516013, SRR5516011/SRR5516002), mapped to GenBank GCA_052818215.1 (T2T-horse1.0) | One row per chromosome from horses D and S (chrom, chr, start, end, name, length, status, family, individuals, per-individual domains with fold, left out, and `not_used`: the weakly enriched horses A and C) |
| horse_sat_arrays_blast_T2T-horse1.0.tsv | made here: `horse_cenpa/sat/` (`blast.sh`: blastn of X70916.1 (37cen), AY029358.1 (37c), JX026961.1 (EC137), AJ889250.1 (cen1) and X63460.1 (sat227) against T2T-horse1.0; `arrays.py`: hits merged across < 20 kb, arrays >= 10 kb) | Horse satellite arrays (chromosome, start, end, family, chr, covered bp, hits, mean identity) |
| `<asm>_CenSat_v2.0.bed` (mGorGor1_v2.0, mPanPan1_v2.0, mPanTro3_v2.0, mPonAbe1_v2.0, mPonPyg2_v2.0, mSymSyn1_v2.1) | genomeark.s3.amazonaws.com/species/<Genus_species>/<asm>/assembly_curated/<asm>_v2.x_CenSat_v2.0.bb (T2T-Primates, CC0; fetched 2026-12-11), converted with `bigBedToBed` (kentUtils 492, /software/treeoflife/custom-installs/bin/kentUtils/492/); copies of the .bb in `cdet/truth_downloads/primates/` on Lustre | CenSat v2.0 satellite annotation, both haplotypes, 0-based BED9; the active alpha HOR array per chromosome named `active_hor(...)` (colour 153,0,0). Primary assemblies from the same `assembly_curated/` folders, md5-checked against `files.md5` (siamang `files.md5.txt`) |
| keane2025_natgenet_mouse_t2t_supp_tables.xlsx | Keane et al. 2025 Nat Genet (CC BY 4.0), 41588_2025_2367_MOESM3_ESM = Supplementary Tables 1-21, static-content.springer.com/esm/art%3A10.1038%2Fs41588-025-02367-z/MediaObjects/41588_2025_2367_MOESM3_ESM.xlsx (fetched 2026-12-13) | ST13 centromere regions per chromosome (C57BL/6J, CAST/EiJ T2T); ST10 major/minor satellite bp per chromosome |
| mouse_minor_sat_arrays_blast_X14462.tsv | made here: /lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/mouse_caps/minor/ (`blast.sh`: blastn of GenBank X14462 against both assemblies; `arrays.py`: hits merged across < 20 kb, arrays >= 10 kb) | Minor satellite arrays (strain, accession, chromosome, start, end, covered bp, hits, mean identity) |

The CAP atlas per-genome centromere coordinates for all 193 genomes are in the paper's "Supplemental Data 1",
which was not available from bioRxiv on 2026-11-30 (no supplementary files listed) and is not in either repo.

Searched but not found: a CHM13 CENP-A CDR BED (not on the T2T S3 bucket, UCSC hs1 hub or the T2T browser hub).
The Eichler lab publishes CDR-Finder v1.3 calls for the five non-human ape T2Ts as bigBed at
eichlerlab.gs.washington.edu/help/glogsdon/t2t_primates/frozen_repaired_assemblies_cdr-finder/v1.3/
(mGorGor1, mPanPan1, mPanTro3, mPonAbe1, mPonPyg2; plus `..._cenp-a_cutnrun/` and `..._hor_array_coordinates/`
in the parent directory). For CHM13 itself a CDR set would have to be called (CDR-Finder or centrodip on the
T2T ONT methylation).

Searched but not usable: goat T2T-goat2.0 (Wu et al. 2024 Nat Commun). The paper gives no
centromere coordinates; its centromere regions come from where SatI and SatII lie. Its only CENP-A data are a
phospho-CENP-A (Ser7) ChIP and input from one goat (SRR29611990, SRR29611985). Mapped here as for the donkey
(`cdet/goat/` on Lustre, 20M pairs each, 10 kb bins at MAPQ >= 0), the ChIP is not enriched anywhere: SatI 0.91x
and SatII 0.97x input against 1.01x on the arms, and the best 100 kb window in the first 10 Mb of any chromosome is
1.54x, below the arms' best (1.81x). Ser7 phosphorylation is a mitotic mark, which may be why. BLAST of SatI (X57335.1
and two sheep SatI) and SatII (U24092.1) gives 120 Mb of SatI (the paper: 118 Mb) and one SatII array per autosome,
but with no CENP-A signal there is no way to say which part of each block is centromeric, so the goat is not in the
benchmark.

Not yet fetched: HG002 cenSat, P. falciparum 3D7, HGSVC3,
Drosophila CUT&Tag peaks, chicken GGswu, garlic, M. oryzae, Cryptococcus, C. elegans.
