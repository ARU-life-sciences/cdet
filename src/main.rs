mod caller;
mod eval;
mod hic;


use anyhow::{Context, Result};
use clap::{Args, Parser, Subcommand};
use mmsat::{Engine, Params, Report, Sequence};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

/// cdet: fast centromere detection for eukaryotic genome assemblies.
#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Call centromeres: genome class plus one call per chromosome (runs `arrays` too)
    Call(CallArgs),
    /// Find satellite (tandem-repeat) arrays: consensus, monomers, HORs, families
    Arrays(ArraysArgs),
    /// Score arrays or centromere calls against truth intervals (BED6 + kind)
    Eval(EvalArgs),
}

#[derive(Args)]
struct EvalArgs {
    /// Truth BED: chrom, start, end, name, score, strand, kind
    #[arg(long)]
    truth: PathBuf,
    /// Truth kinds to score against, comma-separated (e.g. active_hor, array, cenh3)
    #[arg(long, value_delimiter = ',')]
    kinds: Vec<String>,
    /// PREFIX.centromeres.tsv to score calls
    #[arg(long)]
    calls: Option<PathBuf>,
    /// PREFIX.arrays.tsv to score arrays
    #[arg(long)]
    arrays: Option<PathBuf>,
    /// Family to score arrays of ("auto": the one covering most truth)
    #[arg(long, default_value = "auto")]
    family: String,
    /// Truth kinds counted as correct for array precision (default: --kinds)
    #[arg(long, value_delimiter = ',')]
    precision_kinds: Vec<String>,
    /// A call this close (bp) to truth counts as within tolerance
    #[arg(long, default_value_t = 1_000_000)]
    tol: usize,
    /// One line per truth interval or chromosome
    #[arg(short, long)]
    verbose: bool,
}

#[derive(Args)]
struct CommonArgs {
    /// Assembly FASTA (plain, gzip, BGZF or zstd)
    fasta: PathBuf,
    /// Output prefix
    #[arg(short, long)]
    out: PathBuf,
    /// Also write PREFIX.monomers.tsv (one row per monomer copy)
    #[arg(long)]
    monomers: bool,
    /// Threads (default: $LSB_DJOB_NUMPROC, else all cores)
    #[arg(short = 'j', long)]
    threads: Option<usize>,
    /// Sequence held in memory at once (Mb); a longer chromosome is taken whole
    #[arg(long, default_value_t = 500)]
    batch_mb: usize,
    #[command(flatten)]
    engine: EngineArgs,
}

#[derive(Args)]
struct ArraysArgs {
    #[command(flatten)]
    common: CommonArgs,
}

#[derive(Args)]
struct CallArgs {
    #[command(flatten)]
    common: CommonArgs,
    /// Lineage as taxon names separated by ';' (e.g. from GoaT or ENA), for the clade prior
    #[arg(long)]
    lineage: Option<String>,
    /// Treat sequences of at least this many bp as chromosomes (default: FASTA
    /// descriptions naming a chromosome, else >= 2% of the longest)
    #[arg(long)]
    min_chrom: Option<usize>,
    /// Hi-C alignments (CRAM 3.0/3.1, sequence names as in the assembly): writes PREFIX.hic.tsv
    #[arg(long)]
    hic: Option<PathBuf>,
    /// Minimum MAPQ for Hi-C contacts
    #[arg(long, default_value_t = 10)]
    hic_mapq: u8,
    /// Raw Hi-C read pairs (unaligned CRAM, mates adjacent), placed here by
    /// unique minimizers; instead of --hic
    /// (several files, comma-separated, go into one map)
    #[arg(long, conflicts_with = "hic", value_delimiter = ',')]
    hic_reads: Vec<PathBuf>,
    /// With --hic-reads: stop after this many read pairs (0: all)
    #[arg(long, default_value_t = 0)]
    hic_pairs: u64,
    /// With --hic-reads: place the first this many bases (5' end) of each mate
    #[arg(long, default_value_t = 100)]
    hic_trim: usize,
    /// With --hic-reads: keep duplicate read pairs (default: skip pairs whose
    /// first 32 bases on both mates were seen before)
    #[arg(long)]
    hic_keep_dup: bool,
}

#[derive(Args)]
struct EngineArgs {
    /// k-mer size for the repeat scan (4-13)
    #[arg(long, default_value_t = 11)]
    k: usize,
    /// Longest period looked for (bp)
    #[arg(long, default_value_t = 10_000)]
    max_period: u32,
    /// Shortest array reported (bp)
    #[arg(long, default_value_t = 1_000)]
    min_len: usize,
    /// Fewest monomer copies in an array
    #[arg(long, default_value_t = 3)]
    min_copies: usize,
    /// Copies less alike than this to the consensus count against an array
    #[arg(long, default_value_t = 0.65)]
    min_identity: f64,
    /// Consensus identity for two arrays to share a family
    #[arg(long, default_value_t = 0.7)]
    family_identity: f64,
}

impl EngineArgs {
    fn params(&self) -> Params {
        Params {
            k: self.k,
            max_period: self.max_period,
            min_len: self.min_len,
            min_copies: self.min_copies,
            min_identity: self.min_identity,
            family_identity: self.family_identity,
            ..Params::default()
        }
    }
}

fn threads(t: Option<usize>) -> usize {
    t.or_else(|| std::env::var("LSB_DJOB_NUMPROC").ok().and_then(|v| v.parse().ok()))
        .unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1))
        .max(1)
}

fn with_suffix(prefix: &Path, suffix: &str) -> PathBuf {
    let mut s = prefix.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}

fn create(prefix: &Path, suffix: &str) -> Result<BufWriter<File>> {
    let p = with_suffix(prefix, suffix);
    Ok(BufWriter::new(File::create(&p).with_context(|| format!("creating {}", p.display()))?))
}

/// Streams the assembly through the engine in batches of about
/// `--batch-mb` Mb (only one batch of sequence in memory), then writes the
/// array outputs. Returns the FASTA descriptions too.
fn run_arrays(a: &CommonArgs) -> Result<(Vec<String>, Report, Instant)> {
    let nt = threads(a.threads);
    rayon::ThreadPoolBuilder::new().num_threads(nt).build_global()?;
    let p = a.engine.params();
    anyhow::ensure!((4..=13).contains(&p.k), "--k must be 4-13");
    let t0 = Instant::now();
    let mut rd = mmft::open_with_threads(&a.fasta, nt.clamp(1, 8))
        .with_context(|| format!("opening {}", a.fasta.display()))?;
    let mut e = Engine::new(p);
    let (mut batch, mut batch_bp, mut descs, mut total) = (Vec::new(), 0usize, Vec::new(), 0usize);
    let limit = a.batch_mb.max(1) * 1_000_000;
    while let Some(rec) = rd.next()? {
        let name = String::from_utf8_lossy(rec.id()).into_owned();
        descs.push(rec.desc().map(|d| String::from_utf8_lossy(d).into_owned()).unwrap_or_default());
        let s = Sequence::from_lines(name, rec.seq, rec.seq_len());
        batch_bp += s.len();
        total += s.len();
        batch.push(s);
        if batch_bp >= limit {
            e.push(&batch);
            batch.clear();
            batch_bp = 0;
        }
    }
    if !batch.is_empty() {
        e.push(&batch);
    }
    drop(batch);
    let r = e.finish();
    let t = &r.timings;
    eprintln!("cdet: {} sequences, {} bp", r.seqs.len(), total);
    eprintln!(
        "cdet: scan {:.1}s ({} regions, {} bp), arrays {:.1}s ({} rough), HOR {:.1}s, families {:.1}s",
        t.scan_s, t.regions, t.region_bp, t.arrays_s, t.rough, t.hor_s, t.families_s
    );
    let arr_bp: usize = r.arrays.iter().map(|a| a.len()).sum();
    eprintln!("cdet: {} arrays ({} bp), {} families", r.arrays.len(), arr_bp, r.families.len());
    mmsat::report::write_arrays(&mut create(&a.out, ".arrays.tsv")?, &r)?;
    mmsat::report::write_families(&mut create(&a.out, ".families.tsv")?, &r)?;
    if a.monomers {
        mmsat::report::write_monomers(&mut create(&a.out, ".monomers.tsv")?, &r)?;
    }
    Ok((descs, r, t0))
}

fn arrays(a: &ArraysArgs) -> Result<()> {
    let (_, _, t0) = run_arrays(&a.common)?;
    eprintln!("cdet: done in {:.1}s", t0.elapsed().as_secs_f64());
    Ok(())
}

fn call(a: &CallArgs) -> Result<()> {
    let (descs, r, t0) = run_arrays(&a.common)?;
    let seqs = r.seqs.clone();
    let is_chrom = caller::chromosomes(&seqs, &descs, a.min_chrom);
    let mut c = caller::call(&r, &seqs, &is_chrom, a.lineage.as_deref());
    let out = &a.common.out;
    let sat_class = c.class.clone();

    // Hi-C: check the satellite calls, then fold the evidence into them
    let mut hic_lines: Vec<String> = Vec::new();
    if a.hic.is_some() || !a.hic_reads.is_empty() {
        let th = Instant::now();
        let ho = hic::HicOptions { min_mapq: a.hic_mapq, target_bins: 4000 };
        let (bins, hs) = match (&a.hic, a.hic_reads.as_slice()) {
            (Some(cram), _) => hic::load(cram, &seqs, &is_chrom, &ho)?,
            (None, reads) if !reads.is_empty() => hic::load_pairs(
                reads,
                &a.common.fasta,
                &seqs,
                &is_chrom,
                &ho,
                &hic::RawOptions {
                    max_pairs: a.hic_pairs,
                    trim: a.hic_trim,
                    k: 21,
                    w: 20,
                    dedup: !a.hic_keep_dup,
                },
            )?,
            _ => unreachable!(),
        };
        eprintln!("cdet: Hi-C {} in {:.1}s", hs.summary, th.elapsed().as_secs_f64());
        let calls: Vec<Option<(usize, usize)>> =
            c.chroms.iter().map(|cc| cc.locus.as_ref().map(|l| (l.start, l.end))).collect();
        let hr = hic::analyse(&bins, &calls);
        // array cores map poorly, so the Hi-C peak sits on their flanks
        let tol = (10 * hr.bin).max(1_000_000);
        let mut w = create(out, ".hic.tsv")?;
        writeln!(w, "#seq\tsat_start\tsat_end\tsat_enrichment\thic_start\thic_end\thic_enrichment\tdistance\tagree")?;
        for (cc, h) in c.chroms.iter().zip(&hr.per_chrom) {
            let (cs, ce) =
                cc.locus.as_ref().map(|l| (l.start.to_string(), l.end.to_string())).unwrap_or((".".into(), ".".into()));
            let ce_ = h.call_enrichment.map(|x| format!("{x:.2}")).unwrap_or_else(|| ".".into());
            let (ps, pe, pv) = h.predicted.unwrap_or((0, 0, 0.0));
            let (dist, agree) = match &cc.locus {
                Some(l) => {
                    let d = if pe <= l.start {
                        l.start - pe
                    } else if ps >= l.end {
                        ps - l.end
                    } else {
                        0
                    };
                    (d.to_string(), if d <= tol { "yes" } else { "no" })
                }
                None => (".".to_string(), "."),
            };
            writeln!(w, "{}\t{cs}\t{ce}\t{ce_}\t{ps}\t{pe}\t{pv:.2}\t{dist}\t{agree}", seqs[cc.seq].name)?;
        }
        hic_lines.push(format!("hic_bin\t{}", hr.bin));
        hic_lines.push(format!(
            "hic_contacts\t{} ({} on chromosomes, {:.3} trans)",
            hs.contacts,
            hs.used,
            hs.trans as f64 / hs.used.max(1) as f64
        ));
        let ce = hr.call_enrichment.map(|x| format!("{x:.2}")).unwrap_or_else(|| ".".into());
        hic_lines.push(format!("hic_satellite_call_enrichment\t{ce}"));
        hic_lines.push(format!("hic_predicted_enrichment\t{:.2}", hr.predicted_enrichment));
        hic_lines.push(format!("hic_end_enrichment\t{:.2}", hr.end_enrichment));
        let (informative, why) = caller::hic_informative(hr.predicted_enrichment, &hr.held_out);
        hic_lines.push(format!("hic_informative\t{} ({why})", if informative { "yes" } else { "no" }));
        let (agree, tested) = hr.agreeing;
        hic_lines.push(format!("hic_partner_agreement\t{agree}/{tested} chromosomes ({} next to ends)", hr.agreeing_at_ends));
        let shares: Vec<f64> = hr.agreement.iter().flatten().map(|a| a.2).collect();
        let mut sorted = shares.clone();
        sorted.sort_by(f64::total_cmp);
        let med = sorted.get(sorted.len() / 2).copied().unwrap_or(0.0);
        hic_lines.push(format!("hic_partner_agreement_median\t{med:.2}"));
        let h = hr.held_out;
        hic_lines.push(format!(
            "hic_held_out_enrichment\t{:.2} (sd {:.2}, {} splits; random interior bins {:.2}; {:.0}% of loci next to ends)",
            h.enrichment, h.sd, h.splits, h.random, 100.0 * h.at_ends
        ));
        eprintln!(
            "cdet: Hi-C bin {} bp; satellite calls trans O/E {ce}; Hi-C-only centromeres O/E {:.2}; chromosome ends O/E {:.2}; partners agree on one locus for {}/{} chromosomes ({} at ends); held-out O/E {:.2} (random {:.2}, {:.0}% at ends)",
            hr.bin, hr.predicted_enrichment, hr.end_enrichment, hr.agreeing.0, hr.agreeing.1, hr.agreeing_at_ends,
            hr.held_out.enrichment, hr.held_out.random, 100.0 * hr.held_out.at_ends
        );
        let pred: Vec<Option<(usize, usize, f64)>> = hr.per_chrom.iter().map(|h| h.predicted).collect();
        eprintln!("cdet: Hi-C informative: {} ({why})", if informative { "yes" } else { "no" });
        caller::integrate_hic(&mut c, &pred, informative, tol);
    }

    let mut w = create(out, ".centromeres.tsv")?;
    writeln!(
        w,
        "#seq\tseq_len\tcall\tstart\tend\tlength\tsat_bp\tfamily\tperiod\thor_mult\thor_unit_bp\tidentity\tconfidence\tsource\talt_loci\tsecond_bp\tnote"
    )?;
    let fam_of = |i: usize| format!("F{}", r.arrays[i].family + 1);
    for cc in &c.chroms {
        let s = &seqs[cc.seq];
        let conf = cc.confidence.map(|x| x.name()).unwrap_or("-");
        let note = if cc.note.is_empty() { "-" } else { cc.note.as_str() };
        match &cc.locus {
            Some(l) if !l.arrays.is_empty() => {
                let main = &r.arrays[l.arrays[0]];
                let (hm, hu) = main.hor.as_ref().map(|h| (h.mult, h.unit_bp)).unwrap_or((0, 0));
                let mut fams: Vec<String> = l.arrays.iter().map(|&i| fam_of(i)).collect();
                fams.sort();
                fams.dedup();
                writeln!(
                    w,
                    "{}\t{}\tcentromere\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{conf}\t{}\t{}\t{}\t{note}",
                    s.name,
                    s.len,
                    l.start,
                    l.end,
                    l.end - l.start,
                    l.sat_bp,
                    fams.join(","),
                    main.period(),
                    hm,
                    hu,
                    main.identity(),
                    cc.source,
                    cc.alternatives,
                    cc.second_bp
                )?;
            }
            Some(l) => {
                writeln!(
                    w,
                    "{}\t{}\tcentromere\t{}\t{}\t{}\t0\t.\t.\t.\t.\t.\t{conf}\t{}\t0\t0\t{note}",
                    s.name,
                    s.len,
                    l.start,
                    l.end,
                    l.end - l.start,
                    cc.source
                )?;
            }
            None => {
                let what = if c.class.starts_with("holocentric") { "holocentric" } else { "none" };
                writeln!(w, "{}\t{}\t{what}\t.\t.\t.\t0\t.\t.\t.\t.\t.\t-\t-\t0\t0\t{note}", s.name, s.len)?;
            }
        }
    }

    let mut g = create(out, ".genome.tsv")?;
    writeln!(g, "class\t{}", c.class)?;
    writeln!(g, "confidence\t{}", c.confidence.name())?;
    writeln!(g, "satellite_class\t{sat_class}")?;
    writeln!(g, "prior\t{}", c.prior.map(|(p, n)| format!("{} ({n})", p.name())).unwrap_or_else(|| "-".into()))?;
    writeln!(g, "chromosomes\t{}", c.chroms.len())?;
    let called = c.chroms.iter().filter(|x| x.locus.is_some()).count();
    writeln!(g, "called\t{called}")?;
    writeln!(
        g,
        "centromeric_families\t{}",
        if c.centromeric.is_empty() {
            "-".to_string()
        } else {
            c.centromeric.iter().map(|f| format!("F{}", f + 1)).collect::<Vec<_>>().join(",")
        }
    )?;
    for l in &hic_lines {
        writeln!(g, "{l}")?;
    }
    writeln!(g, "#family\tcons_len\ttotal_bp\tcarrying\tchromosomes\tconcentration\tloci_per_chrom\tmedian_major_bp\tscore\texcluded")?;
    let mut fs: Vec<&caller::FamilyFeatures> = c.features.iter().collect();
    fs.sort_by(|a, b| b.score.total_cmp(&a.score).then(b.total_bp.cmp(&a.total_bp)));
    for f in fs.iter().take(20) {
        writeln!(
            g,
            "F{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.2}\t{}\t{:.3}\t{}",
            f.family + 1,
            f.cons_len,
            f.total_bp,
            f.carrying,
            f.chromosomes,
            f.concentration,
            f.loci_per_chrom,
            f.median_major,
            f.score,
            f.excluded.unwrap_or("-")
        )?;
    }
    eprintln!(
        "cdet: {} ({}); {called}/{} chromosomes called; done in {:.1}s",
        c.class,
        c.confidence.name(),
        c.chroms.len(),
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match &cli.cmd {
        Cmd::Call(a) => call(a),
        Cmd::Arrays(a) => arrays(a),
        Cmd::Eval(e) => {
            anyhow::ensure!(e.calls.is_some() || e.arrays.is_some(), "give --calls and/or --arrays");
            if let Some(a) = &e.arrays {
                eval::arrays(&e.truth, a, &e.kinds, &e.family, &e.precision_kinds, e.verbose)?;
            }
            if let Some(c) = &e.calls {
                eval::calls(&e.truth, c, &e.kinds, e.tol, e.verbose)?;
            }
            Ok(())
        }
    }
}
