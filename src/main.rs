mod caller;
mod eval;
mod hic;
mod meth;
mod repeats;

use mmio::log::{Unit, detail, step};

use anyhow::{Context, Result};
use clap::{Args, Parser, Subcommand};
use mmsat::{Engine, Params, Report, Sequence};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

const AFTER_HELP: &str = "Progress goes to stderr: a start line, each step with the time since the start, and a summary \
with wall and CPU time and peak memory. -q leaves only warnings and errors, -v adds the details, and MM_LOG=quiet or \
MM_LOG=verbose sets the level for a whole pipeline. call, arrays and repeats keep a run log of everything in \
PREFIX.log (or --log FILE). Each output table starts with a provenance line, #mm {json} (tool, version, git commit, \
command line, inputs); --no-provenance or MM_NO_PROVENANCE=1 leaves it out.";

/// cdet: fast centromere detection for eukaryotic genome assemblies.
#[derive(Parser)]
#[command(version = concat!(env!("CARGO_PKG_VERSION"), " (git ", env!("CDET_GIT"), ")"), about, long_about = None, after_help = AFTER_HELP)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
    #[command(flatten, next_help_heading = "Logging and provenance")]
    log: mmio::log::LogArgs,
    /// Write no provenance line (`#mm {json}`) at the top of output tables and the run log
    /// (also MM_NO_PROVENANCE=1)
    #[arg(long, global = true, help_heading = "Logging and provenance")]
    no_provenance: bool,
    /// In the provenance line, fingerprint each input by hashing the whole file (xxh3), not its
    /// size and first and last MiB
    #[arg(long, global = true, help_heading = "Logging and provenance")]
    provenance_full: bool,
}

#[derive(Subcommand)]
enum Cmd {
    /// Call centromeres: genome class plus one call per chromosome (runs `arrays` too)
    Call(CallArgs),
    /// Find satellite (tandem-repeat) arrays: consensus, monomers, HORs, families
    Arrays(ArraysArgs),
    /// Score arrays or centromere calls against truth intervals (BED6 + kind); -v adds one line
    /// per truth interval or chromosome
    Eval(EvalArgs),
    /// Experimental: interspersed repeats concentrated in one locus per chromosome
    Repeats(RepeatsArgs),
    /// CpG methylation in 5 kb bins from aligned reads with MM/ML (for checks)
    #[command(hide = true)]
    MethBins(MethBinsArgs),
}

#[derive(Args)]
struct MethBinsArgs {
    /// Aligned reads with MM/ML (CRAM, BAM or SAM)
    reads: PathBuf,
    /// Assembly (the reference for CRAM)
    #[arg(long, default_value = "-")]
    fasta: PathBuf,
    /// Minimum MAPQ
    #[arg(long, default_value_t = 0)]
    mapq: u8,
    /// Threads (default: $LSB_DJOB_NUMPROC, else all cores)
    #[arg(short = 'j', long)]
    threads: Option<usize>,
}

#[derive(Args)]
struct RepeatsArgs {
    /// Assembly FASTA (plain, gzip, BGZF or zstd)
    fasta: PathBuf,
    /// Output prefix: PREFIX.repeat_kmers.tsv, PREFIX.repeat_peaks.tsv
    #[arg(short, long)]
    out: PathBuf,
    /// Threads (default: $LSB_DJOB_NUMPROC, else all cores)
    #[arg(short = 'j', long)]
    threads: Option<usize>,
    /// k-mer size (up to 32)
    #[arg(long, default_value_t = 21)]
    k: usize,
    /// Keep one k-mer in this many (by hash)
    #[arg(long, default_value_t = 32)]
    scale: u64,
    /// Window, as a share of each chromosome
    #[arg(long, default_value_t = 0.02)]
    window_share: f64,
    /// Smallest window (bp)
    #[arg(long, default_value_t = 20_000)]
    min_window: usize,
    /// Profile bin (bp)
    #[arg(long, default_value_t = 50_000)]
    bin: usize,
    /// Smooth the profile over this many bins
    #[arg(long, default_value_t = 5)]
    smooth: usize,
    /// ... or over this share of the chromosome, if wider
    #[arg(long, default_value_t = 0.01)]
    smooth_share: f64,
    /// Minimum excess concentration (over even spread) for a k-mer to count
    #[arg(long, default_value_t = 0.3)]
    min_excess: f64,
    /// Treat sequences of at least this many bp as chromosomes
    #[arg(long)]
    min_chrom: Option<usize>,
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
    /// Hi-C alignments (CRAM, BAM or SAM; sequence names as in the assembly): writes PREFIX.hic.tsv
    #[arg(long)]
    hic: Option<PathBuf>,
    /// Minimum MAPQ for Hi-C contacts
    #[arg(long, default_value_t = 10)]
    hic_mapq: u8,
    /// With --hic: keep only reads with at most this many differences (NM:i)
    /// from the assembly, and take contacts from both mates. For hybrids
    /// mapped to one parent's assembly (the other parent's reads cluster at
    /// its own centromeres)
    #[arg(long)]
    hic_max_nm: Option<u32>,
    /// Raw Hi-C read pairs, placed here by unique minimizers; instead of
    /// --hic: unaligned CRAM (mates adjacent), or FASTQ as R1,R2 file pairs
    /// (.fq/.fastq, plain or gzip). Several files, comma-separated, go into
    /// one map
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
    /// Skip the scan for a centromeric repeat (transposon) family
    #[arg(long)]
    no_repeats: bool,
    /// Keep subterminal satellite caps as candidates. By default they are set
    /// aside: families whose largest locus is at a chromosome end (within 1 Mb,
    /// or 5% of a shorter chromosome) on at least half the chromosomes carrying
    /// them, as in chimpanzee, gorilla and bonobo. Caps are kept anyway when no
    /// other family scores as a satellite, or when on at least half their
    /// chromosomes their largest locus lies within 250 kb of a major locus of a
    /// satellite family that is not a cap (a telocentric centromere beside its
    /// pericentromeric satellite, as in the mouse)
    #[arg(long)]
    keep_caps: bool,
    /// Accepted for scripts written for 0.4.0, where setting caps aside was
    /// opt-in; it is now the default
    #[arg(long, hide = true, conflicts_with = "keep_caps")]
    skip_caps: bool,
    /// CpG methylation (5mC): aligned reads carrying MM/ML (CRAM, BAM or SAM;
    /// sequence names as in the assembly), or per-CpG methylation named
    /// .bed/.bedmethyl (modkit pileup, pb-CpG-tools) or .bedgraph/.bg, plain
    /// or .gz. Chooses among satellite loci and finds each call's core:
    /// writes PREFIX.meth.tsv
    #[arg(long)]
    meth: Option<PathBuf>,
    /// With --meth reads: minimum MAPQ
    #[arg(long, default_value_t = 0)]
    meth_mapq: u8,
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
    /// Trim each array's first and last copies to where they stop matching
    /// the consensus. Without it an array's ends can run up to one period
    /// into the flanks
    #[arg(long)]
    trim_ends: bool,
    /// Also look for arrays whose copies have diverged too far for the k-mer
    /// scan (mmsat's neighbour-copy detector); those of at least --min-len
    /// are kept
    #[arg(long)]
    diverged: bool,
}

impl EngineArgs {
    /// mmsat's satellite engine as cdet has always used it (no short-period
    /// detector), plus the opt-in end trimming and diverged-array detector.
    fn params(&self) -> Params {
        Params {
            k: self.k,
            max_period: self.max_period,
            min_len: self.min_len,
            min_copies: self.min_copies,
            min_identity: self.min_identity,
            family_identity: self.family_identity,
            trim_ends: self.trim_ends,
            diverged: self
                .diverged
                .then(|| mmsat::DivergedParams { max_period: self.max_period as usize, ..Default::default() }),
            ..Params::satellites_only()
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

/// The provenance record of this run (tool, version, git commit, command
/// line, inputs), set once in `main`.
static PROV: OnceLock<mmio::Provenance> = OnceLock::new();

/// Writes the provenance line (`#mm {json}`) first into an output table,
/// unless it is off (--no-provenance, MM_NO_PROVENANCE) or `path` is not a
/// file (`None`: stdout, which gets it only when redirected to a new file).
fn provenance_line(w: &mut impl Write, path: Option<&Path>) -> Result<()> {
    if let Some(p) = PROV.get()
        && p.wanted(path)
    {
        p.write_table(w)?;
    }
    Ok(())
}

/// Creates PREFIX + suffix, starting with the provenance line.
fn create(prefix: &Path, suffix: &str) -> Result<BufWriter<File>> {
    let p = with_suffix(prefix, suffix);
    let mut w = BufWriter::new(File::create(&p).with_context(|| format!("creating {}", p.display()))?);
    provenance_line(&mut w, Some(&p))?;
    Ok(w)
}

/// The run log's path (PREFIX.log, or --log FILE), set once in `main`.
static RUN_LOG: OnceLock<PathBuf> = OnceLock::new();

/// " and the run log PATH", for the last step.
fn run_log_note() -> String {
    RUN_LOG.get().map(|p| format!(" and the run log {}", p.display())).unwrap_or_default()
}

/// A length in bp for stderr: `950 bp`, `64.3 kb`, `12.6 Mb`, `3.10 Gb`.
fn bp(n: usize) -> String {
    if n < 1000 { format!("{n} bp") } else { format!("{}b", mmio::log::fmt::count(n as u64)) }
}

/// Where the run is, for the log: host and LSF job.
fn log_host() {
    let host = std::env::var("HOSTNAME").ok().or_else(|| std::fs::read_to_string("/etc/hostname").ok().map(|s| s.trim().to_string()));
    let job = std::env::var("LSB_JOBID")
        .map(|j| format!("; LSF job {j}{}", std::env::var("LSB_JOBINDEX").map(|i| format!("[{i}]")).unwrap_or_default()))
        .unwrap_or_default();
    detail!("git {}; host {}{job}", env!("CDET_GIT"), host.as_deref().unwrap_or("?"));
}

/// How chromosomes were chosen, and which.
fn log_chromosomes(seqs: &[mmsat::SeqInfo], descs: &[String], is_chrom: &[bool], min: Option<usize>) {
    let n = is_chrom.iter().filter(|&&c| c).count();
    let total: usize = seqs.iter().map(|s| s.len).sum();
    let cbp: usize = seqs.iter().zip(is_chrom).filter(|x| *x.1).map(|x| x.0.len).sum();
    let named = |d: &String| {
        let d = d.to_ascii_lowercase();
        d.contains("chromosome") && !d.contains("unlocalized") && !d.contains("unplaced")
    };
    let how = if let Some(m) = min {
        format!("length >= {m} bp (--min-chrom)")
    } else if descs.iter().any(named) {
        "FASTA descriptions naming a chromosome".to_string()
    } else {
        let longest = seqs.iter().map(|s| s.len).max().unwrap_or(0);
        format!("length >= {} bp (2% of the longest, at least 100 kb)", (longest / 50).max(100_000))
    };
    step!("{n} chromosomes of {} sequences ({:.1}% of {}), chosen by {how}", seqs.len(), 100.0 * cbp as f64 / total.max(1) as f64, bp(total));
    let list: Vec<String> = seqs.iter().zip(is_chrom).filter(|x| *x.1).map(|(s, _)| format!("{} {:.2} Mb", s.name, s.len as f64 / 1e6)).collect();
    detail!("chromosomes: {}", list.join(", "));
}

/// The satellite families' scores and the class they imply.
fn log_satellite(c: &caller::Calls, lineage: Option<&str>) {
    let mut fs: Vec<&caller::FamilyFeatures> = c.features.iter().collect();
    fs.sort_by(|a, b| b.score.total_cmp(&a.score).then(b.total_bp.cmp(&a.total_bp)));
    detail!("satellite families, best first (score = share of chromosomes with a major locus x concentration in one locus x locus size x a penalty for many loci):");
    for f in fs.iter().take(8) {
        detail!(
            "  F{}: {} bp unit, {} bp in all; score {:.3}; major locus on {}/{} chromosomes, {:.0}% of the family in it, {:.1} loci per chromosome (median {}), median major locus {} bp, largest locus at a chromosome end on {:.0}%{}",
            f.family + 1,
            f.cons_len,
            f.total_bp,
            f.score,
            f.carrying,
            f.chromosomes,
            100.0 * f.concentration,
            f.loci_per_chrom,
            f.median_loci,
            f.median_major,
            100.0 * f.at_ends,
            f.excluded.map(|e| format!("; excluded: {e}")).unwrap_or_default()
        );
    }
    if let Some(caps) = &c.caps {
        step!("subterminal caps: {}", caps_text(caps, &c.features));
    }
    if let Some(t) = interior_text(c) {
        step!("dispersed family {t}");
    }
    let best = fs.iter().find(|f| f.excluded.is_none()).map(|f| f.score).unwrap_or(0.0);
    let prior = c.prior.map(|(p, n)| format!("; clade prior {} ({n})", p.name())).unwrap_or_else(|| {
        lineage.map(|l| format!("; no clade prior for '{l}'")).unwrap_or_default()
    });
    step!(
        "satellites alone: {} ({}); best family score {best:.3} (satellite from 0.5, low confidence from 0.25){prior}",
        c.class,
        c.confidence.name()
    );
}

/// The dispersed-family decision in words ([`caller::HOLO_INTERIOR`]).
fn interior_text(c: &caller::Calls) -> Option<String> {
    let (f, n) = c.interior?;
    let base = format!(
        "F{}: {n:.1} major loci per chromosome beyond the outer {:.0}% at each end (holocentric from {:.0})",
        f + 1,
        100.0 * caller::SUBTERMINAL,
        caller::HOLO_INTERIOR
    );
    Some(if c.dispersed {
        format!("{base}: the centromeric satellite of a monocentric genome, called on its loci beyond those zones")
    } else {
        base
    })
}

/// The subterminal-cap decision in words.
fn caps_text(caps: &caller::Caps, feats: &[caller::FamilyFeatures]) -> String {
    if caps.caps.is_empty() {
        return "none".into();
    }
    let ends = |c: &caller::Cap| format!("F{} (largest locus at an end on {:.0}% of its chromosomes)", c.family + 1, 100.0 * feats[c.family].at_ends);
    if caps.alone {
        let fams = caps.caps.iter().map(ends).collect::<Vec<_>>().join(", ");
        return format!("{fams} kept: no other family scores as a satellite");
    }
    caps.caps
        .iter()
        .map(|c| {
            let next = if c.neighbours.is_empty() {
                String::new()
            } else {
                let ns = c.neighbours.iter().map(|n| format!("F{}", n + 1)).collect::<Vec<_>>().join(",");
                format!(", within {} kb of {ns} on {} of {} chromosomes", caller::ABUT_GAP / 1000, c.abutting, c.chroms)
            };
            let what = if c.set_aside { "set aside" } else { "kept: next to another satellite (a telocentric centromere)" };
            format!("{}{next} {what}", ends(c))
        })
        .collect::<Vec<_>>()
        .join("; ")
}

/// One line per chromosome: the call and the evidence behind it.
fn log_calls(c: &caller::Calls, seqs: &[mmsat::SeqInfo], r: &Report) {
    let holo = c.holo_family.map(|f| (f, caller::holo_chroms(r, f, seqs.len())));
    detail!("per chromosome: name, length, call, interval, source, confidence, evidence, Hi-C peak, note");
    for cc in &c.chroms {
        let s = &seqs[cc.seq];
        let (call, iv) = match &cc.locus {
            Some(l) => ("centromere", format!("{:.2}-{:.2} Mb", l.start as f64 / 1e6, l.end as f64 / 1e6)),
            None => (if c.class.starts_with("holocentric") { "holocentric" } else { "none" }, "-".into()),
        };
        let evidence = match (&cc.locus, cc.repeat) {
            (Some(l), _) if !l.arrays.is_empty() => {
                let a = &r.arrays[l.arrays[0]];
                format!("F{} {} bp unit, {} bp of satellite", a.family + 1, a.period(), l.sat_bp)
            }
            (_, Some((ratio, k))) => format!("repeat peak {} the next, {k} k-mers", if ratio.is_finite() { format!("{ratio:.1}x") } else { "alone, no".into() }),
            (None, None) if c.class.starts_with("holocentric") => match &holo {
                Some((f, hs)) => match &hs[cc.seq] {
                    Some(h) => format!("F{} arrays: {}, {} bp over {:.2}-{:.2} Mb", f + 1, h.arrays, h.bp, h.first as f64 / 1e6, h.last as f64 / 1e6),
                    None => format!("no F{} arrays", f + 1),
                },
                None => "clade prior".into(),
            },
            _ => "-".into(),
        };
        let hic = cc.hic_peak.map(|(a, b)| format!("{:.2}-{:.2} Mb", a as f64 / 1e6, b as f64 / 1e6)).unwrap_or_else(|| "-".into());
        detail!(
            "  {}\t{:.2} Mb\t{call}\t{iv}\t{}\t{}\t{evidence}\t{hic}\t{}",
            s.name,
            s.len as f64 / 1e6,
            cc.source,
            cc.confidence.map(|x| x.name()).unwrap_or("-"),
            if cc.note.is_empty() { "-" } else { cc.note.as_str() }
        );
    }
}

/// Opens a FASTA for reading with a progress line on stderr (`label`, in
/// bytes of the file as stored).
fn open_fasta(path: &Path, threads: usize, label: &str) -> Result<(mmft::Reader, mmio::log::Progress)> {
    let size = std::fs::metadata(path).ok().filter(|m| m.is_file()).map(|m| m.len());
    let p = mmio::log::progress(label, size, Unit::Bytes);
    let hook = p.clone();
    let mut o = mmft::OpenOptions::new();
    o.threads(threads.clamp(1, 8)).progress(move |n| hook.add(n));
    // mmft's errors name the file
    let rd = o.open(path)?;
    Ok((rd, p))
}

/// Streams the assembly through the engine in batches of about
/// `--batch-mb` Mb (only one batch of sequence in memory), then writes the
/// array outputs. Returns the FASTA descriptions too.
fn run_arrays(a: &CommonArgs, sample: Option<&repeats::RepeatOptions>) -> Result<(Vec<String>, Report, Vec<repeats::Hit>)> {
    use rayon::prelude::*;
    let nt = threads(a.threads);
    rayon::ThreadPoolBuilder::new().num_threads(nt).build_global()?;
    let mut p = a.engine.params();
    // per-copy monomer rows are only needed for --monomers
    p.keep_copies = a.monomers;
    anyhow::ensure!((4..=13).contains(&p.k), "--k must be 4-13");
    detail!("batches of {} Mb", a.batch_mb);
    detail!("satellite engine settings: {p:?}");
    if let Some(o) = sample {
        detail!("repeat scan settings: {o:?}");
    }
    // mmsat has no progress of its own: a progress line while the first
    // batch is read, then a step per batch scanned
    step!("reading the assembly");
    let (mut rd, progress) = open_fasta(&a.fasta, nt, "reading")?;
    let mut reading = Some(progress);
    let mut scanning = |batch: &[Sequence], first: usize, read: usize, only: bool| {
        if let Some(p) = reading.take() {
            p.finish();
        }
        let (n, bases) = (batch.len(), batch.iter().map(|s| s.len()).sum::<usize>());
        if only {
            step!("scanning {n} sequence{} ({}) for tandem repeats", if n == 1 { "" } else { "s" }, bp(bases));
        } else {
            step!("scanning sequences {}-{} ({}; {} read so far) for tandem repeats", first + 1, first + n, bp(bases), bp(read));
        }
    };
    let mut e = Engine::new(p);
    let (mut batch, mut batch_bp, mut descs, mut total) = (Vec::new(), 0usize, Vec::new(), 0usize);
    // k-mers for the repeat-family scan, sampled from the same pass
    let mut hits: Vec<repeats::Hit> = Vec::new();
    let mut first_in_batch = 0usize;
    let take = |batch: &[Sequence], first: usize, hits: &mut Vec<repeats::Hit>| {
        if let Some(o) = sample {
            let got: Vec<Vec<repeats::Hit>> =
                batch.par_iter().enumerate().map(|(i, s)| repeats::sample((first + i) as u32, &s.codes, o.k, o.threshold())).collect();
            hits.extend(got.into_iter().flatten());
        }
    };
    let limit = a.batch_mb.max(1) * 1_000_000;
    while let Some(rec) = rd.next()? {
        let name = String::from_utf8_lossy(rec.id()).into_owned();
        descs.push(rec.desc().map(|d| String::from_utf8_lossy(d).into_owned()).unwrap_or_default());
        let s = Sequence::from_lines(name, rec.raw, rec.seq_len());
        batch_bp += s.len();
        total += s.len();
        batch.push(s);
        if batch_bp >= limit {
            scanning(&batch, first_in_batch, total, false);
            take(&batch, first_in_batch, &mut hits);
            first_in_batch += batch.len();
            e.push(&batch);
            batch.clear();
            batch_bp = 0;
        }
    }
    if !batch.is_empty() {
        scanning(&batch, first_in_batch, total, first_in_batch == 0);
        take(&batch, first_in_batch, &mut hits);
        e.push(&batch);
    }
    drop(batch);
    step!("grouping arrays into families");
    let mut r = e.finish();
    if a.engine.diverged {
        // the diverged detector has no length floor of its own: keep cdet's
        // --min-len, and rebuild the families from the arrays kept
        let found = r.arrays.iter().filter(|x| matches!(x.detector, mmsat::Detector::Diverged)).count();
        r.arrays.retain(|x| !matches!(x.detector, mmsat::Detector::Diverged) || x.len() >= a.engine.min_len);
        let kept = r.arrays.iter().filter(|x| matches!(x.detector, mmsat::Detector::Diverged)).count();
        r.families = mmsat::family::cluster_all(&mut r.arrays, a.engine.family_identity);
        step!("diverged-array detector: {found} arrays, {kept} of at least {} bp kept", a.engine.min_len);
    }
    let t = &r.timings;
    let arr_bp: usize = r.arrays.iter().map(|a| a.len()).sum();
    step!("{} sequences, {}: {} arrays ({}) in {} families", r.seqs.len(), bp(total), r.arrays.len(), bp(arr_bp), r.families.len());
    detail!(
        "satellite engine time: scan {:.1}s ({} regions, {} bp), arrays {:.1}s ({} rough), HOR {:.1}s, families {:.1}s",
        t.scan_s, t.regions, t.region_bp, t.arrays_s, t.rough, t.hor_s, t.families_s
    );
    mmsat::report::write_arrays(&mut create(&a.out, ".arrays.tsv")?, &r)?;
    mmsat::report::write_families(&mut create(&a.out, ".families.tsv")?, &r)?;
    if a.monomers {
        mmsat::report::write_monomers(&mut create(&a.out, ".monomers.tsv")?, &r)?;
    }
    Ok((descs, r, hits))
}

fn arrays(a: &ArraysArgs) -> Result<()> {
    run_arrays(&a.common, None)?;
    let out = a.common.out.display();
    step!("wrote {out}.arrays.tsv, {out}.families.tsv{}", if a.common.monomers { format!(", {out}.monomers.tsv") } else { String::new() });
    Ok(())
}

fn call(a: &CallArgs) -> Result<()> {
    let ro = repeats::RepeatOptions::default();
    let (descs, r, hits) = run_arrays(&a.common, (!a.no_repeats).then_some(&ro))?;
    let seqs = r.seqs.clone();
    let is_chrom = caller::chromosomes(&seqs, &descs, a.min_chrom);
    log_chromosomes(&seqs, &descs, &is_chrom, a.min_chrom);
    let mut c = caller::call(&r, &seqs, &is_chrom, a.lineage.as_deref(), !a.keep_caps);
    log_satellite(&c, a.lineage.as_deref());
    let out = &a.common.out;
    let sat_class = c.class.clone();

    // a transposon family concentrated in one locus per chromosome
    let mut repeat_lines: Vec<String> = Vec::new();
    let mut rep: Option<(Vec<Vec<repeats::Peak>>, bool)> = None;
    if !a.no_repeats {
        let lens: Vec<usize> = seqs.iter().map(|s| s.len).collect();
        let nhits = hits.len();
        step!("looking for a transposon family in one locus per chromosome ({} sampled k-mers)", mmio::log::fmt::count(nhits as u64));
        let rr = repeats::analyse(hits, &lens, &is_chrom, &ro);
        let (informative, why) = caller::repeat_informative(&rr);
        let h = rr.held;
        repeat_lines.push(format!(
            "repeat_kmers\t{} sampled (1 in {}), {} with >= {} copies, {} interspersed, {} concentrated on >= half the chromosomes",
            nhits, ro.scale, rr.kmers, repeats::MIN_COPIES, rr.interspersed, rr.selected
        ));
        repeat_lines.push(format!(
            "repeat_held_out\t{:.0} k-mers chosen per split; agreement on one place {:.2} (other k-mers {:.2}); {:.0}% of places at ends; excess concentration {:.2} (other {:.2}); {} splits",
            h.n_chosen, h.agree_carried, h.agree_carried_other, 100.0 * h.at_ends, h.chosen, h.other, h.splits
        ));
        repeat_lines.push(format!("repeat_informative\t{} ({why})", if informative { "yes" } else { "no" }));
        step!(
            "repeats: {} concentrated k-mers; out of sample {:.0} chosen, agreement {:.2} vs {:.2}, {:.0}% at ends; informative: {} ({why})",
            rr.selected,
            h.n_chosen,
            h.agree_carried,
            h.agree_carried_other,
            100.0 * h.at_ends,
            if informative { "yes" } else { "no" }
        );
        for (sq, ps) in rr.peaks.iter().enumerate() {
            if is_chrom[sq] && !ps.is_empty() {
                let top = ps[0].weight;
                let v: Vec<String> = ps
                    .iter()
                    .enumerate()
                    .map(|(i, p)| {
                        let strength = if i > 0 {
                            format!("{:.0}% of the top", 100.0 * p.weight / top)
                        } else if p.second > 0.0 {
                            format!("{:.1}x the next", p.weight / p.second)
                        } else {
                            "alone".into()
                        };
                        format!("{:.2}-{:.2} Mb ({strength}, {} k-mers)", p.start as f64 / 1e6, p.end as f64 / 1e6, p.kmers)
                    })
                    .collect();
                detail!("repeat candidates on {}: {}", seqs[sq].name, v.join("; "));
            }
        }
        rep = Some((rr.peaks, informative));
    }
    let has_hic = a.hic.is_some() || !a.hic_reads.is_empty();
    if !has_hic && let Some((peaks, informative)) = &rep {
        let d = caller::integrate_repeats(&mut c, peaks, *informative, None);
        repeat_lines.push(format!("repeat_decision\t{d}"));
        step!("repeats: {d}");
    }

    // Hi-C: check the satellite calls, then fold the evidence into them
    let mut hic_lines: Vec<String> = Vec::new();
    if a.hic.is_some() || !a.hic_reads.is_empty() {
        match (&a.hic, a.hic_reads.as_slice()) {
            (Some(p), _) => step!("reading Hi-C contacts from {}", p.display()),
            (None, reads) => step!(
                "Hi-C from raw read pairs in {}",
                reads.iter().map(|p| p.display().to_string()).collect::<Vec<_>>().join(", ")
            ),
        }
        let ho = hic::HicOptions { min_mapq: a.hic_mapq, target_bins: 4000, max_nm: a.hic_max_nm };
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
        step!("Hi-C: {}", hs.summary);
        let calls: Vec<Option<(usize, usize)>> =
            c.chroms.iter().map(|cc| cc.locus.as_ref().map(|l| (l.start, l.end))).collect();
        let hr = hic::analyse(&bins, &calls);
        // array cores map poorly, so the Hi-C peak sits on their flanks
        let tol = (10 * hr.bin).max(1_000_000);
        // per chromosome: satellite call and its O/E, filled in below with
        // the repeat call and its O/E, written once the calls are final
        let sat_rows: Vec<(Option<(usize, usize)>, Option<f64>)> = calls.iter().zip(&hr.per_chrom).map(|(cl, h)| (*cl, h.call_enrichment)).collect();
        let mut rep_rows: Vec<(Option<(usize, usize)>, Option<f64>)> = vec![(None, None); calls.len()];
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
        step!(
            "Hi-C bin {} bp; satellite calls trans O/E {ce}; Hi-C-only centromeres O/E {:.2}; chromosome ends O/E {:.2}; partners agree on one locus for {}/{} chromosomes ({} at ends); held-out O/E {:.2} (random {:.2}, {:.0}% at ends)",
            hr.bin, hr.predicted_enrichment, hr.end_enrichment, hr.agreeing.0, hr.agreeing.1, hr.agreeing_at_ends,
            hr.held_out.enrichment, hr.held_out.random, 100.0 * hr.held_out.at_ends
        );
        let pred: Vec<Option<(usize, usize, f64)>> = hr.per_chrom.iter().map(|h| h.predicted).collect();
        step!("Hi-C informative: {} ({why})", if informative { "yes" } else { "no" });
        if let Some((peaks, rep_inf)) = &rep {
            let rcalls: Vec<Option<(usize, usize)>> =
                c.chroms.iter().map(|cc| peaks[cc.seq].first().map(|p| (p.start, p.end))).collect();
            let (rep_oe, rep_per) = hic::calls_enrichment(&bins, &rcalls);
            rep_rows = rcalls.iter().copied().zip(rep_per).collect();
            hic_lines.push(format!("hic_repeat_call_enrichment\t{}", rep_oe.map(|x| format!("{x:.2}")).unwrap_or_else(|| ".".into())));
            let d = caller::integrate_repeats(&mut c, peaks, *rep_inf, informative.then_some((hr.call_enrichment, rep_oe)));
            repeat_lines.push(format!("repeat_decision\t{d}"));
            step!(
                "repeats: {d}; repeat calls trans O/E {}",
                rep_oe.map(|x| format!("{x:.2}")).unwrap_or_else(|| ".".into())
            );
        }
        let rtol = caller::repeat_hic_tol(hr.bin);
        let rep_cluster = rep_rows.iter().any(|x| x.0.is_some()) && {
            let rcalls: Vec<Option<(usize, usize)>> = rep_rows.iter().map(|x| x.0).collect();
            caller::repeat_calls_cluster(hic::calls_enrichment(&bins, &rcalls).0, &hr.held_out)
        };
        if rep_rows.iter().any(|x| x.0.is_some()) {
            hic_lines.push(format!("hic_repeat_calls_cluster\t{}", if rep_cluster { "yes" } else { "no" }));
        }
        caller::integrate_hic(&mut c, &pred, informative, tol, rtol, rep_cluster);
        let mut w = create(out, ".hic.tsv")?;
        writeln!(
            w,
            "#seq\tsat_start\tsat_end\tsat_enrichment\trepeat_start\trepeat_end\trepeat_enrichment\thic_start\thic_end\thic_enrichment\tcall_source\tcall_start\tcall_end\tdistance\tagree"
        )?;
        let iv = |x: Option<(usize, usize)>| x.map(|(a, b)| (a.to_string(), b.to_string())).unwrap_or((".".into(), ".".into()));
        let num = |x: Option<f64>| x.map(|v| format!("{v:.2}")).unwrap_or_else(|| ".".into());
        for (i, (cc, h)) in c.chroms.iter().zip(&hr.per_chrom).enumerate() {
            let ((ss, se), so) = (iv(sat_rows[i].0), num(sat_rows[i].1));
            let ((rs, re), ro) = (iv(rep_rows[i].0), num(rep_rows[i].1));
            let (ps, pe, pv) = h.predicted.unwrap_or((0, 0, 0.0));
            let (cs, ce) = iv(cc.locus.as_ref().map(|l| (l.start, l.end)));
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
            writeln!(
                w,
                "{}\t{ss}\t{se}\t{so}\t{rs}\t{re}\t{ro}\t{ps}\t{pe}\t{pv:.2}\t{}\t{cs}\t{ce}\t{dist}\t{agree}",
                seqs[cc.seq].name, cc.source
            )?;
        }
    }

    // CpG methylation: choose among satellite loci, find each call's core
    let mut meth_lines: Vec<String> = Vec::new();
    if let Some(mp) = &a.meth {
        meth_lines = methylation(mp, a, &r, &seqs, &is_chrom, &mut c)?;
    }

    // holocentric genomes: the dispersed family's arrays per chromosome
    let holo = c.holo_family.map(|f| (f, caller::holo_chroms(&r, f, seqs.len())));
    let prior_note = c.prior.filter(|(p, _)| p.holocentric()).map(|(p, n)| format!("clade prior {} ({n})", p.name()));
    let holo_note = |seq: usize| -> String {
        let mut parts = Vec::new();
        if let Some((f, hs)) = &holo {
            let unit = r.families[*f].consensus.len();
            parts.push(match &hs[seq] {
                Some(h) => format!(
                    "holocentric: {} arrays of F{} ({unit} bp unit), {} bp, from {:.2} to {:.2} Mb ({:.0}% of the chromosome)",
                    h.arrays,
                    f + 1,
                    h.bp,
                    h.first as f64 / 1e6,
                    h.last as f64 / 1e6,
                    100.0 * (h.last - h.first) as f64 / seqs[seq].len.max(1) as f64
                ),
                None => format!("holocentric: no arrays of F{} on this chromosome", f + 1),
            });
        }
        if let Some(p) = &prior_note {
            parts.push(p.clone());
        }
        if parts.is_empty() { "-".into() } else { parts.join("; ") }
    };
    if let Some((f, hs)) = &holo {
        let ff = &c.features[*f];
        let on = hs.iter().enumerate().filter(|(i, h)| is_chrom[*i] && h.is_some()).count();
        let n: usize = hs.iter().flatten().map(|h| h.arrays).sum();
        let line = format!(
            "F{}: {} bp unit; {} bp in {n} arrays on {on}/{} chromosomes; {:.1} loci per chromosome; {:.0}% in each chromosome's largest locus",
            f + 1,
            r.families[*f].consensus.len(),
            ff.total_bp,
            ff.chromosomes,
            ff.loci_per_chrom,
            100.0 * ff.concentration
        );
        step!("holocentric family {line}");
        repeat_lines.push(format!("holocentric_family\t{line}"));
        let mut bed = create(out, ".holocentromeres.bed")?;
        for (i, a) in r.arrays.iter().enumerate().filter(|(_, a)| a.family == *f) {
            writeln!(bed, "{}\t{}\t{}\tA{}_F{}\t{}\t{}", seqs[a.seq].name, a.start, a.end, i + 1, f + 1, (1000.0 * a.identity()).round() as u32, if a.strand { '+' } else { '-' })?;
        }
    }
    let mut w = create(out, ".centromeres.tsv")?;
    writeln!(
        w,
        "#seq\tseq_len\tcall\tstart\tend\tlength\tsat_bp\tfamily\tperiod\thor_mult\thor_unit_bp\tidentity\tconfidence\tsource\talt_loci\tsecond_bp\trepeat_peak_ratio\trepeat_kmers\thic_start\thic_end\tnote"
    )?;
    let fam_of = |i: usize| format!("F{}", r.arrays[i].family + 1);
    for cc in &c.chroms {
        let s = &seqs[cc.seq];
        let conf = cc.confidence.map(|x| x.name()).unwrap_or("-");
        // repeat peak strength and k-mers, Hi-C's own interval
        let extra = format!(
            "{}\t{}\t{}\t{}",
            cc.repeat.map(|(r, _)| if r.is_finite() { format!("{r:.1}") } else { "only".into() }).unwrap_or_else(|| ".".into()),
            cc.repeat.map(|(_, k)| k.to_string()).unwrap_or_else(|| ".".into()),
            cc.hic_peak.map(|(a, _)| a.to_string()).unwrap_or_else(|| ".".into()),
            cc.hic_peak.map(|(_, b)| b.to_string()).unwrap_or_else(|| ".".into())
        );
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
                    "{}\t{}\tcentromere\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{conf}\t{}\t{}\t{}\t{extra}\t{note}",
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
                    "{}\t{}\tcentromere\t{}\t{}\t{}\t0\t.\t.\t.\t.\t.\t{conf}\t{}\t{}\t0\t{extra}\t{note}",
                    s.name,
                    s.len,
                    l.start,
                    l.end,
                    l.end - l.start,
                    cc.source,
                    cc.alternatives
                )?;
            }
            None if c.class.starts_with("holocentric") => {
                let (bp, fam, unit, source) = match &holo {
                    Some((f, hs)) => (
                        hs[cc.seq].as_ref().map_or(0, |h| h.bp),
                        format!("F{}", f + 1),
                        r.families[*f].consensus.len().to_string(),
                        "satellite",
                    ),
                    None => (0, ".".into(), ".".into(), "prior"),
                };
                let hn = holo_note(cc.seq);
                writeln!(w, "{}\t{}\tholocentric\t.\t.\t.\t{bp}\t{fam}\t{unit}\t.\t.\t.\t-\t{source}\t0\t0\t{extra}\t{hn}", s.name, s.len)?;
            }
            None => {
                writeln!(w, "{}\t{}\tnone\t.\t.\t.\t0\t.\t.\t.\t.\t.\t-\t-\t0\t0\t{extra}\t{note}", s.name, s.len)?;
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
    if !c.related.is_empty() {
        let t: Vec<String> = c.related.iter().map(|&(f, p, s)| format!("F{} (F{}, {s:.2})", f + 1, p + 1)).collect();
        writeln!(g, "related_families\t{}", t.join(","))?;
    }
    if let Some(caps) = &c.caps {
        writeln!(g, "subterminal_caps\t{}", caps_text(caps, &c.features))?;
    }
    if let Some(t) = interior_text(&c) {
        writeln!(g, "dispersed_family\t{t}")?;
    }
    for l in repeat_lines.iter().chain(&hic_lines).chain(&meth_lines) {
        writeln!(g, "{l}")?;
    }
    writeln!(g, "#family\tcons_len\ttotal_bp\tcarrying\tchromosomes\tconcentration\tloci_per_chrom\tmedian_major_bp\tscore\texcluded\tat_ends\tmedian_loci")?;
    let mut fs: Vec<&caller::FamilyFeatures> = c.features.iter().collect();
    fs.sort_by(|a, b| b.score.total_cmp(&a.score).then(b.total_bp.cmp(&a.total_bp)));
    for f in fs.iter().take(20) {
        writeln!(
            g,
            "F{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.2}\t{}\t{:.3}\t{}\t{:.2}\t{}",
            f.family + 1,
            f.cons_len,
            f.total_bp,
            f.carrying,
            f.chromosomes,
            f.concentration,
            f.loci_per_chrom,
            f.median_major,
            f.score,
            f.excluded.unwrap_or("-"),
            f.at_ends,
            f.median_loci
        )?;
    }
    log_calls(&c, &seqs, &r);
    let mut by: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
    for cc in c.chroms.iter().filter(|x| x.locus.is_some()) {
        *by.entry(cc.source).or_default() += 1;
    }
    let sources: Vec<String> = by.iter().map(|(k, v)| format!("{v} {k}")).collect();
    step!(
        "{} ({}); {called}/{} chromosomes called ({})",
        c.class,
        c.confidence.name(),
        c.chroms.len(),
        if sources.is_empty() { "-".into() } else { sources.join(", ") }
    );
    let mut tables = vec!["centromeres", "genome", "arrays", "families"];
    for (on, t) in [(a.common.monomers, "monomers"), (has_hic, "hic"), (a.meth.is_some(), "meth")] {
        if on {
            tables.push(t);
        }
    }
    let bed = if holo.is_some() { format!(", {}.holocentromeres.bed", out.display()) } else { String::new() };
    step!("wrote {}.{{{}}}.tsv{bed}{}", out.display(), tables.join(","), run_log_note());
    Ok(())
}

/// Loads 5mC, scores every candidate locus (flank - inside methylation),
/// tests methylation on the calls that are certain without it, folds it
/// into the calls, and writes PREFIX.meth.tsv. Returns the genome.tsv lines.
fn methylation(path: &Path, a: &CallArgs, r: &Report, seqs: &[mmsat::SeqInfo], is_chrom: &[bool], c: &mut caller::Calls) -> Result<Vec<String>> {
    step!("reading 5mC from {}", path.display());
    let (mb, ms) = meth::load(path, &a.common.fasta, seqs, a.meth_mapq)?;
    step!("5mC: {}", ms.summary);
    let mask = meth::array_mask(&r.arrays, seqs);
    let (ncalls, gmean) = mb.genome(is_chrom);
    let mbc = mb.median_bin_calls(is_chrom);
    // a satellite locus is scored over its arrays, any other over its span
    let score = |l: &caller::Locus| -> Option<meth::LocusMeth> {
        let iv: Vec<(usize, usize)> = if l.arrays.is_empty() { vec![(l.start, l.end)] } else { l.arrays.iter().map(|&i| (r.arrays[i].start, r.arrays[i].end)).collect() };
        mb.locus(l.seq, (l.start, l.end), &iv, &mask[l.seq])
    };
    let steps: Vec<Vec<Option<meth::LocusMeth>>> = c.chroms.iter().map(|cc| cc.candidates.iter().map(|l| score(l)).collect()).collect();
    let check = caller::meth_check(c, &steps, gmean, mbc);
    let (informative, why) = caller::meth_informative(&check);
    let before: Vec<Option<(usize, usize)>> = c.chroms.iter().map(|cc| cc.locus.as_ref().map(|l| (l.start, l.end))).collect();
    let dec = caller::integrate_meth(c, &steps, informative);
    let changed = c.chroms.iter().zip(&before).filter(|(cc, b)| cc.locus.as_ref().map(|l| (l.start, l.end)) != **b).count();
    step!(
        "5mC: genome mean {gmean:.3}, median {mbc} calls per 5 kb bin; informative: {} ({why}); {changed} calls moved",
        if informative { "yes" } else { "no" }
    );
    let mut w = create(&a.common.out, ".meth.tsv")?;
    writeln!(
        w,
        "#seq\tcall_start\tcall_end\tsource\tdecision\tinside\tflank\tstep\tcalls\tcandidates\tscored\tbest_start\tbest_end\tbest_step\tcore_start\tcore_end\tcore_depth\ttop_dip_start\ttop_dip_end\ttop_dip_depth"
    )?;
    let f3 = |x: Option<f64>| x.map(|v| format!("{v:.3}")).unwrap_or_else(|| ".".into());
    for ((cc, st), d) in c.chroms.iter().zip(&steps).zip(&dec) {
        let name = &seqs[cc.seq].name;
        let (cs, ce) = cc.locus.as_ref().map(|l| (l.start.to_string(), l.end.to_string())).unwrap_or((".".into(), ".".into()));
        let lm = cc.locus.as_ref().and_then(|l| score(l));
        let best = st.iter().enumerate().filter_map(|(i, s)| s.map(|v| (i, v.step))).max_by(|x, y| x.1.total_cmp(&y.1));
        let (bs, be, bv) = match best {
            Some((i, v)) => (cc.candidates[i].start.to_string(), cc.candidates[i].end.to_string(), format!("{v:.3}")),
            None => (".".into(), ".".into(), ".".into()),
        };
        let core = cc.locus.as_ref().and_then(|l| mb.dip(cc.seq, l.start, l.end));
        let top = mb.dip(cc.seq, 0, seqs[cc.seq].len);
        let dip = |x: Option<meth::Dip>| x.map(|d| format!("{}\t{}\t{:.3}", d.start, d.end, d.depth)).unwrap_or_else(|| ".\t.\t.".into());
        writeln!(
            w,
            "{name}\t{cs}\t{ce}\t{}\t{d}\t{}\t{}\t{}\t{}\t{}\t{}\t{bs}\t{be}\t{bv}\t{}\t{}",
            cc.source,
            f3(lm.map(|x| x.inside)),
            f3(lm.map(|x| x.flank)),
            f3(lm.map(|x| x.step)),
            lm.map_or(0, |x| x.calls),
            cc.candidates.len(),
            st.iter().filter(|x| x.is_some()).count(),
            dip(core),
            dip(top)
        )?;
    }
    Ok(vec![
        format!("meth_input\t{}", ms.summary),
        format!("meth_genome_mean\t{gmean:.3} ({ncalls} calls on chromosomes; median {mbc} per 5 kb bin)"),
        format!("meth_certain_calls\t{}/{} picked (chance {:.2})", check.agree, check.tested, check.chance),
        format!("meth_informative\t{} ({why})", if informative { "yes" } else { "no" }),
        format!("meth_moved\t{changed}"),
    ])
}

/// `cdet meth-bins`: the 5 kb bins `--meth` works on, for every sequence
/// in the alignment header (contig, start, end, calls, mean methylation).
fn meth_bins(a: &MethBinsArgs) -> Result<()> {
    use mmst::Source;
    rayon::ThreadPoolBuilder::new().num_threads(threads(a.threads)).build_global()?;
    let seqs: Vec<mmsat::SeqInfo> =
        mmst::open(&a.reads)?.header().refs.iter().map(|(n, l)| mmsat::SeqInfo { name: n.clone(), len: *l as usize }).collect();
    step!("reading 5mC from {}", a.reads.display());
    let (b, st) = meth::load(&a.reads, &a.fasta, &seqs, a.mapq)?;
    step!("5mC: {}", st.summary);
    let mut w = BufWriter::new(std::io::stdout().lock());
    provenance_line(&mut w, None)?;
    writeln!(w, "#contig\tstart\tend\tcalls\tmean_p")?;
    for (i, s) in seqs.iter().enumerate() {
        for (j, (n, m)) in b.bins(i).enumerate() {
            let mp = if n > 0 { format!("{:.4}", m / n as f64) } else { "NA".into() };
            writeln!(w, "{}\t{}\t{}\t{n}\t{mp}", s.name, j * meth::BIN, ((j + 1) * meth::BIN).min(s.len))?;
        }
    }
    Ok(())
}

/// `cdet repeats`: concentrated interspersed repeats (experimental).
fn repeat_scan(a: &RepeatsArgs) -> Result<()> {
    use rayon::prelude::*;
    let nt = threads(a.threads);
    rayon::ThreadPoolBuilder::new().num_threads(nt).build_global()?;
    anyhow::ensure!((11..=32).contains(&a.k), "--k must be 11-32");
    let threshold = u64::MAX / a.scale.max(1);
    step!("sampling {}-mers", a.k);
    let (mut rd, progress) = open_fasta(&a.fasta, nt, "reading")?;
    let (mut seqs, mut descs, mut hits) = (Vec::new(), Vec::new(), Vec::new());
    let mut batch: Vec<(u32, Sequence)> = Vec::new();
    let mut batch_bp = 0usize;
    let flush = |batch: &mut Vec<(u32, Sequence)>, hits: &mut Vec<repeats::Hit>| {
        let got: Vec<Vec<repeats::Hit>> = batch.par_iter().map(|(i, s)| repeats::sample(*i, &s.codes, a.k, threshold)).collect();
        hits.extend(got.into_iter().flatten());
        batch.clear();
    };
    while let Some(rec) = rd.next()? {
        let name = String::from_utf8_lossy(rec.id()).into_owned();
        descs.push(rec.desc().map(|d| String::from_utf8_lossy(d).into_owned()).unwrap_or_default());
        let s = Sequence::from_lines(name.clone(), rec.raw, rec.seq_len());
        seqs.push(mmsat::SeqInfo { name, len: s.len() });
        batch_bp += s.len();
        batch.push(((seqs.len() - 1) as u32, s));
        if batch_bp >= 500_000_000 {
            flush(&mut batch, &mut hits);
            batch_bp = 0;
        }
    }
    flush(&mut batch, &mut hits);
    progress.finish();
    let is_chrom = caller::chromosomes(&seqs, &descs, a.min_chrom);
    let nchrom = is_chrom.iter().filter(|&&c| c).count();
    let lens: Vec<usize> = seqs.iter().map(|s| s.len).collect();
    step!("{} sequences ({nchrom} chromosomes), {} k-mer hits kept", seqs.len(), hits.len());
    let stats = repeats::kmer_stats(hits, &lens, &is_chrom, a.window_share, a.min_window);
    let interspersed: Vec<&repeats::KmerStat> = stats.iter().filter(|s| s.tandem < 0.5).collect();
    let selected: Vec<&repeats::KmerStat> = interspersed
        .iter()
        .copied()
        .filter(|s| s.carrying * 2 >= nchrom && s.concentration - s.expected >= a.min_excess)
        .collect();
    step!(
        "{} k-mers with >= {} copies, {} interspersed, {} concentrated on >= half the chromosomes",
        stats.len(),
        repeats::MIN_COPIES,
        interspersed.len(),
        selected.len()
    );
    let ho = repeats::held_out(&stats, &is_chrom, a.min_excess, 20);
    step!(
        "held-out: chosen k-mers {:.0} per split; excess concentration on unseen chromosomes {:.3} (other k-mers {:.3}); agreement on one place {:.2} (other {:.2}); among carried copies {:.2} (other {:.2}); {:.0}% of places at ends; {} splits",
        ho.n_chosen, ho.chosen, ho.other, ho.agree, ho.agree_other, ho.agree_carried, ho.agree_carried_other, 100.0 * ho.at_ends, ho.splits
    );
    let mut w = create(&a.out, ".repeat_kmers.tsv")?;
    writeln!(w, "hash\tcopies\tpresent\tcarrying\tconcentration\texpected\ttandem\twindows")?;
    for s in stats.iter().filter(|s| s.carrying >= 2) {
        let wins: Vec<String> = s.windows.iter().map(|&(q, x, y)| format!("{}:{x}-{y}", seqs[q as usize].name)).collect();
        writeln!(
            w,
            "{:016x}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{:.3}\t{}",
            s.hash,
            s.copies,
            s.present,
            s.carrying,
            s.concentration,
            s.expected,
            s.tandem,
            wins.join(",")
        )?;
    }
    let peaks = repeats::peaks(&selected, &lens, &is_chrom, a.bin, a.smooth, a.smooth_share, 1);
    let mut w = create(&a.out, ".repeat_peaks.tsv")?;
    writeln!(w, "chrom\tstart\tend\tweight\tsecond\tratio\tkmers")?;
    for (s, p) in peaks.iter().enumerate() {
        if !is_chrom[s] {
            continue;
        }
        match p.first() {
            Some(p) => writeln!(
                w,
                "{}\t{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{}",
                seqs[s].name,
                p.start,
                p.end,
                p.weight,
                p.second,
                if p.second > 0.0 { p.weight / p.second } else { f64::INFINITY },
                p.kmers
            )?,
            None => writeln!(w, "{}\t-\t-\t0\t0\t0\t0", seqs[s].name)?,
        }
    }
    step!(
        "wrote {} and {}{}",
        with_suffix(&a.out, ".repeat_kmers.tsv").display(),
        with_suffix(&a.out, ".repeat_peaks.tsv").display(),
        run_log_note()
    );
    Ok(())
}

/// The files a command reads, for the start line and the provenance record.
fn inputs(cmd: &Cmd) -> Vec<PathBuf> {
    let mut v = Vec::new();
    match cmd {
        Cmd::Call(a) => {
            v.push(a.common.fasta.clone());
            v.extend(a.hic.iter().cloned());
            v.extend(a.hic_reads.iter().cloned());
            v.extend(a.meth.iter().cloned());
        }
        Cmd::Arrays(a) => v.push(a.common.fasta.clone()),
        Cmd::Repeats(a) => v.push(a.fasta.clone()),
        Cmd::MethBins(a) => {
            v.push(a.reads.clone());
            if a.fasta.as_os_str() != "-" {
                v.push(a.fasta.clone());
            }
        }
        Cmd::Eval(e) => {
            v.push(e.truth.clone());
            v.extend(e.calls.iter().cloned());
            v.extend(e.arrays.iter().cloned());
        }
    }
    v
}

fn dispatch(cli: &Cli) -> Result<()> {
    match &cli.cmd {
        Cmd::Call(a) => call(a),
        Cmd::Arrays(a) => arrays(a),
        Cmd::Repeats(a) => repeat_scan(a),
        Cmd::MethBins(a) => meth_bins(a),
        Cmd::Eval(e) => {
            anyhow::ensure!(e.calls.is_some() || e.arrays.is_some(), "give --calls and/or --arrays");
            let lines = cli.log.verbose > 0;
            provenance_line(&mut std::io::stdout().lock(), None)?;
            if let Some(a) = &e.arrays {
                eval::arrays(&e.truth, a, &e.kinds, &e.family, &e.precision_kinds, lines)?;
            }
            if let Some(c) = &e.calls {
                eval::calls(&e.truth, c, &e.kinds, e.tol, lines)?;
            }
            Ok(())
        }
    }
}

fn main() {
    let cli = Cli::parse();
    let (command, prefix, nt) = match &cli.cmd {
        Cmd::Call(a) => ("call", Some(&a.common.out), threads(a.common.threads)),
        Cmd::Arrays(a) => ("arrays", Some(&a.common.out), threads(a.common.threads)),
        Cmd::Repeats(a) => ("repeats", Some(&a.out), threads(a.threads)),
        Cmd::MethBins(a) => ("meth-bins", None, threads(a.threads)),
        Cmd::Eval(_) => ("eval", None, 1),
    };
    let files = inputs(&cli.cmd);
    // fingerprints the inputs (size, first and last MiB) before any output is created
    let prov = PROV.get_or_init(|| {
        mmio::provenance!()
            .args(std::env::args_os().skip(1))
            .off(cli.no_provenance)
            .full(cli.provenance_full)
            .inputs(&files)
    });
    // the run log: --log FILE, else PREFIX.log for the commands that write files
    let log_path = cli.log.file().map(Path::to_path_buf).or_else(|| prefix.map(|p| with_suffix(p, ".log")));
    if let Some(p) = &log_path {
        let _ = RUN_LOG.set(p.clone());
    }
    let run = mmio::log::init(
        mmio::log::config!()
            .command(command)
            .level(cli.log.level())
            .log_file(log_path.as_deref())
            .threads(nt)
            .data_to_stdout(matches!(cli.cmd, Cmd::MethBins(_) | Cmd::Eval(_)))
            .provenance(prov)
            .inputs(&files),
    )
    .unwrap_or_else(|e| {
        eprintln!("cdet: error: {e}");
        std::process::exit(1)
    });
    log_host();
    if let Err(e) = dispatch(&cli) {
        run.fail(e);
    }
}
