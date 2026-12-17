//! Hi-C evidence (M3): centromere clustering seen as trans contacts.
//!
//! Where centromeres cluster in the nucleus (Rabl-like, "Type I" genomes),
//! the centromere of one chromosome contacts the centromeres of the others
//! more than chance. Contacts (from aligned CRAM via mmst; chimeric reads
//! for read-1-only files) are binned genome-wide. With t(a) the trans
//! contacts of bin a and T their total, the expected trans contacts between
//! bins a and b are t(a)·t(b)/T.
//!
//! - Call check: observed / expected trans contacts between a chromosome's
//!   call and the other chromosomes' calls.
//! - Hi-C-only prediction: start each chromosome at the bin with the most
//!   strongly enriched trans contacts to any other chromosome, then
//!   iterate: move each to the bin (±1 bin smoothing) most enriched for
//!   contacts with the other chromosomes' current centromere bins.

use anyhow::{Context, Result};
use mmsat::SeqInfo;
use std::collections::HashMap;
use std::path::Path;

pub struct HicOptions {
    pub min_mapq: u8,
    pub target_bins: usize,
    /// keep only reads with at most this many differences (NM) from the
    /// assembly (hybrid samples)
    pub max_nm: Option<u32>,
}

pub struct Bins {
    pub size: usize,
    /// (sequence index, first bin, number of bins) per chromosome
    pub chroms: Vec<(usize, usize, usize)>,
    pub n: usize,
    /// dense symmetric contact counts
    pub m: Vec<u32>,
    /// chromosome index of each bin
    pub chrom_of: Vec<usize>,
    /// fine resolution for local refinement (bp)
    pub fine: usize,
    /// first fine bin of each chromosome (in `chroms` order), and the total
    pub fine_first: Vec<usize>,
    pub fine_n: usize,
    /// trans contacts as (fine bin, fine bin)
    pub fine_pairs: Vec<(u32, u32)>,
    /// chromosome lengths (bp), in `chroms` order
    pub lens: Vec<usize>,
}

impl Bins {
    fn at(&self, a: usize, b: usize) -> u32 {
        self.m[a * self.n + b]
    }
}

pub struct HicStats {
    pub contacts: u64,
    pub used: u64,
    pub trans: u64,
    pub summary: String,
}

fn nice_bin(genome: usize, target: usize) -> usize {
    const SIZES: [usize; 12] =
        [10_000, 20_000, 25_000, 50_000, 100_000, 200_000, 250_000, 500_000, 1_000_000, 2_000_000, 2_500_000, 5_000_000];
    let want = genome.div_ceil(target.max(1));
    SIZES.iter().copied().find(|&s| s >= want).unwrap_or(5_000_000)
}

/// Accumulates contacts between chromosomes into coarse bins, and trans
/// contacts into fine bins for local refinement.
struct Binner {
    b: Bins,
    used: u64,
    trans: u64,
}

impl Binner {
    fn new(seqs: &[SeqInfo], is_chrom: &[bool], target_bins: usize) -> Self {
        let genome: usize = seqs.iter().zip(is_chrom).filter(|x| *x.1).map(|x| x.0.len).sum();
        let size = nice_bin(genome, target_bins);
        let mut chroms = Vec::new();
        let mut first = 0;
        for (i, s) in seqs.iter().enumerate() {
            if is_chrom[i] {
                let nb = s.len.div_ceil(size);
                chroms.push((i, first, nb));
                first += nb;
            }
        }
        let n = first;
        let mut chrom_of = vec![0usize; n];
        for (ci, &(_, f, nb)) in chroms.iter().enumerate() {
            chrom_of[f..f + nb].fill(ci);
        }
        // fine bins: about a tenth of a coarse bin, at least 10 kb
        const FINE: [usize; 8] = [10_000, 20_000, 25_000, 50_000, 100_000, 200_000, 250_000, 500_000];
        let fine = FINE.iter().copied().rev().find(|&f| f <= size / 10).unwrap_or(10_000).min(size);
        let mut fine_first = Vec::with_capacity(chroms.len());
        let mut fine_n = 0;
        for &(si, _, _) in &chroms {
            fine_first.push(fine_n);
            fine_n += seqs[si].len.div_ceil(fine);
        }
        let lens = chroms.iter().map(|&(si, _, _)| seqs[si].len).collect();
        let b = Bins {
            size,
            chroms,
            n,
            m: vec![0u32; n * n],
            chrom_of,
            fine,
            fine_first,
            fine_n,
            fine_pairs: Vec::new(),
            lens,
        };
        Self { b, used: 0, trans: 0 }
    }

    /// Chromosome index of each sequence name.
    fn chrom_index<'a>(&self, seqs: &'a [SeqInfo]) -> HashMap<&'a str, usize> {
        self.b.chroms.iter().enumerate().map(|(ci, &(si, _, _))| (seqs[si].name.as_str(), ci)).collect()
    }

    /// A contact between chromosome `c1` at 0-based `p1` and `c2` at `p2`.
    #[inline]
    fn add(&mut self, c1: usize, p1: usize, c2: usize, p2: usize) {
        let b = &mut self.b;
        let (f1, f2) = (b.chroms[c1].1, b.chroms[c2].1);
        let x = f1 + p1 / b.size;
        let y = f2 + p2 / b.size;
        if x >= b.n || y >= b.n || p1 >= b.lens[c1] || p2 >= b.lens[c2] {
            return;
        }
        b.m[x * b.n + y] += 1;
        if x != y {
            b.m[y * b.n + x] += 1;
        }
        self.used += 1;
        if c1 != c2 {
            self.trans += 1;
            let fa = b.fine_first[c1] + p1 / b.fine;
            let fb = b.fine_first[c2] + p2 / b.fine;
            b.fine_pairs.push((fa as u32, fb as u32));
        }
    }
}

/// Bins the contacts of aligned Hi-C reads (CRAM, BAM or SAM) between
/// chromosomes. CRAM is read selectively (only the fields contacts need);
/// BAM and SAM are read whole.
pub fn load(path: &Path, seqs: &[SeqInfo], is_chrom: &[bool], o: &HicOptions) -> Result<(Bins, HicStats)> {
    use mmst::Source;
    let mut bn = Binner::new(seqs, is_chrom, o.target_bins);
    let r = mmst::open(path).with_context(|| format!("opening {}", path.display()))?;
    let ci = bn.chrom_index(seqs);
    let ref_chrom: Vec<Option<usize>> = r.header().refs.iter().map(|(name, _)| ci.get(name.as_str()).copied()).collect();
    if ref_chrom.iter().all(|x| x.is_none()) {
        anyhow::bail!("no Hi-C reference name matches an assembly chromosome");
    }
    let opts = mmst::hic::ContactOptions { min_mapq: o.min_mapq, max_nm: o.max_nm, ..Default::default() };
    let progress = mmio::log::progress("Hi-C", None, mmio::log::Unit::Count("contacts"));
    let mut add = |cs: &[mmst::hic::Contact]| {
        progress.add(cs.len() as u64);
        for c in cs {
            if let (Some(Some(c1)), Some(Some(c2))) = (ref_chrom.get(c.r1 as usize), ref_chrom.get(c.r2 as usize)) {
                bn.add(*c1, c.p1.saturating_sub(1) as usize, *c2, c.p2.saturating_sub(1) as usize);
            }
        }
    };
    let st = match r {
        mmst::AnyReader::Cram(mut c) => mmst::hic::contacts(&mut c, &opts, &mut add),
        mut other => mmst::hic::contacts_any(&mut other, &opts, &mut add),
    }
    .map_err(|e| anyhow::anyhow!("{e}"))?;
    progress.finish();
    let summary = format!(
        "{} records, {} primary ({} paired), {} duplicates, {} below MAPQ {}, {} pair + {} chimeric contacts",
        st.records, st.primary, st.paired, st.duplicates, st.low_mapq, o.min_mapq, st.pair_contacts, st.chimeric_contacts
    );
    let stats = HicStats { contacts: st.pair_contacts + st.chimeric_contacts, used: bn.used, trans: bn.trans, summary };
    Ok((bn.b, stats))
}

pub struct RawOptions {
    /// stop after this many read pairs (0: all)
    pub max_pairs: u64,
    /// place the first this many bases of each read (its 5' end)
    pub trim: usize,
    /// placer k-mer size and minimizer window
    pub k: u32,
    pub w: usize,
    /// skip read pairs whose first 32 bases on both mates were seen before
    /// (PCR and optical duplicates)
    pub dedup: bool,
}

/// Lock-free Bloom filter (two bits per key) for spotting duplicate read
/// pairs across threads.
struct Seen {
    bits: Vec<std::sync::atomic::AtomicU64>,
    mask: u64,
}

impl Seen {
    /// 16-32 bits per expected key (power-of-two size): at most 1.5% of new
    /// keys look seen.
    fn new(expected: u64) -> Self {
        let nbits = (expected.max(1 << 20) * 16).next_power_of_two();
        let words = (nbits / 64) as usize;
        Self { bits: (0..words).map(|_| std::sync::atomic::AtomicU64::new(0)).collect(), mask: nbits - 1 }
    }

    /// Records `h`; true if it was (probably) there already.
    #[inline]
    fn test_and_set(&self, h: u64) -> bool {
        use std::sync::atomic::Ordering::Relaxed;
        let a = h & self.mask;
        let b = (h.rotate_left(29) ^ 0x9e37_79b9_7f4a_7c15) & self.mask;
        let pa = self.bits[(a >> 6) as usize].fetch_or(1 << (a & 63), Relaxed) & (1 << (a & 63)) != 0;
        let pb = self.bits[(b >> 6) as usize].fetch_or(1 << (b & 63), Relaxed) & (1 << (b & 63)) != 0;
        pa && pb
    }
}

/// Hash of a read pair's first 32 bases on each mate.
#[inline]
fn pair_key(a: &[u8], b: &[u8]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for s in [a, b] {
        for c in s[..s.len().min(32)].chunks(8) {
            let mut w = [0u8; 8];
            w[..c.len()].copy_from_slice(c);
            h = (h ^ u64::from_le_bytes(w)).wrapping_mul(0x0000_0100_0000_01b3).rotate_left(23);
        }
        h ^= 0xff;
    }
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
    h ^ (h >> 33)
}

/// Places raw (unaligned) Hi-C read pairs and bins their contacts. Each
/// mate's 5' end is placed on its own (as Hi-C mappers do, so a read through
/// the ligation junction stays at its own end); bins of 10 kb and more need
/// where a read lands, not how it aligns. Read names and qualities are never
/// decoded.
pub fn load_pairs(
    reads: &[std::path::PathBuf],
    fasta: &Path,
    seqs: &[SeqInfo],
    is_chrom: &[bool],
    o: &HicOptions,
    ro: &RawOptions,
) -> Result<(Bins, HicStats)> {
    let t0 = std::time::Instant::now();
    let mut bn = Binner::new(seqs, is_chrom, o.target_bins);
    let ci = bn.chrom_index(seqs);
    let trim = ro.trim.max(20);
    // read -> (chromosome index, 0-based position), by unique minimizers
    let genome: u64 = seqs.iter().map(|s| s.len as u64).sum();
    mmio::log::step!("indexing unique {}-mer minimizers of {} to place reads", ro.k, fasta.display());
    let placer = cdet::place::Placer::build(fasta, genome, ro.k, ro.w)?;
    let index_note = format!(" ({} minimizers, {} MB)", placer.stats.minimizers, placer.stats.slots * 8 / 1_000_000);
    anyhow::ensure!(placer.n_seqs() == seqs.len(), "placer index and assembly disagree on sequence count");
    let seq_chrom: Vec<Option<usize>> = seqs.iter().map(|s| ci.get(s.name.as_str()).copied()).collect();
    let place = |seq: &[u8]| -> Option<(usize, usize)> {
        let (si, pos) = placer.place(seq, trim)?;
        Some(((*seq_chrom.get(si)?)?, pos as usize))
    };
    let ti = t0.elapsed().as_secs_f64();
    let want = mmst::Want { seq: true, ..Default::default() };
    let max_pairs = if ro.max_pairs == 0 { u64::MAX } else { ro.max_pairs };
    mmio::log::step!("placing read pairs by their first {trim} bases");
    let progress = mmio::log::progress("placing", (ro.max_pairs > 0).then_some(ro.max_pairs), mmio::log::Unit::Count("read pairs"));
    use std::sync::atomic::{AtomicU64, Ordering};
    let pairs = AtomicU64::new(0);
    let dups = AtomicU64::new(0);
    // raw ToL Hi-C CRAMs hold about 95 bytes per read pair
    let seen = ro.dedup.then(|| {
        let bytes: u64 = reads.iter().map(|p| std::fs::metadata(p).map(|m| m.len()).unwrap_or(0)).sum();
        Seen::new((bytes / 95).min(if ro.max_pairs == 0 { u64::MAX } else { ro.max_pairs }))
    });
    // binning on its own thread, so placement never waits for it
    let (btx, brx) = std::sync::mpsc::sync_channel::<Vec<(u32, u32, u32, u32)>>(256);
    let walk = std::thread::scope(|sc| {
        let binner = sc.spawn(move || {
            let mut both = 0u64;
            for out in brx {
                both += out.len() as u64;
                for (c1, p1, c2, p2) in out {
                    bn.add(c1 as usize, p1 as usize, c2 as usize, p2 as usize);
                }
            }
            (bn, both)
        });
        // every file into the same map and duplicate filter
        let mut res: Result<()> = Ok(());
        if reads.iter().all(|p| is_fastq(p)) {
            res = fastq_pairs(reads, max_pairs, |a: &[u8], b: &[u8], out: &mut Vec<(u32, u32, u32, u32)>| -> bool {
                if let Some(sn) = &seen
                    && sn.test_and_set(pair_key(a, b))
                {
                    return false;
                }
                if let Some((c1, p1)) = place(a)
                    && let Some((c2, p2)) = place(b)
                {
                    out.push((c1 as u32, p1 as u32, c2 as u32, p2 as u32));
                }
                true
            }, &pairs, &dups, &btx, &progress);
        }
        for path in reads.iter().filter(|p| !is_fastq(p)) {
            if pairs.load(Ordering::Relaxed) >= max_pairs {
                break;
            }
            let mut r = match mmst::open_cram(path) {
                Ok(r) => r,
                Err(e) => {
                    res = Err(anyhow::anyhow!("opening {}: {e}", path.display()));
                    break;
                }
            };
            let one = mmst::par::for_each_container_unordered(
            &mut r,
            &want,
            |_, recs| {
                let mut out: Vec<(u32, u32, u32, u32)> = Vec::with_capacity(recs.len() / 2);
                let (mut n, mut nd) = (0u64, 0u64);
                let mut i = 0;
                while i + 1 < recs.len() {
                    let (a, b) = (&recs[i], &recs[i + 1]);
                    if a.flag & 0x40 == 0 || b.flag & 0x80 == 0 || a.flag & 0x900 != 0 {
                        i += 1;
                        continue;
                    }
                    n += 1;
                    if let Some(sn) = &seen
                        && sn.test_and_set(pair_key(&a.seq, &b.seq))
                    {
                        nd += 1;
                        i += 2;
                        continue;
                    }
                    // a pair needs both ends: don't place mate 2 if mate 1 failed
                    if let Some((c1, p1)) = place(&a.seq)
                        && let Some((c2, p2)) = place(&b.seq)
                    {
                        out.push((c1 as u32, p1 as u32, c2 as u32, p2 as u32));
                    }
                    i += 2;
                }
                dups.fetch_add(nd, Ordering::Relaxed);
                Ok((n, out))
            },
            |(n, out): (u64, Vec<(u32, u32, u32, u32)>)| {
                progress.add(n);
                let total = pairs.fetch_add(n, Ordering::Relaxed) + n;
                let _ = btx.send(out);
                total < max_pairs
            },
        );
            if let Err(e) = one {
                res = Err(anyhow::anyhow!("{}: {e}", path.display()));
                break;
            }
        }
        drop(btx);
        let (bn, both) = binner.join().expect("binner thread");
        res.map(|_| (bn, both))
    });
    let (bn, both) = walk?;
    progress.finish();
    let pairs = pairs.into_inner();
    let dups = dups.into_inner();
    let how = format!("unique {}-mer minimizers, w {}", ro.k, ro.w);
    let tm = t0.elapsed().as_secs_f64() - ti;
    let summary = format!(
        "index {ti:.1}s{index_note}; {pairs} read pairs ({dups} duplicates skipped) placed by 5' {trim} bp ({how}) in {tm:.1}s ({:.2} M pairs/s), {both} with both ends placed",
        pairs as f64 / tm.max(1e-9) / 1e6
    );
    let stats = HicStats { contacts: both, used: bn.used, trans: bn.trans, summary };
    Ok((bn.b, stats))
}

/// Is this a FASTQ file (by name: .fq or .fastq, optionally .gz/.bgz)?
fn is_fastq(p: &Path) -> bool {
    let n = p.to_string_lossy().to_ascii_lowercase();
    let n = n.strip_suffix(".gz").or_else(|| n.strip_suffix(".bgz")).unwrap_or(&n).to_string();
    n.ends_with(".fq") || n.ends_with(".fastq")
}

/// A read name without a /1 or /2 suffix or anything after a space.
fn mate_name(id: &[u8]) -> &[u8] {
    let id = id.split(|&c| c == b' ' || c == b'\t').next().unwrap_or(id);
    if id.len() > 2 && id[id.len() - 2] == b'/' { &id[..id.len() - 2] } else { id }
}

/// Raw pairs from FASTQ files given as R1, R2 (, R1, R2 ...): read in
/// lockstep (mate names must match) on a reader thread, in batches placed
/// on rayon's pool. `each(mate1, mate2, out)` places a pair (false: a
/// duplicate). Only the first 128 bases of each mate are kept.
#[allow(clippy::too_many_arguments)]
fn fastq_pairs<F>(
    reads: &[std::path::PathBuf],
    max_pairs: u64,
    each: F,
    pairs: &std::sync::atomic::AtomicU64,
    dups: &std::sync::atomic::AtomicU64,
    btx: &std::sync::mpsc::SyncSender<Vec<(u32, u32, u32, u32)>>,
    progress: &mmio::log::Progress,
) -> Result<()>
where
    F: Fn(&[u8], &[u8], &mut Vec<(u32, u32, u32, u32)>) -> bool + Sync,
{
    use rayon::prelude::*;
    use std::sync::atomic::Ordering;
    anyhow::ensure!(reads.len() % 2 == 0, "FASTQ Hi-C reads come in R1,R2 file pairs");
    const BATCH: usize = 1 << 18;
    const KEEP: usize = 128;
    for files in reads.chunks(2) {
        let (tx, rx) = std::sync::mpsc::sync_channel::<Result<Vec<(Vec<u8>, Vec<u8>)>>>(2);
        let r = std::thread::scope(|sc| -> Result<()> {
            let (f1, f2) = (files[0].clone(), files[1].clone());
            sc.spawn(move || {
                let run = || -> Result<()> {
                    let mut r1 = mmft::open_with_threads(&f1, 4).with_context(|| format!("opening {}", f1.display()))?;
                    let mut r2 = mmft::open_with_threads(&f2, 4).with_context(|| format!("opening {}", f2.display()))?;
                    let mut sent = 0u64;
                    loop {
                        let mut batch = Vec::with_capacity(BATCH);
                        while batch.len() < BATCH && sent + (batch.len() as u64) < max_pairs {
                            let a = r1.next()?;
                            let (id1, s1) = match &a {
                                Some(x) => (mate_name(x.id()).to_vec(), x.bases()[..x.seq_len().min(KEEP)].to_vec()),
                                None => break,
                            };
                            let Some(y) = r2.next()? else { anyhow::bail!("{} ends before {}", f2.display(), f1.display()) };
                            anyhow::ensure!(
                                mate_name(y.id()) == id1.as_slice(),
                                "mates out of step: {} and {}",
                                String::from_utf8_lossy(&id1),
                                String::from_utf8_lossy(y.id())
                            );
                            batch.push((s1, y.bases()[..y.seq_len().min(KEEP)].to_vec()));
                        }
                        if batch.is_empty() {
                            return Ok(());
                        }
                        sent += batch.len() as u64;
                        if tx.send(Ok(batch)).is_err() {
                            return Ok(());
                        }
                    }
                };
                if let Err(e) = run() {
                    let _ = tx.send(Err(e));
                }
            });
            for batch in rx {
                let batch = batch?;
                let outs: Vec<(Vec<(u32, u32, u32, u32)>, u64)> = batch
                    .par_chunks(4096)
                    .map(|ch| {
                        let mut out = Vec::with_capacity(ch.len());
                        let mut nd = 0;
                        for (a, b) in ch {
                            if !each(a, b, &mut out) {
                                nd += 1;
                            }
                        }
                        (out, nd)
                    })
                    .collect();
                let n = batch.len() as u64;
                progress.add(n);
                for (out, nd) in outs {
                    dups.fetch_add(nd, Ordering::Relaxed);
                    let _ = btx.send(out);
                }
                if pairs.fetch_add(n, Ordering::Relaxed) + n >= max_pairs {
                    break;
                }
            }
            Ok(())
        });
        r?;
        if pairs.load(Ordering::Relaxed) >= max_pairs {
            break;
        }
    }
    Ok(())
}

/// Local refinement at `b.fine` resolution within two coarse bins of each
/// coarse prediction: the same iterative search on fine bins (±2 fine bins
/// smoothing), then an interval around the peak where the enrichment
/// stays above half its excess over 1. Returns (start, end, peak O/E).
fn refine(b: &Bins, pred: &[usize], lens: &[usize]) -> Vec<Option<(usize, usize, f64)>> {
    const R: usize = 2;
    const S: usize = 2;
    let nc = b.chroms.len();
    let mut tf = vec![0f64; b.fine_n];
    for &(x, y) in &b.fine_pairs {
        tf[x as usize] += 1.0;
        tf[y as usize] += 1.0;
    }
    let tot: f64 = tf.iter().sum();
    if tot <= 0.0 {
        return vec![None; nc];
    }
    // windows of fine bins
    let fine_len = |ci: usize| lens[ci].div_ceil(b.fine);
    let win: Vec<(usize, usize)> = (0..nc)
        .map(|ci| {
            let (_, f, _) = b.chroms[ci];
            let x = pred[ci] - f;
            let lo = x.saturating_sub(R) * b.size / b.fine;
            let hi = ((x + R + 1) * b.size / b.fine).min(fine_len(ci));
            (b.fine_first[ci] + lo, b.fine_first[ci] + hi)
        })
        .collect();
    let mut local = vec![u32::MAX; b.fine_n];
    let mut gl: Vec<usize> = Vec::new();
    for &(lo, hi) in &win {
        for g in lo..hi {
            local[g] = gl.len() as u32;
            gl.push(g);
        }
    }
    let k = gl.len();
    let mut w = vec![0u32; k * k];
    for &(x, y) in &b.fine_pairs {
        let (lx, ly) = (local[x as usize], local[y as usize]);
        if lx != u32::MAX && ly != u32::MAX {
            w[lx as usize * k + ly as usize] += 1;
            w[ly as usize * k + lx as usize] += 1;
        }
    }
    let nb = |ci: usize, g: usize, s: usize| -> Vec<usize> {
        let (lo, hi) = win[ci];
        (g.saturating_sub(s).max(lo)..=(g + s).min(hi - 1)).collect()
    };
    let oe = |a: &[usize], bs: &[usize]| -> f64 {
        let tb: f64 = bs.iter().map(|&y| tf[y]).sum();
        let (mut o, mut e) = (0f64, 0f64);
        for &x in a {
            let lx = local[x] as usize;
            for &y in bs {
                o += w[lx * k + local[y] as usize] as f64;
            }
            e += tf[x] * tb / tot;
        }
        if e > 0.0 { o / e } else { 0.0 }
    };
    let ok: Vec<bool> = {
        let mut v: Vec<f64> = gl.iter().map(|&g| tf[g]).filter(|&x| x > 0.0).collect();
        v.sort_by(f64::total_cmp);
        let med = v.get(v.len() / 2).copied().unwrap_or(0.0);
        (0..b.fine_n).map(|g| tf[g] > 0.0 && tf[g] >= 0.25 * med).collect()
    };
    // start at the middle of each coarse prediction
    let mut c: Vec<usize> = (0..nc)
        .map(|ci| {
            let (_, f, _) = b.chroms[ci];
            let mid = ((pred[ci] - f) * b.size + b.size / 2) / b.fine;
            (b.fine_first[ci] + mid).clamp(win[ci].0, win[ci].1 - 1)
        })
        .collect();
    for _ in 0..10 {
        let mut changed = false;
        for ci in 0..nc {
            // within the coarse neighbourhood, pool all partners: outlier
            // partners matter for finding the neighbourhood, not the peak in it
            let others: Vec<usize> = (0..nc).filter(|&cj| cj != ci).flat_map(|cj| nb(cj, c[cj], S)).collect();
            let (lo, hi) = win[ci];
            if let Some(best) = (lo..hi)
                .filter(|&g| ok[g])
                .max_by(|&x, &y| oe(&nb(ci, x, S), &others).total_cmp(&oe(&nb(ci, y, S), &others)))
                && best != c[ci]
            {
                c[ci] = best;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    (0..nc)
        .map(|ci| {
            let others: Vec<usize> = (0..nc).filter(|&cj| cj != ci).flat_map(|cj| nb(cj, c[cj], S)).collect();
            let (lo, hi) = win[ci];
            let prof: Vec<f64> = (lo..hi).map(|g| if ok[g] { oe(&nb(ci, g, 1), &others) } else { f64::NAN }).collect();
            let pk = c[ci] - lo;
            let peak = oe(&nb(ci, c[ci], S), &others);
            let thr = 1.0 + 0.5 * (prof[pk].max(peak) - 1.0).max(0.0);
            // extend while above threshold; low-coverage bins neither stop nor count
            let (mut l, mut r) = (pk, pk);
            while l > 0 && (prof[l - 1].is_nan() || prof[l - 1] >= thr) {
                l -= 1;
            }
            while r + 1 < prof.len() && (prof[r + 1].is_nan() || prof[r + 1] >= thr) {
                r += 1;
            }
            let f0 = b.fine_first[ci];
            Some(((lo + l - f0) * b.fine, ((lo + r + 1 - f0) * b.fine).min(lens[ci]), peak))
        })
        .collect()
}

pub struct ChromHic {
    /// observed/expected trans contacts of the call with the other calls
    pub call_enrichment: Option<f64>,
    /// Hi-C-only centromere bin (start, end) and its enrichment
    pub predicted: Option<(usize, usize, f64)>,
}

pub struct HicResult {
    pub bin: usize,
    pub per_chrom: Vec<ChromHic>,
    /// all calls against all calls
    pub call_enrichment: Option<f64>,
    /// predicted bins against each other
    pub predicted_enrichment: f64,
    /// chromosome-end bins against each other (telomere clustering)
    pub end_enrichment: f64,
    /// Partner agreement, independent of the search: per chromosome the
    /// interior locus (start, end bp) most of its partner chromosomes' best
    /// trans contacts point to, the share of partners that do, and a Monte
    /// Carlo p-value against partners pointing anywhere.
    pub agreement: Vec<Option<(usize, usize, f64, f64)>>,
    /// chromosomes with significant agreement (p < 0.01), of those tested
    pub agreeing: (usize, usize),
    /// of the agreeing chromosomes, how many agree next to the excluded ends
    /// (telomere-driven rather than centromeric clustering)
    pub agreeing_at_ends: usize,
    /// Out-of-sample clustering (see [`held_out`]): mean and spread over
    /// random splits of the O/E among loci chosen without their own
    /// contacts, the same for random interior bins (the baseline from
    /// compartments), and the share of chosen loci next to chromosome ends.
    pub held_out: HeldOut,
}

/// Result of [`held_out`].
#[derive(Clone, Copy, Debug, Default)]
pub struct HeldOut {
    pub enrichment: f64,
    pub sd: f64,
    pub random: f64,
    pub at_ends: f64,
    pub splits: usize,
}

/// Trans coverage per bin and its total.
fn trans_cov(b: &Bins) -> (Vec<f64>, f64) {
    let mut t = vec![0f64; b.n];
    for a in 0..b.n {
        let ca = b.chrom_of[a];
        let row = &b.m[a * b.n..(a + 1) * b.n];
        t[a] = row.iter().enumerate().filter(|(x, _)| b.chrom_of[*x] != ca).map(|(_, &v)| v as f64).sum();
    }
    let tot = t.iter().sum::<f64>();
    (t, tot)
}

/// Pooled O/E over partner chromosomes after dropping the most enriched
/// quarter of them: clustering raises contacts with most partners, a
/// translocation, misjoin or library artefact with one or two, and pooling
/// the rest keeps the counting power a median would lose.
fn trimmed_pool(mut v: Vec<(f64, f64)>) -> f64 {
    v.retain(|x| x.1 > 0.0);
    if v.is_empty() {
        return 0.0;
    }
    v.sort_by(|a, b| (a.0 / a.1).total_cmp(&(b.0 / b.1)));
    let keep = v.len() - v.len() / 4;
    let (o, e) = v[..keep].iter().fold((0.0, 0.0), |s, x| (s.0 + x.0, s.1 + x.1));
    if e > 0.0 { o / e } else { 0.0 }
}

/// Mean after dropping the largest quarter.
fn trimmed_mean(mut v: Vec<f64>) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    v.sort_by(f64::total_cmp);
    let keep = v.len() - v.len() / 4;
    v[..keep].iter().sum::<f64>() / keep as f64
}

/// Observed and expected trans contacts between bin set `a` and bin set `bs`.
fn obs_exp(b: &Bins, t: &[f64], tot: f64, a: &[usize], bs: &[usize]) -> (f64, f64) {
    let (mut o, mut e) = (0f64, 0f64);
    let tb: f64 = bs.iter().map(|&y| t[y]).sum();
    for &x in a {
        for &y in bs {
            o += b.at(x, y) as f64;
        }
        e += t[x] * tb / tot.max(1.0);
    }
    (o, e)
}

/// Observed / expected trans contacts among a set of calls (one per
/// chromosome, in `b.chroms` order): pooled over chromosomes (None with
/// fewer than two calls), and for each call against the others.
pub fn calls_enrichment(b: &Bins, calls: &[Option<(usize, usize)>]) -> (Option<f64>, Vec<Option<f64>>) {
    let (t, tot) = trans_cov(b);
    let nc = b.chroms.len();
    let bins: Vec<Vec<usize>> = (0..nc)
        .map(|ci| {
            calls[ci]
                .map(|(s, e)| {
                    let (_, f, nb) = b.chroms[ci];
                    let (lo, hi) = (s / b.size, (e.saturating_sub(1) / b.size).min(nb - 1));
                    (lo..=hi).map(|x| f + x).collect()
                })
                .unwrap_or_default()
        })
        .collect();
    let mut per = vec![None; nc];
    if bins.iter().filter(|x| !x.is_empty()).count() < 2 {
        return (None, per);
    }
    let (mut so, mut se) = (0f64, 0f64);
    for ci in 0..nc {
        if bins[ci].is_empty() {
            continue;
        }
        let others: Vec<usize> = (0..nc).filter(|&cj| cj != ci).flat_map(|cj| bins[cj].iter().copied()).collect();
        let (o, e) = obs_exp(b, &t, tot, &bins[ci], &others);
        so += o;
        se += e;
        per[ci] = (e > 0.0).then(|| o / e);
    }
    ((se > 0.0).then(|| so / se), per)
}

/// `calls[i]`: the call (start, end) on chromosome i (in `b.chroms` order).
pub fn analyse(b: &Bins, calls: &[Option<(usize, usize)>]) -> HicResult {
    let (t, tot) = trans_cov(b);
    let nc = b.chroms.len();
    let bins_of = |ci: usize, s: usize, e: usize| -> Vec<usize> {
        let (_, f, nb) = b.chroms[ci];
        let (lo, hi) = (s / b.size, (e.saturating_sub(1) / b.size).min(nb - 1));
        (lo..=hi).map(|x| f + x).collect()
    };
    let call_bins: Vec<Vec<usize>> =
        (0..nc).map(|ci| calls[ci].map(|(s, e)| bins_of(ci, s, e)).unwrap_or_default()).collect();
    let mut per = Vec::with_capacity(nc);
    let (mut so, mut se) = (0f64, 0f64);
    for ci in 0..nc {
        if call_bins[ci].is_empty() {
            per.push(ChromHic { call_enrichment: None, predicted: None });
            continue;
        }
        let others: Vec<usize> = (0..nc).filter(|&cj| cj != ci).flat_map(|cj| call_bins[cj].iter().copied()).collect();
        let (o, e) = obs_exp(b, &t, tot, &call_bins[ci], &others);
        so += o;
        se += e;
        per.push(ChromHic { call_enrichment: (e > 0.0).then(|| o / e), predicted: None });
    }
    let call_enrichment = (se > 0.0).then(|| so / se);
    if let Some(path) = std::env::var_os("CDET_HIC_DUMP") {
        // per bin: O/E with the other chromosomes' calls and with their end bins
        use std::io::Write;
        let mut w = std::io::BufWriter::new(std::fs::File::create(path).expect("dump"));
        let ends: Vec<Vec<usize>> = (0..nc)
            .map(|ci| {
                let (_, f, nb) = b.chroms[ci];
                vec![f, f + nb - 1]
            })
            .collect();
        for ci in 0..nc {
            let (_, f, nb) = b.chroms[ci];
            let oc: Vec<usize> = (0..nc).filter(|&cj| cj != ci).flat_map(|cj| call_bins[cj].iter().copied()).collect();
            let oe: Vec<usize> = (0..nc).filter(|&cj| cj != ci).flat_map(|cj| ends[cj].iter().copied()).collect();
            for a in f..f + nb {
                let (o1, e1) = obs_exp(b, &t, tot, &[a], &oc);
                let (o2, e2) = obs_exp(b, &t, tot, &[a], &oe);
                let _ = writeln!(
                    w,
                    "{ci}\t{}\t{}\t{:.3}\t{:.3}",
                    (a - f) * b.size,
                    t[a],
                    if e1 > 0.0 { o1 / e1 } else { 0.0 },
                    if e2 > 0.0 { o2 / e2 } else { 0.0 }
                );
            }
        }
    }

    // Hi-C-only prediction
    let med = {
        let mut v: Vec<f64> = t.iter().copied().filter(|&x| x > 0.0).collect();
        v.sort_by(f64::total_cmp);
        v.get(v.len() / 2).copied().unwrap_or(0.0)
    };
    // telomeres cluster too (Rabl; Arabidopsis at the nucleolus) and often
    // more strongly: keep the search off chromosome ends (the larger of two
    // bins and 2% of the chromosome). A telocentric centromere is missed.
    let end_bins = |ci: usize| -> usize {
        let (si, _, nb) = b.chroms[ci];
        let _ = si;
        (2usize).max((nb as f64 * 0.02).ceil() as usize).min(nb / 2)
    };
    let interior = |a: usize| -> bool {
        let ci = b.chrom_of[a];
        let (_, f, nb) = b.chroms[ci];
        let (i, e) = (a - f, end_bins(ci));
        i >= e && i + e < nb
    };
    let ok = |a: usize| t[a] >= 0.25 * med && t[a] > 0.0 && interior(a);
    let near = |ci: usize, x: usize| -> Vec<usize> {
        let (_, f, nb) = b.chroms[ci];
        let i = x - f;
        (i.saturating_sub(1)..=(i + 1).min(nb - 1)).map(|k| f + k).collect()
    };
    // Coarse search, with partner chromosomes pooled (all counting power) or
    // trimmed (the most enriched quarter of partners left out, so a
    // translocation, misjoin or library artefact joining one or two
    // chromosomes cannot pull a chromosome's call). Each starts per
    // chromosome at the bin with the best enrichment against each partner
    // on average, then iterates against the other chromosomes' current calls.
    let search = |trim: bool| -> Vec<usize> {
        let agg = |v: Vec<f64>| if trim { trimmed_mean(v) } else { v.iter().sum::<f64>() / v.len().max(1) as f64 };
        let mut pred: Vec<usize> = (0..nc)
            .map(|ci| {
                let (_, f, nb) = b.chroms[ci];
                let s = |a: usize| -> f64 {
                    agg((0..nc)
                        .filter(|&cj| cj != ci)
                        .map(|cj| {
                            let (_, g, mb) = b.chroms[cj];
                            (g..g + mb)
                                .filter(|&c| ok(c))
                                .map(|c| b.at(a, c) as f64 * tot / (t[a] * t[c]))
                                .fold(0.0, f64::max)
                        })
                        .collect())
                };
                (f..f + nb).filter(|&a| ok(a)).max_by(|&x, &y| s(x).total_cmp(&s(y))).unwrap_or(f)
            })
            .collect();
        for _ in 0..10 {
            let mut changed = false;
            for ci in 0..nc {
                let (_, f, nb) = b.chroms[ci];
                let partners: Vec<Vec<usize>> =
                    (0..nc).filter(|&cj| cj != ci).map(|cj| near(cj, pred[cj])).collect();
                let r = |a: usize| {
                    let mine = near(ci, a);
                    let v: Vec<(f64, f64)> = partners.iter().map(|pb| obs_exp(b, &t, tot, &mine, pb)).collect();
                    if trim {
                        trimmed_pool(v)
                    } else {
                        let (o, e) = v.iter().fold((0.0, 0.0), |s, x| (s.0 + x.0, s.1 + x.1));
                        if e > 0.0 { o / e } else { 0.0 }
                    }
                };
                let best = (f..f + nb).filter(|&a| ok(a)).max_by(|&x, &y| r(x).total_cmp(&r(y)));
                if let Some(a) = best
                    && a != pred[ci]
                {
                    pred[ci] = a;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        pred
    };
    // The search can settle on any set of mutually clustering loci (in
    // Impatiens one Hi-C library supports two such sets). Run it from more
    // than one start and keep the solution with the highest overall
    // enrichment between its calls, the quantity being maximised.
    let objective = |pred: &[usize]| -> f64 {
        let (mut o, mut e) = (0f64, 0f64);
        for ci in 0..nc {
            let others: Vec<usize> = (0..nc).filter(|&cj| cj != ci).flat_map(|cj| near(cj, pred[cj])).collect();
            let (a, b_) = obs_exp(b, &t, tot, &near(ci, pred[ci]), &others);
            o += a;
            e += b_;
        }
        if e > 0.0 { o / e } else { 0.0 }
    };
    let candidates = [search(false), search(true)];
    let scores: Vec<f64> = candidates.iter().map(|p| objective(p)).collect();
    mmio::log::detail!("Hi-C search: objective {:.3} from pooled partners, {:.3} trimmed", scores[0], scores[1]);
    let pick = if scores[1] > scores[0] { 1 } else { 0 };
    let pred = candidates[pick].clone();
    let (mut po, mut pe) = (0f64, 0f64);
    for ci in 0..nc {
        let (_, f, _) = b.chroms[ci];
        let others: Vec<usize> = (0..nc).filter(|&cj| cj != ci).flat_map(|cj| near(cj, pred[cj])).collect();
        let (o, e) = obs_exp(b, &t, tot, &near(ci, pred[ci]), &others);
        po += o;
        pe += e;
        let x = pred[ci] - f;
        per[ci].predicted = Some((x * b.size, (x + 1) * b.size, if e > 0.0 { o / e } else { 0.0 }));
    }
    if b.fine < b.size {
        for (ci, r) in refine(b, &pred, &b.lens).into_iter().enumerate() {
            if let Some(r) = r {
                per[ci].predicted = Some(r);
            }
        }
    }
    // end-bin clustering, for comparison
    let ends: Vec<Vec<usize>> = (0..nc)
        .map(|ci| {
            let (_, f, nb) = b.chroms[ci];
            let e = end_bins(ci);
            (f..f + e).chain(f + nb - e..f + nb).collect()
        })
        .collect();
    let (mut eo, mut ee) = (0f64, 0f64);
    for ci in 0..nc {
        let others: Vec<usize> = (0..nc).filter(|&cj| cj != ci).flat_map(|cj| ends[cj].iter().copied()).collect();
        let (o, e) = obs_exp(b, &t, tot, &ends[ci], &others);
        eo += o;
        ee += e;
    }
    let (agreement, agreeing, agreeing_at_ends) = partner_agreement(b, &t, tot, &ok, &end_bins);
    let held_out = held_out(b, &t, tot, &ok, &near, &end_bins);
    HicResult {
        bin: b.size,
        per_chrom: per,
        call_enrichment,
        predicted_enrichment: if pe > 0.0 { po / pe } else { 0.0 },
        end_enrichment: if ee > 0.0 { eo / ee } else { 0.0 },
        agreement,
        agreeing,
        agreeing_at_ends,
        held_out,
    }
}

/// Out-of-sample test of centromere clustering. Chromosomes are split at
/// random into halves A and B; loci are found in A from A's contacts only
/// (the same iterative search), each B chromosome's locus is the bin most
/// enriched for contacts with A's loci, and the score is the O/E among B's
/// loci -- contacts no step used to choose them. Clustering centromeres
/// carry over to these unseen contacts; the best of many bins chosen by
/// noise, a translocation or one hotspot does not. Compartments raise any
/// selection a little, so the same is measured for random interior bins.
#[allow(clippy::type_complexity)]
fn held_out(
    b: &Bins,
    t: &[f64],
    tot: f64,
    ok: &dyn Fn(usize) -> bool,
    near: &dyn Fn(usize, usize) -> Vec<usize>,
    end_bins: &dyn Fn(usize) -> usize,
) -> HeldOut {
    let nc = b.chroms.len();
    if nc < 4 {
        return HeldOut::default();
    }
    let usable: Vec<Vec<usize>> = (0..nc)
        .map(|ci| {
            let (_, f, nb) = b.chroms[ci];
            (f..f + nb).filter(|&a| ok(a)).collect()
        })
        .collect();
    let pooled = |mine: &[usize], others: &[usize]| -> f64 {
        let (o, e) = obs_exp(b, t, tot, mine, others);
        if e > 0.0 { o / e } else { 0.0 }
    };
    // among a set of (chromosome, bin): O/E of each against the others, pooled
    let mutual = |set: &[(usize, usize)]| -> f64 {
        let (mut o, mut e) = (0f64, 0f64);
        for (k, &(ci, a)) in set.iter().enumerate() {
            let others: Vec<usize> =
                set.iter().enumerate().filter(|(j, _)| *j != k).flat_map(|(_, &(cj, x))| near(cj, x)).collect();
            let (oo, ee) = obs_exp(b, t, tot, &near(ci, a), &others);
            o += oo;
            e += ee;
        }
        if e > 0.0 { o / e } else { 0.0 }
    };
    let mut rng = 0x2545_f491_4f6c_dd1du64;
    let mut next = move || {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        rng
    };
    let (mut scores, mut randoms, mut ends, mut chosen) = (Vec::new(), Vec::new(), 0usize, 0usize);
    for _ in 0..20 {
        let mut order: Vec<usize> = (0..nc).filter(|&ci| !usable[ci].is_empty()).collect();
        for i in (1..order.len()).rev() {
            order.swap(i, (next() % (i as u64 + 1)) as usize);
        }
        let (a, bset) = order.split_at(order.len() / 2);
        if a.len() < 2 || bset.len() < 2 {
            continue;
        }
        // search within A only
        let mut pa: Vec<usize> = a
            .iter()
            .map(|&ci| {
                let others: Vec<usize> = a.iter().filter(|&&cj| cj != ci).flat_map(|&cj| usable[cj].iter().copied()).collect();
                *usable[ci].iter().max_by(|&&x, &&y| pooled(&near(ci, x), &others).total_cmp(&pooled(&near(ci, y), &others))).expect("usable")
            })
            .collect();
        for _ in 0..10 {
            let mut changed = false;
            for (k, &ci) in a.iter().enumerate() {
                let partners: Vec<usize> =
                    a.iter().enumerate().filter(|(j, _)| *j != k).flat_map(|(j, &cj)| near(cj, pa[j])).collect();
                let best = *usable[ci]
                    .iter()
                    .max_by(|&&x, &&y| pooled(&near(ci, x), &partners).total_cmp(&pooled(&near(ci, y), &partners)))
                    .expect("usable");
                if best != pa[k] {
                    pa[k] = best;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        let anchors: Vec<usize> = a.iter().zip(&pa).flat_map(|(&ci, &x)| near(ci, x)).collect();
        // B's loci from contacts with A's loci alone
        let pb: Vec<(usize, usize)> = bset
            .iter()
            .map(|&ci| {
                let x = *usable[ci]
                    .iter()
                    .max_by(|&&x, &&y| pooled(&near(ci, x), &anchors).total_cmp(&pooled(&near(ci, y), &anchors)))
                    .expect("usable");
                (ci, x)
            })
            .collect();
        for &(ci, x) in &pb {
            let (_, f, nb) = b.chroms[ci];
            let (i, e) = (x - f, end_bins(ci));
            chosen += 1;
            if i < e + 2 || i + e + 2 >= nb {
                ends += 1;
            }
        }
        scores.push(mutual(&pb));
        let rb: Vec<(usize, usize)> =
            bset.iter().map(|&ci| (ci, usable[ci][(next() % usable[ci].len() as u64) as usize])).collect();
        randoms.push(mutual(&rb));
    }
    if scores.is_empty() {
        return HeldOut::default();
    }
    let n = scores.len() as f64;
    let mean = scores.iter().sum::<f64>() / n;
    let sd = (scores.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n).sqrt();
    HeldOut {
        enrichment: mean,
        sd,
        random: randoms.iter().sum::<f64>() / randoms.len() as f64,
        at_ends: ends as f64 / chosen.max(1) as f64,
        splits: scores.len(),
    }
}

/// For every pair of chromosomes, the interior bin pair with the strongest
/// trans enrichment (3x3 bins pooled, at least 3 contacts expected); per
/// chromosome, the locus its partners' best pairs agree on (within one
/// bin) and a p-value for that much agreement if they pointed at random
/// usable bins. Centromere clustering makes partners agree on one interior
/// locus; compartments scatter them; telomere clustering piles them next
/// to the (excluded) ends. No search, so no selection bias from one.
#[allow(clippy::type_complexity)]
fn partner_agreement(
    b: &Bins,
    t: &[f64],
    tot: f64,
    ok: &dyn Fn(usize) -> bool,
    end_bins: &dyn Fn(usize) -> usize,
) -> (Vec<Option<(usize, usize, f64, f64)>>, (usize, usize), usize) {
    let nc = b.chroms.len();
    let mut points: Vec<Vec<usize>> = vec![Vec::new(); nc];
    let win = |ci: usize, i: usize| -> std::ops::RangeInclusive<usize> {
        let (_, f, nb) = b.chroms[ci];
        f + i.saturating_sub(1)..=f + (i + 1).min(nb - 1)
    };
    for ci in 0..nc {
        for cj in ci + 1..nc {
            let (_, fi, ni) = b.chroms[ci];
            let (_, fj, nj) = b.chroms[cj];
            let mut best: Option<(f64, usize, usize)> = None;
            for i in 0..ni {
                if !ok(fi + i) {
                    continue;
                }
                let ti: f64 = win(ci, i).map(|x| t[x]).sum();
                for j in 0..nj {
                    if !ok(fj + j) {
                        continue;
                    }
                    let tj: f64 = win(cj, j).map(|y| t[y]).sum();
                    let e = ti * tj / tot.max(1.0);
                    if e < 3.0 {
                        continue;
                    }
                    let o: f64 = win(ci, i).flat_map(|x| win(cj, j).map(move |y| (x, y))).map(|(x, y)| b.at(x, y) as f64).sum();
                    let r = o / e;
                    if best.is_none_or(|bb| r > bb.0) {
                        best = Some((r, i, j));
                    }
                }
            }
            if let Some((_, i, j)) = best {
                points[ci].push(i);
                points[cj].push(j);
            }
        }
    }
    // the most-supported locus: (bin, partners within one bin)
    let mode = |p: &[usize]| -> (usize, usize) {
        let hi = p.iter().copied().max().unwrap_or(0);
        (0..=hi).map(|m| (m, p.iter().filter(|&&x| x.abs_diff(m) <= 1).count())).max_by_key(|x| x.1).unwrap_or((0, 0))
    };
    let mut rng = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move || {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        rng
    };
    let mut out = Vec::with_capacity(nc);
    let (mut agree, mut tested, mut at_ends) = (0, 0, 0);
    for ci in 0..nc {
        let (_, f, nb) = b.chroms[ci];
        let usable: Vec<usize> = (0..nb).filter(|&i| ok(f + i)).collect();
        let p = &points[ci];
        if p.len() < 4 || usable.len() < 8 {
            out.push(None);
            continue;
        }
        tested += 1;
        let (m, k) = mode(p);
        // null: each partner points at a random usable bin
        let draws = 1000;
        let mut ge = 0;
        let mut sim = vec![0usize; p.len()];
        for _ in 0..draws {
            for x in sim.iter_mut() {
                *x = usable[(next() % usable.len() as u64) as usize];
            }
            if mode(&sim).1 >= k {
                ge += 1;
            }
        }
        let pv = (1 + ge) as f64 / (1 + draws) as f64;
        if pv < 0.01 {
            agree += 1;
            let e = end_bins(ci);
            if m < e + 2 || m + e + 2 >= nb {
                at_ends += 1;
            }
        }
        out.push(Some((m * b.size, (m + 1) * b.size, k as f64 / p.len() as f64, pv)));
    }
    (out, (agree, tested), at_ends)
}
