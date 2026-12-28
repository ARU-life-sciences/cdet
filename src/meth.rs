//! CpG methylation (5mC) as centromere evidence.
//!
//! Active centromeres sit in a dip of CpG methylation: the centromere dip
//! region (CDR) of human alpha-satellite arrays. In the donkey (one mule's
//! HiFi 5mC, ~2x per haplotype), satellite arrays carrying CENP-A are less
//! methylated than the same families' other arrays (median 0.55 against
//! 0.70), and inside a Hi-C centromere interval the deepest 50 kb dip falls
//! in the CENP-A domain on 10 of 13 chromosomes. A genome-wide scan for the
//! deepest dip does not find centromeres (the arms dip as deeply), so the
//! evidence is used to choose among and refine candidates, not to locate.
//!
//! Input is either aligned reads carrying `MM`/`ML` (5mC as `C+m`; BAM,
//! CRAM or SAM, e.g. HiFi reads mapped with `samtools fastq -T MM,ML |
//! minimap2 -y`), or per-CpG methylation as bedMethyl (modkit pileup),
//! pb-CpG-tools BED or a 4-column bedGraph. Everything is binned at [`BIN`] bp.

use anyhow::{Context, Result, bail};
use mmsat::SeqInfo;
use std::collections::HashMap;
use std::io::BufRead;
use std::path::Path;
use std::sync::Mutex;

/// Bin size (bp).
pub const BIN: usize = 5_000;
/// Fewest calls for a locus (inside, and in its flanks) to be scored.
pub const MIN_LOCUS_CALLS: u64 = 200;
/// Flank on each side of a locus (bp), outside satellite arrays.
pub const FLANK: usize = 500_000;
/// Dip window (bins) at low depth, and its background: 50 kb against 1 Mb.
/// With one mule's HiFi 5mC (~1.7x per haplotype), smaller windows hold a
/// read or two and the core strayed (lost 1 of 15 CENP-A domains at 20-30 kb).
pub const DIP_BINS: usize = 10;
/// Dip window (bins) at [`DEEP`] or more: 20 kb. On the five T2T apes (ONT
/// CpG tracks, CENP-A domains from DiMeLo-seq, 55-550 kb), the core lay in
/// the domain on 114 of 121 calls hitting it, against 102 with 50 kb on the
/// same calls (chimpanzee 22 against 11 of 25: domains of 55-305 kb, median
/// 145). With related families joining the call ([`crate::caller::RELATED_SHARE`]):
/// 113 of 117, with `--skip-caps`.
pub const DIP_BINS_DEEP: usize = 4;
/// Mean depth (reads per CpG) from which [`DIP_BINS_DEEP`] is used. A
/// bedGraph has per-site means without counts and is taken as deep.
pub const DEEP: f64 = 10.0;
pub const BACKGROUND_BINS: usize = 200;
/// Fewest calls in a dip window or its background.
pub const MIN_WINDOW_CALLS: u64 = 20;

/// Per-bin CpG calls and summed methylation, per sequence, with prefix sums.
pub struct MethBins {
    calls: Vec<Vec<u64>>,
    modsum: Vec<Vec<f64>>,
    cum_calls: Vec<Vec<u64>>,
    cum_mod: Vec<Vec<f64>>,
    /// the dip window (bins), [`DIP_BINS`] or [`DIP_BINS_DEEP`]
    pub dip_bins: usize,
}

/// What loading saw.
#[derive(Default, Debug, Clone)]
pub struct MethStats {
    pub records: u64,
    pub used: u64,
    pub with_calls: u64,
    pub calls: u64,
    pub low_mapq: u64,
    /// records whose MM/ML could not be placed (hard clips, malformed tags)
    pub unplaced: u64,
    pub skipped_lines: u64,
    /// reference bases covered by the reads used (reads input)
    pub aligned_bp: u64,
    /// mean reads per CpG: from aligned bases (reads) or coverage per site
    /// (bedMethyl, pb-CpG-tools); None for a bedGraph
    pub depth: Option<f64>,
    pub summary: String,
}

/// Methylation of a locus: calls-weighted means inside and in the flanks.
#[derive(Clone, Copy, Debug)]
pub struct LocusMeth {
    pub inside: f64,
    pub flank: f64,
    /// flank - inside: positive when the locus is hypomethylated
    pub step: f64,
    pub calls: u64,
}

/// The deepest dip in a region: the window's mean below the 1 Mb mean.
#[derive(Clone, Copy, Debug)]
pub struct Dip {
    pub start: usize,
    pub end: usize,
    /// 1 Mb mean - window mean (positive = a dip)
    pub depth: f64,
}

impl MethBins {
    pub fn new(seqs: &[SeqInfo]) -> Self {
        let calls = seqs.iter().map(|s| vec![0; s.len / BIN + 1]).collect();
        let modsum = seqs.iter().map(|s| vec![0.0; s.len / BIN + 1]).collect();
        MethBins { calls, modsum, cum_calls: Vec::new(), cum_mod: Vec::new(), dip_bins: DIP_BINS }
    }

    /// Multiplies every bin's summed methylation by `f` (before [`finish`](Self::finish)).
    pub fn scale(&mut self, f: f64) {
        for v in self.modsum.iter_mut().flatten() {
            *v *= f;
        }
    }

    /// Adds `n` calls with summed methylation `m` at `pos` of sequence `seq`.
    pub fn add(&mut self, seq: usize, pos: usize, n: u64, m: f64) {
        if let Some(b) = self.calls.get_mut(seq).and_then(|v| v.get_mut(pos / BIN)) {
            *b += n;
            self.modsum[seq][pos / BIN] += m;
        }
    }

    /// Builds the prefix sums; call once after the last [`add`](Self::add).
    pub fn finish(&mut self) {
        self.cum_calls = self
            .calls
            .iter()
            .map(|v| std::iter::once(0).chain(v.iter().scan(0u64, |a, &x| {
                *a += x;
                Some(*a)
            })).collect())
            .collect();
        self.cum_mod = self
            .modsum
            .iter()
            .map(|v| std::iter::once(0.0).chain(v.iter().scan(0f64, |a, &x| {
                *a += x;
                Some(*a)
            })).collect())
            .collect();
    }

    /// Each bin's calls and summed methylation, in order.
    pub fn bins(&self, seq: usize) -> impl Iterator<Item = (u64, f64)> + '_ {
        self.calls[seq].iter().copied().zip(self.modsum[seq].iter().copied())
    }

    fn nbins(&self, seq: usize) -> usize {
        self.calls[seq].len()
    }

    /// Calls and summed methylation over bins [a, b) (clipped).
    fn window(&self, seq: usize, a: usize, b: usize) -> (u64, f64) {
        let n = self.nbins(seq);
        let (a, b) = (a.min(n), b.min(n));
        if a >= b {
            return (0, 0.0);
        }
        (self.cum_calls[seq][b] - self.cum_calls[seq][a], self.cum_mod[seq][b] - self.cum_mod[seq][a])
    }

    /// Calls and mean methylation over the chromosomes.
    pub fn genome(&self, is_chrom: &[bool]) -> (u64, f64) {
        let (mut n, mut m) = (0u64, 0f64);
        for (s, &c) in is_chrom.iter().enumerate() {
            if c && s < self.calls.len() {
                let k = self.nbins(s);
                let (a, b) = self.window(s, 0, k);
                n += a;
                m += b;
            }
        }
        (n, if n > 0 { m / n as f64 } else { f64::NAN })
    }

    /// Median calls per bin over the chromosomes.
    pub fn median_bin_calls(&self, is_chrom: &[bool]) -> u64 {
        let mut v: Vec<u64> = is_chrom.iter().enumerate().filter(|x| *x.1 && x.0 < self.calls.len()).flat_map(|(s, _)| self.calls[s].iter().copied()).collect();
        if v.is_empty() {
            return 0;
        }
        let k = v.len() / 2;
        *v.select_nth_unstable(k).1
    }

    /// Calls and summed methylation over the bins whose middle lies in one
    /// of `iv` (0-based, half-open), skipping bins `skip` marks.
    fn sum_in(&self, seq: usize, iv: &[(usize, usize)], skip: Option<&[bool]>) -> (u64, f64) {
        let (mut n, mut m) = (0u64, 0f64);
        let mut last = 0usize; // bins counted once even if intervals overlap
        let mut ivs: Vec<(usize, usize)> = iv.to_vec();
        ivs.sort_unstable();
        for (s, e) in ivs {
            // bins whose middle (i * BIN + BIN / 2) is in [s, e)
            let a = first_bin(s).max(last);
            let b = first_bin(e).min(self.nbins(seq));
            for i in a..b {
                if skip.is_some_and(|k| k.get(i).copied().unwrap_or(false)) {
                    continue;
                }
                n += self.calls[seq][i];
                m += self.modsum[seq][i];
            }
            last = last.max(b);
        }
        (n, m)
    }

    /// The methylation of a locus: inside = the bins of `inside` (a locus's
    /// arrays, or its whole span); flank = [`FLANK`] on each side of
    /// `span`, outside any satellite array (`arrays`). None when either has
    /// under [`MIN_LOCUS_CALLS`] calls.
    pub fn locus(&self, seq: usize, span: (usize, usize), inside: &[(usize, usize)], arrays: &[bool]) -> Option<LocusMeth> {
        let (ni, mi) = self.sum_in(seq, inside, None);
        if ni < MIN_LOCUS_CALLS {
            return None;
        }
        // the inside bins are not flank either
        let fl = [(span.0.saturating_sub(FLANK), span.0), (span.1, span.1 + FLANK)];
        let (nf, mf) = self.sum_in(seq, &fl, Some(arrays));
        if nf < MIN_LOCUS_CALLS {
            return None;
        }
        let (inside, flank) = (mi / ni as f64, mf / nf as f64);
        Some(LocusMeth { inside, flank, step: flank - inside, calls: ni })
    }

    /// The deepest dip whose window ([`dip_bins`](Self::dip_bins)) is centred
    /// in [start, end): window mean below the 1 Mb mean around it.
    pub fn dip(&self, seq: usize, start: usize, end: usize) -> Option<Dip> {
        let n = self.nbins(seq);
        let (a, b) = (start / BIN, end.div_ceil(BIN).min(n));
        let mut best: Option<Dip> = None;
        for i in a..b {
            let w = (i.saturating_sub(self.dip_bins / 2), i + self.dip_bins / 2);
            let g = (i.saturating_sub(BACKGROUND_BINS / 2), i + BACKGROUND_BINS / 2);
            let (nw, mw) = self.window(seq, w.0, w.1);
            let (ng, mg) = self.window(seq, g.0, g.1);
            if nw < MIN_WINDOW_CALLS || ng < MIN_WINDOW_CALLS {
                continue;
            }
            let depth = mg / ng as f64 - mw / nw as f64;
            if best.is_none_or(|d| depth > d.depth) {
                best = Some(Dip { start: w.0 * BIN, end: (w.1.min(n)) * BIN, depth });
            }
        }
        best
    }
}

/// The first bin whose middle (`i * BIN + BIN / 2`) is at or after `pos`.
fn first_bin(pos: usize) -> usize {
    pos.saturating_sub(BIN / 2).div_ceil(BIN)
}

/// Bins whose middle lies inside a satellite array, per sequence.
pub fn array_mask(arrays: &[mmsat::Array], seqs: &[SeqInfo]) -> Vec<Vec<bool>> {
    let mut m: Vec<Vec<bool>> = seqs.iter().map(|s| vec![false; s.len / BIN + 1]).collect();
    for a in arrays {
        let (lo, hi) = (first_bin(a.start), first_bin(a.end).min(m[a.seq].len()));
        for x in m[a.seq].iter_mut().take(hi).skip(lo) {
            *x = true;
        }
    }
    m
}

/// Whether a file is per-CpG text (BED-like) rather than aligned reads.
fn is_bed(path: &Path) -> bool {
    let n = path.file_name().map(|x| x.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
    let n = n.strip_suffix(".gz").unwrap_or(&n);
    [".bed", ".bedgraph", ".bg", ".bedmethyl"].iter().any(|s| n.ends_with(s))
}

/// Loads 5mC: aligned reads with MM/ML, or a BED-like table (by name:
/// `.bed`, `.bedgraph`, `.bg`, `.bedmethyl`, optionally `.gz`). `fasta`
/// is the assembly, the reference for CRAM.
pub fn load(path: &Path, fasta: &Path, seqs: &[SeqInfo], min_mapq: u8) -> Result<(MethBins, MethStats)> {
    let bed = is_bed(path);
    let (mut b, mut st) = if bed { load_bed(path, seqs)? } else { load_reads(path, fasta, seqs, min_mapq)? };
    if !bed {
        let total: usize = seqs.iter().map(|s| s.len).sum();
        st.depth = Some(st.aligned_bp as f64 / total.max(1) as f64);
    }
    b.dip_bins = if st.depth.is_none_or(|d| d >= DEEP) { DIP_BINS_DEEP } else { DIP_BINS };
    let d = st.depth.map_or_else(|| "depth not given (bedGraph)".to_string(), |d| format!("mean depth {d:.1}"));
    st.summary = format!("{}; {d}: core window {} kb", st.summary, b.dip_bins * BIN / 1000);
    b.finish();
    Ok((b, st))
}

/// One aligned read's 5mC calls (`C+m`, either strand of the CpG):
/// (0-based reference position, ML) appended to `out`. `reverse`: the
/// record is on the reverse strand (MM counts bases of the original read,
/// so G in SEQ from its 3' end). Calls in insertions and soft clips are
/// dropped. None for records MM/ML cannot be placed on: hard clips, a
/// malformed tag.
pub fn read_calls(reverse: bool, pos0: u64, cigar: &[u32], seq: &[u8], mm: &[u8], ml: &[u8], out: &mut Vec<(u64, u8)>) -> Option<()> {
    if cigar.iter().any(|&c| c & 15 == 5) {
        return None;
    }
    // positions in SEQ of the read's C (in sequencing orientation)
    let target = if reverse { b'G' } else { b'C' };
    let mut cpos: Vec<u32> = seq.iter().enumerate().filter(|x| x.1.to_ascii_uppercase() == target).map(|x| x.0 as u32).collect();
    if reverse {
        cpos.reverse();
    }
    let mut off = 0usize; // ML values used by earlier MM entries
    let mut qs: Vec<(u32, u8)> = Vec::new();
    for e in mm.split(|&c| c == b';').filter(|e| !e.is_empty()) {
        let mut it = e.split(|&c| c == b',');
        let head = it.next()?;
        if head.len() < 3 {
            return None;
        }
        let (base, strand) = (head[0], head[1]);
        let codes = head[2..].strip_suffix(b"?").or_else(|| head[2..].strip_suffix(b".")).unwrap_or(&head[2..]);
        // letters, or one ChEBI number
        let ncodes = if codes.iter().all(u8::is_ascii_digit) { 1 } else { codes.len() };
        let mpos = if codes.iter().all(u8::is_ascii_digit) { None } else { codes.iter().position(|&c| c == b'm') };
        let deltas: Vec<usize> = it.map(|d| std::str::from_utf8(d).ok()?.trim().parse().ok()).collect::<Option<_>>()?;
        if base == b'C' && strand == b'+' && let Some(j) = mpos {
            let mut o = 0usize;
            for (i, &d) in deltas.iter().enumerate() {
                o += d + usize::from(i > 0);
                let (Some(&q), Some(&v)) = (cpos.get(o), ml.get(off + i * ncodes + j)) else { break };
                qs.push((q, v));
            }
        }
        off += deltas.len() * ncodes;
    }
    if qs.is_empty() {
        return Some(());
    }
    qs.sort_unstable_by_key(|x| x.0);
    // walk the CIGAR once, placing the calls in SEQ order
    let (mut qi, mut r, mut k) = (0u32, pos0, 0usize);
    for &c in cigar {
        let (n, op) = (c >> 4, c & 15);
        match op {
            0 | 7 | 8 => {
                while k < qs.len() && qs[k].0 < qi + n {
                    if qs[k].0 >= qi {
                        out.push((r + u64::from(qs[k].0 - qi), qs[k].1));
                    }
                    k += 1;
                }
                qi += n;
                r += u64::from(n);
            }
            1 | 4 => {
                while k < qs.len() && qs[k].0 < qi + n {
                    k += 1;
                }
                qi += n;
            }
            2 | 3 => r += u64::from(n),
            _ => {}
        }
    }
    Some(())
}

/// ML values from a `B:C` tag in BAM binary form (subtype, count, values).
fn ml_values(v: &[u8]) -> Option<&[u8]> {
    if v.len() < 5 || v[0] != b'C' {
        return None;
    }
    let n = u32::from_le_bytes(v[1..5].try_into().ok()?) as usize;
    v.get(5..5 + n)
}

fn load_reads(path: &Path, fasta: &Path, seqs: &[SeqInfo], min_mapq: u8) -> Result<(MethBins, MethStats)> {
    use mmst::Source;
    let mut r = mmst::open(path).with_context(|| format!("opening {}", path.display()))?;
    let header = r.header().clone();
    let idx: HashMap<&str, usize> = seqs.iter().enumerate().map(|(i, s)| (s.name.as_str(), i)).collect();
    let ref_seq: Vec<Option<usize>> = header.refs.iter().map(|(n, _)| idx.get(n.as_str()).copied()).collect();
    if ref_seq.iter().all(Option::is_none) {
        bail!("no reference name in {} matches an assembly sequence", path.display());
    }
    let reference = if matches!(r, mmst::AnyReader::Cram(_)) {
        Some(mmst::Fasta::open(fasta).with_context(|| format!("opening {} as the CRAM reference", fasta.display()))?)
    } else {
        None
    };
    let ctx = mmst::Context { header: Some(&header), reference: reference.as_ref().map(|f| f as &dyn mmst::Reference), ..Default::default() };
    let want = mmst::Want { mapq: true, cigar: true, seq: true, tags: vec![*b"MM", *b"ML", *b"Mm", *b"Ml"], ..Default::default() };
    let bins = Mutex::new(MethBins::new(seqs));
    let stats = Mutex::new(MethStats::default());
    let progress = mmio::log::progress("5mC", None, mmio::log::Unit::Count("reads"));
    mmst::par::for_each_container_unordered_with(
        &mut r,
        &want,
        &ctx,
        |_, recs| {
            // calls merged per bin as they come (sorted input: runs of one bin)
            let mut out: Vec<(usize, usize, u64, f64)> = Vec::new();
            let mut st = MethStats::default();
            let mut buf: Vec<(u64, u8)> = Vec::new();
            for rec in recs {
                st.records += 1;
                if !rec.is_mapped() || !rec.is_primary() {
                    continue;
                }
                let Some(Some(s)) = usize::try_from(rec.ref_id).ok().and_then(|i| ref_seq.get(i)) else { continue };
                if rec.mapq < min_mapq {
                    st.low_mapq += 1;
                    continue;
                }
                st.used += 1;
                let mm = rec.tag_str(b"MM").or_else(|| rec.tag_str(b"Mm"));
                let ml = rec.tag(b"ML").or_else(|| rec.tag(b"Ml")).and_then(ml_values);
                let (Some(mm), Some(ml)) = (mm, ml) else { continue };
                buf.clear();
                if read_calls(rec.is_reverse(), (rec.pos - 1).max(0) as u64, &rec.cigar, &rec.seq, mm, ml, &mut buf).is_none() {
                    st.unplaced += 1;
                    continue;
                }
                if !buf.is_empty() {
                    st.with_calls += 1;
                    // reference bases covered (M, D, N, =, X)
                    st.aligned_bp += rec.cigar.iter().filter(|&&c| matches!(c & 0xf, 0 | 2 | 3 | 7 | 8)).map(|&c| u64::from(c >> 4)).sum::<u64>();
                }
                st.calls += buf.len() as u64;
                for &(p, v) in &buf {
                    let (b, pr) = (p as usize / BIN, (f64::from(v) + 0.5) / 256.0);
                    match out.last_mut() {
                        Some(x) if x.0 == *s && x.1 == b => {
                            x.2 += 1;
                            x.3 += pr;
                        }
                        _ => out.push((*s, b, 1, pr)),
                    }
                }
            }
            Ok((out, st))
        },
        |(out, st)| {
            progress.add(st.records);
            let mut b = bins.lock().unwrap_or_else(|e| e.into_inner());
            for (s, bin, n, m) in out {
                b.add(s, bin * BIN, n, m);
            }
            let mut t = stats.lock().unwrap_or_else(|e| e.into_inner());
            t.records += st.records;
            t.used += st.used;
            t.aligned_bp += st.aligned_bp;
            t.with_calls += st.with_calls;
            t.calls += st.calls;
            t.low_mapq += st.low_mapq;
            t.unplaced += st.unplaced;
            true
        },
    )
    .map_err(|e| anyhow::anyhow!("reading {}: {e}", path.display()))?;
    progress.finish();
    let mut st = stats.into_inner().unwrap_or_else(|e| e.into_inner());
    st.summary = format!(
        "{} records; {} primary on the assembly at MAPQ >= {min_mapq} ({} below), {} with 5mC calls, {} calls{}",
        st.records,
        st.used,
        st.low_mapq,
        st.with_calls,
        st.calls,
        if st.unplaced > 0 { format!(", {} not placed (hard clips or malformed MM/ML)", st.unplaced) } else { String::new() }
    );
    Ok((bins.into_inner().unwrap_or_else(|e| e.into_inner()), st))
}

/// One line of per-CpG methylation: (calls, summed methylation), or None
/// for lines to skip (another modification, a haplotype track). Formats:
/// modkit bedMethyl (code `m`; columns 10-18 tab- or space-separated),
/// pb-CpG-tools (9 columns; the `Total` track), bedGraph (4 columns: the
/// value as written, fraction or percent; [`load_bed`] scales the whole file,
/// since a percent file can hold values of 1 or less).
pub fn bed_line(f: &[&str]) -> Result<Option<(u64, f64)>> {
    let num = |s: &str| -> Result<f64> { s.trim().parse::<f64>().with_context(|| format!("not a number: {s}")) };
    match f.len() {
        4 => Ok(Some((1, num(f[3])?))),
        9 => {
            if f[4] != "Total" {
                return Ok(None);
            }
            Ok(Some((num(f[5])? as u64, num(f[6])?)))
        }
        n if n >= 10 => {
            if f[3] != "m" {
                return Ok(None);
            }
            // columns 10-18, tab- or space-separated
            let rest: Vec<&str> = f[9..].iter().flat_map(|x| x.split_ascii_whitespace()).collect();
            if rest.len() < 3 {
                bail!("bedMethyl line has too few columns");
            }
            Ok(Some((num(rest[0])? as u64, num(rest[2])?)))
        }
        n => bail!("{n} columns: expected bedMethyl (18), pb-CpG-tools (9) or bedGraph (4)"),
    }
}

fn load_bed(path: &Path, seqs: &[SeqInfo]) -> Result<(MethBins, MethStats)> {
    let file = std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let gz = path.extension().is_some_and(|e| e == "gz");
    let rd: Box<dyn BufRead> = if gz {
        Box::new(std::io::BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(file)))
    } else {
        Box::new(std::io::BufReader::with_capacity(1 << 20, file))
    };
    let idx: HashMap<&str, usize> = seqs.iter().enumerate().map(|(i, s)| (s.name.as_str(), i)).collect();
    let mut b = MethBins::new(seqs);
    let mut st = MethStats::default();
    // bedGraph values: percent if any exceeds 1, else fractions
    let mut bg_max: Option<f64> = None;
    for (ln, line) in rd.lines().enumerate() {
        let line = line.with_context(|| format!("reading {}", path.display()))?;
        if line.is_empty() || line.starts_with('#') || line.starts_with("track") || line.starts_with("browser") {
            continue;
        }
        st.records += 1;
        let f: Vec<&str> = line.split('\t').collect();
        let Some(&s) = idx.get(f[0]) else {
            st.skipped_lines += 1;
            continue;
        };
        let pos: usize = f.get(1).and_then(|x| x.parse().ok()).with_context(|| format!("{} line {}: no start", path.display(), ln + 1))?;
        match bed_line(&f).with_context(|| format!("{} line {}", path.display(), ln + 1))? {
            Some((n, m)) if n > 0 => {
                if f.len() == 4 {
                    bg_max = Some(bg_max.map_or(m, |x: f64| x.max(m)));
                }
                b.add(s, pos, n, m);
                st.used += 1;
                st.calls += n;
            }
            _ => st.skipped_lines += 1,
        }
    }
    if bg_max.is_none() && st.used > 0 {
        // bedMethyl / pb-CpG-tools: calls are reads per site
        st.depth = Some(st.calls as f64 / st.used as f64);
    }
    let scale = match bg_max {
        Some(x) if x > 1.0 => {
            b.scale(0.01);
            "; bedGraph values read as percent"
        }
        Some(_) => "; bedGraph values read as fractions",
        None => "",
    };
    st.summary = format!("{} lines; {} CpG sites used, {} calls; {} lines skipped (other sequences, modifications or tracks){scale}", st.records, st.used, st.calls, st.skipped_lines);
    Ok((b, st))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cig(ops: &[(u32, u32)]) -> Vec<u32> {
        ops.iter().map(|&(n, op)| (n << 4) | op).collect()
    }

    #[test]
    fn forward_calls_placed_through_cigar() {
        // read ACGTCCGA: C at 1, 4, 5; MM C+m?,0,1 -> the 1st and 3rd C (1, 5)
        let seq = b"ACGTCCGA";
        let mut out = Vec::new();
        // 2M 1I 5M: read 0-1 at ref 100-101, read 2 inserted, read 3-7 at 102-106
        read_calls(false, 100, &cig(&[(2, 0), (1, 1), (5, 0)]), seq, b"C+m?,0,1;", &[10, 200], &mut out).unwrap();
        assert_eq!(out, vec![(101, 10), (104, 200)]);
    }

    #[test]
    fn reverse_calls_count_g_from_the_end() {
        // SEQ AGGTCG (reverse strand): original read = revcomp = CGACCT, its
        // C at original 0, 3, 4 = SEQ 5, 2, 1 (G in SEQ from the 3' end)
        let seq = b"AGGTCG";
        let mut out = Vec::new();
        read_calls(true, 0, &cig(&[(6, 0)]), seq, b"C+m,0,0,0", &[1, 2, 3], &mut out).unwrap();
        out.sort_unstable();
        assert_eq!(out, vec![(1, 3), (2, 2), (5, 1)]);
    }

    #[test]
    fn other_mods_and_multi_code_entries() {
        // A+a first (2 positions), then C+hm: ML interleaved h,m per position
        let seq = b"CACAC";
        let mut out = Vec::new();
        read_calls(false, 0, &cig(&[(5, 0)]), seq, b"A+a,0,1;C+hm?,1,0;", &[9, 9, 50, 51, 60, 61], &mut out).unwrap();
        // C at 0, 2, 4: skip 1 -> 2, then 4; m values are the 2nd of each pair
        assert_eq!(out, vec![(2, 51), (4, 61)]);
    }

    #[test]
    fn soft_clip_and_deletion() {
        let seq = b"CCGACG";
        let mut out = Vec::new();
        // 2S 2M 3D 2M: read 2-3 at 10-11, read 4-5 at 15-16; C at 0, 1, 4
        read_calls(false, 10, &cig(&[(2, 4), (2, 0), (3, 2), (2, 0)]), seq, b"C+m,0,0,0", &[1, 2, 3], &mut out).unwrap();
        assert_eq!(out, vec![(15, 3)]);
        assert!(read_calls(false, 0, &cig(&[(2, 5), (4, 0)]), b"CGCG", b"C+m,0", &[1], &mut out).is_none());
    }

    #[test]
    fn bed_formats() {
        let modkit: Vec<&str> = "chr1\t10\t11\tm\t20\t+\t10\t11\t255,0,0\t20\t75.00\t15\t5\t0\t0\t1\t0\t0".split('\t').collect();
        assert_eq!(bed_line(&modkit).unwrap(), Some((20, 15.0)));
        let spaced: Vec<&str> = "chr1\t10\t11\tm\t20\t+\t10\t11\t255,0,0\t20 75.00 15 5 0 0 1 0 0".split('\t').collect();
        assert_eq!(bed_line(&spaced).unwrap(), Some((20, 15.0)));
        let h: Vec<&str> = "chr1\t10\t11\th\t20\t+\t10\t11\t255,0,0\t20\t5.00\t1\t19\t0\t0\t1\t0\t0".split('\t').collect();
        assert_eq!(bed_line(&h).unwrap(), None);
        let pb: Vec<&str> = "chr1\t10\t11\t80.0\tTotal\t12\t9.6\t2.4\t80".split('\t').collect();
        assert_eq!(bed_line(&pb).unwrap(), Some((12, 9.6)));
        let pbh: Vec<&str> = "chr1\t10\t11\t80.0\thap1\t12\t9.6\t2.4\t80".split('\t').collect();
        assert_eq!(bed_line(&pbh).unwrap(), None);
        assert_eq!(bed_line(&["chr1", "10", "11", "75"]).unwrap(), Some((1, 75.0)));
        assert_eq!(bed_line(&["chr1", "10", "11", "0.25"]).unwrap(), Some((1, 0.25)));
        assert!(bed_line(&["chr1", "10", "11", "x", "y"]).is_err());
    }

    #[test]
    fn bedgraph_scale_per_file() {
        // a percent bedGraph with a site at 1% must not read as 100%
        let seqs = vec![SeqInfo { name: "c".into(), len: 20_000 }];
        let dir = std::env::temp_dir().join(format!("cdet_bg_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let pct = dir.join("p.bedgraph");
        std::fs::write(&pct, "c\t100\t101\t50\nc\t6000\t6001\t1\n").unwrap();
        let (b, st) = load(&pct, Path::new("-"), &seqs, 0).unwrap();
        let v: Vec<(u64, f64)> = b.bins(0).take(2).collect();
        assert_eq!(v.len(), 2);
        assert!((v[0].1 - 0.5).abs() < 1e-12 && (v[1].1 - 0.01).abs() < 1e-12, "{v:?}");
        assert!(st.summary.contains("read as percent"));
        // a bedGraph gives no depth: taken as deep
        assert_eq!((st.depth, b.dip_bins), (None, DIP_BINS_DEEP));
        let frac = dir.join("f.bg");
        std::fs::write(&frac, "c\t100\t101\t0.5\nc\t6000\t6001\t1\n").unwrap();
        let (b, _) = load(&frac, Path::new("-"), &seqs, 0).unwrap();
        let v: Vec<(u64, f64)> = b.bins(0).take(2).collect();
        assert!((v[0].1 - 0.5).abs() < 1e-12 && (v[1].1 - 1.0).abs() < 1e-12, "{v:?}");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn bed_file_plain_and_gzip() {
        use std::io::Write;
        let seqs = vec![SeqInfo { name: "c".into(), len: 20_000 }];
        let text = "#chrom\tbegin\tend\tmod_score\ttype\tcov\test_mod_count\test_unmod_count\tdiscretized_mod_score\n\
                    c\t100\t101\t80.0\tTotal\t10\t8.0\t2.0\t80\n\
                    c\t6000\t6001\t20.0\tTotal\t10\t2.0\t8.0\t20\n\
                    other\t5\t6\t50.0\tTotal\t4\t2.0\t2.0\t50\n";
        let dir = std::env::temp_dir().join(format!("cdet_meth_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let plain = dir.join("x.bed");
        std::fs::write(&plain, text).unwrap();
        let gz = dir.join("x.bed.gz");
        let mut e = flate2::write::GzEncoder::new(std::fs::File::create(&gz).unwrap(), flate2::Compression::default());
        e.write_all(text.as_bytes()).unwrap();
        e.finish().unwrap();
        for p in [&plain, &gz] {
            let (b, st) = load(p, Path::new("-"), &seqs, 0).unwrap();
            let v: Vec<(u64, f64)> = b.bins(0).take(2).collect();
            assert_eq!(v, vec![(10, 8.0), (10, 2.0)]);
            assert_eq!((st.used, st.skipped_lines), (2, 1));
            // 10 reads per site: deep enough for the small core window
            assert_eq!((st.depth, b.dip_bins), (Some(10.0), DIP_BINS_DEEP));
        }
        // 2 reads per site: the 50 kb window
        let low = dir.join("low.bed");
        std::fs::write(&low, "c\t100\t101\t50.0\tTotal\t2\t1.0\t1.0\t50\nc\t200\t201\t50.0\tTotal\t2\t1.0\t1.0\t50\n").unwrap();
        let (b, st) = load(&low, Path::new("-"), &seqs, 0).unwrap();
        assert_eq!((st.depth, b.dip_bins), (Some(2.0), DIP_BINS));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn locus_step_and_dip() {
        let seqs = vec![SeqInfo { name: "c".into(), len: 10_000_000 }];
        let mut b = MethBins::new(&seqs);
        for i in 0..2000 {
            // 0.8 everywhere, 0.3 in 5.0-5.2 Mb (an array) and 0.2 in 7.0-7.05 Mb
            let p = i * BIN;
            let v = if (5_000_000..5_200_000).contains(&p) {
                0.3
            } else if (7_000_000..7_050_000).contains(&p) {
                0.2
            } else {
                0.8
            };
            b.add(0, p, 40, 40.0 * v);
        }
        b.finish();
        let mut mask = vec![false; 2001];
        for x in mask.iter_mut().take(1040).skip(1000) {
            *x = true;
        }
        let l = b.locus(0, (5_000_000, 5_200_000), &[(5_000_000, 5_200_000)], &mask).unwrap();
        assert!((l.inside - 0.3).abs() < 1e-9 && (l.flank - 0.8).abs() < 1e-9 && (l.step - 0.5).abs() < 1e-9, "{l:?}");
        let d = b.dip(0, 6_000_000, 8_000_000).unwrap();
        assert!(d.start <= 7_000_000 && d.end >= 7_050_000 && d.depth > 0.5, "{d:?}");
        // too few calls
        assert!(b.locus(0, (5_000_000, 5_004_000), &[(5_000_000, 5_004_000)], &mask).is_none());
        let (n, m) = b.genome(&[true]);
        assert_eq!(n, 80_000);
        assert!(m > 0.7 && m < 0.8);
    }
}
