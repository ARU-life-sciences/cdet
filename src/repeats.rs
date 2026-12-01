//! Interspersed repeats concentrated in one locus per chromosome
//! (experimental): the sequence signal of transposon-based centromeres.
//!
//! A fraction of all canonical k-mers is kept genome-wide (those whose hash
//! falls below a threshold, so every copy of a kept k-mer is kept). For
//! each k-mer with enough copies, the copies on each chromosome are
//! scanned for the window (a fixed share of the chromosome) holding most
//! of them. Tandem k-mers (copies mostly within 1 kb of another copy, as in
//! satellite arrays) are set aside. A k-mer of a centromeric transposon
//! family has most of its copies in one window on most chromosomes; a
//! dispersed transposon spreads its copies along them. Each chromosome's
//! call is where the windows of the concentrated k-mers pile up.

use rayon::prelude::*;

/// One kept k-mer occurrence.
#[derive(Clone, Copy)]
pub struct Hit {
    pub hash: u64,
    pub seq: u32,
    pub pos: u32,
}

fn mix(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51_afd7_ed55_8ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    x ^ (x >> 33)
}

/// Kept canonical k-mers of one sequence (codes A=0 C=1 G=2 T=3, else N).
pub fn sample(seq: u32, codes: &[u8], k: usize, threshold: u64) -> Vec<Hit> {
    let mask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let shift = 2 * (k as u64 - 1);
    let (mut f, mut r, mut valid) = (0u64, 0u64, 0usize);
    let mut out = Vec::new();
    for (i, &c) in codes.iter().enumerate() {
        if c > 3 {
            valid = 0;
            continue;
        }
        f = ((f << 2) | c as u64) & mask;
        r = (r >> 2) | ((3 - c as u64) << shift);
        valid += 1;
        if valid >= k {
            let h = mix(f.min(r));
            if h < threshold {
                out.push(Hit { hash: h, seq, pos: (i + 1 - k) as u32 });
            }
        }
    }
    out
}

/// What one k-mer does across chromosomes.
pub struct KmerStat {
    pub hash: u64,
    pub copies: usize,
    /// chromosomes with at least `MIN_PER_CHROM` copies
    pub present: usize,
    /// of those, chromosomes with most copies in one window
    pub carrying: usize,
    /// share of copies (on chromosomes where present) in each one's best window
    pub concentration: f64,
    /// the same expected for copies spread evenly
    pub expected: f64,
    /// share of copies within 1 kb of another copy
    pub tandem: f64,
    /// per carrying chromosome: (sequence, window start, window end)
    pub windows: Vec<(u32, u32, u32)>,
    /// copies inside those windows: (sequence, position)
    pub copies_in: Vec<(u32, u32)>,
    /// every chromosome with at least `MIN_PER_CHROM` copies
    pub per: Vec<PerChrom>,
}

/// A k-mer on one chromosome.
#[derive(Clone, Copy, Debug)]
pub struct PerChrom {
    pub seq: u32,
    /// copies on the chromosome
    pub n: u32,
    /// copies in its densest window
    pub best: u32,
    /// that window's start, and its width
    pub at: u32,
    pub w: u32,
    /// window width / chromosome length: the share expected in it by chance
    pub expected: f32,
}

pub const MIN_COPIES: usize = 10;
pub const MIN_PER_CHROM: usize = 3;
const TANDEM_GAP: u32 = 1_000;

/// Window size on a chromosome of `len` bp: `share` of it, at least `min`.
pub fn window(len: usize, share: f64, min: usize) -> u32 {
    ((len as f64 * share) as usize).max(min).min(len.max(1)) as u32
}

/// Per-k-mer statistics for k-mers with at least `MIN_COPIES` copies.
pub fn kmer_stats(mut hits: Vec<Hit>, lens: &[usize], is_chrom: &[bool], share: f64, min_win: usize) -> Vec<KmerStat> {
    hits.par_sort_unstable_by_key(|h| (h.hash, h.seq, h.pos));
    // group boundaries
    let mut starts = vec![0usize];
    for i in 1..hits.len() {
        if hits[i].hash != hits[i - 1].hash {
            starts.push(i);
        }
    }
    starts.push(hits.len());
    let groups: Vec<(usize, usize)> = starts.windows(2).map(|w| (w[0], w[1])).filter(|(a, b)| b - a >= MIN_COPIES).collect();
    groups
        .par_iter()
        .filter_map(|&(a, b)| {
            let g = &hits[a..b];
            let mut close = 0usize;
            for i in 0..g.len() {
                let near_prev = i > 0 && g[i - 1].seq == g[i].seq && g[i].pos - g[i - 1].pos <= TANDEM_GAP;
                let near_next = i + 1 < g.len() && g[i + 1].seq == g[i].seq && g[i + 1].pos - g[i].pos <= TANDEM_GAP;
                close += usize::from(near_prev || near_next);
            }
            let mut st = KmerStat {
                hash: g[0].hash,
                copies: g.len(),
                present: 0,
                carrying: 0,
                concentration: 0.0,
                expected: 0.0,
                tandem: close as f64 / g.len() as f64,
                windows: Vec::new(),
                copies_in: Vec::new(),
                per: Vec::new(),
            };
            let (mut in_best, mut total, mut exp) = (0usize, 0usize, 0.0f64);
            let mut i = 0;
            while i < g.len() {
                let s = g[i].seq;
                let mut j = i;
                while j < g.len() && g[j].seq == s {
                    j += 1;
                }
                let run = &g[i..j];
                i = j;
                if !is_chrom[s as usize] || run.len() < MIN_PER_CHROM {
                    continue;
                }
                let len = lens[s as usize];
                let w = window(len, share, min_win);
                // densest window: two pointers over sorted positions
                let (mut best, mut at, mut lo) = (0usize, 0u32, 0usize);
                for hi in 0..run.len() {
                    while run[hi].pos - run[lo].pos >= w {
                        lo += 1;
                    }
                    if hi - lo + 1 > best {
                        best = hi - lo + 1;
                        at = run[lo].pos;
                    }
                }
                st.present += 1;
                st.per.push(PerChrom {
                    seq: s,
                    n: run.len() as u32,
                    best: best as u32,
                    at,
                    w,
                    expected: (w as f64 / len as f64).min(1.0) as f32,
                });
                in_best += best;
                total += run.len();
                exp += run.len() as f64 * (w as f64 / len as f64).min(1.0);
                if best * 2 >= run.len() {
                    st.carrying += 1;
                    let end = (at + w).min(len as u32);
                    st.windows.push((s, at, end));
                    st.copies_in.extend(run.iter().filter(|h| h.pos >= at && h.pos < end).map(|h| (s, h.pos)));
                }
            }
            if total == 0 {
                return None;
            }
            st.concentration = in_best as f64 / total as f64;
            st.expected = exp / total as f64;
            Some(st)
        })
        .collect()
}

/// A chromosome's pile-up of concentrated k-mers.
pub struct Peak {
    pub start: usize,
    pub end: usize,
    /// smoothed weight at the summit
    pub weight: f64,
    /// the same at the best place outside the peak, for a confidence ratio
    pub second: f64,
    /// concentrated k-mers with a copy in the peak
    pub kmers: usize,
}

/// Bins each chromosome and adds, for every selected k-mer, its copies
/// inside its densest windows (weighted by its excess concentration over
/// an even spread, and divided among its copies on that chromosome). The
/// profile is smoothed over `smooth` bins (or `smooth_share` of the
/// chromosome); a peak is the run of bins around a summit keeping at least
/// half its weight. Up to `max_peaks` per chromosome, strongest first, each
/// at least half the strongest and clear of the others.
pub fn peaks(stats: &[&KmerStat], lens: &[usize], is_chrom: &[bool], bin: usize, smooth: usize, smooth_share: f64, max_peaks: usize) -> Vec<Vec<Peak>> {
    let mut prof: Vec<Vec<f64>> = lens.iter().zip(is_chrom).map(|(&l, &c)| if c { vec![0.0; l / bin + 1] } else { Vec::new() }).collect();
    for st in stats {
        let w = (st.concentration - st.expected).max(0.0);
        let mut i = 0;
        let c = &st.copies_in;
        while i < c.len() {
            let s = c[i].0;
            let mut j = i;
            while j < c.len() && c[j].0 == s {
                j += 1;
            }
            let each = w / (j - i) as f64;
            for &(_, pos) in &c[i..j] {
                prof[s as usize][pos as usize / bin] += each;
            }
            i = j;
        }
    }
    prof.iter()
        .enumerate()
        .map(|(s, p)| {
            if p.is_empty() {
                return Vec::new();
            }
            // moving sum over `smooth` bins, or `smooth_share` of the
            // chromosome if wider: a centromeric family spreads over
            // megabases, a subtelomeric cluster packs into a few bins
            let h = smooth.max((smooth_share * lens[s] as f64 / bin as f64) as usize) / 2;
            let sm: Vec<f64> = (0..p.len()).map(|x| p[x.saturating_sub(h)..(x + h + 1).min(p.len())].iter().sum()).collect();
            let margin = 2 * h + 1;
            let mut masked = vec![false; sm.len()];
            let mut out: Vec<Peak> = Vec::new();
            while out.len() < max_peaks {
                let Some((top, &wt)) = sm.iter().enumerate().filter(|(x, _)| !masked[*x]).max_by(|a, b| a.1.total_cmp(b.1)) else { break };
                if wt <= 0.0 || out.first().is_some_and(|f| wt < 0.5 * f.weight) {
                    break;
                }
                let (mut a, mut b) = (top, top);
                while a > 0 && !masked[a - 1] && sm[a - 1] >= 0.5 * wt {
                    a -= 1;
                }
                while b + 1 < sm.len() && !masked[b + 1] && sm[b + 1] >= 0.5 * wt {
                    b += 1;
                }
                let second = sm
                    .iter()
                    .enumerate()
                    .filter(|(x, _)| *x + margin < a || *x > b + margin)
                    .map(|(_, &v)| v)
                    .fold(0.0, f64::max);
                let (lo, hi) = (a * bin, ((b + 1) * bin).min(lens[s]));
                let kmers = stats.iter().filter(|st| st.copies_in.iter().any(|&(q, x)| q as usize == s && (x as usize) >= lo && (x as usize) < hi)).count();
                for m in masked.iter_mut().take((b + margin + 1).min(sm.len())).skip(a.saturating_sub(margin)) {
                    *m = true;
                }
                out.push(Peak { start: lo, end: hi, weight: wt, second, kmers });
            }
            out
        })
        .collect()
}

/// Result of [`held_out`].
#[derive(Clone, Copy, Debug, Default)]
pub struct HeldOut {
    /// mean excess concentration (share in the densest window minus the
    /// share expected) on held-out chromosomes, of k-mers chosen on the
    /// others, and of other k-mers as common on those chromosomes
    pub chosen: f64,
    pub other: f64,
    /// on held-out chromosomes, the share of chosen k-mers whose densest
    /// window lies at the place most of them pick (within one window), and
    /// the same for the other k-mers
    pub agree: f64,
    pub agree_other: f64,
    /// agreement among copies concentrated on the held-out chromosome only
    pub agree_carried: f64,
    pub agree_carried_other: f64,
    /// share of held-out chromosomes whose agreed place is at a chromosome
    /// end (within 2% of it): subtelomeric repeats, not centromeres
    pub at_ends: f64,
    /// k-mers chosen per split (mean), and splits run
    pub n_chosen: f64,
    pub splits: usize,
}

/// Out-of-sample test for a centromeric repeat family. Chromosomes are
/// split at random into halves A and B (`splits` times). K-mers are chosen
/// as on the whole genome but from A alone: interspersed, with most copies
/// in one window on at least half of A's chromosomes, and concentrated
/// beyond an even spread by `min_excess`. On B, which played no part in
/// choosing them, a centromeric family is still concentrated, and its
/// k-mers agree on one place per chromosome; k-mers concentrated on A by
/// chance, or by chromosome-specific clusters, are not. The same is
/// measured for other k-mers present on half of A, as a baseline.
pub fn held_out(stats: &[KmerStat], is_chrom: &[bool], min_excess: f64, splits: usize) -> HeldOut {
    let chroms: Vec<u32> = (0..is_chrom.len()).filter(|&i| is_chrom[i]).map(|i| i as u32).collect();
    let nc = chroms.len();
    if nc < 4 {
        return HeldOut::default();
    }
    let usable: Vec<&KmerStat> = stats.iter().filter(|s| s.tandem < 0.5 && s.per.len() >= 2).collect();
    let mut rng = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = || {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        rng
    };
    let mut in_a = vec![false; is_chrom.len()];
    let (mut chosen, mut other, mut agree, mut agree_o, mut n_ch) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let (mut agree_c, mut agree_co, mut at_ends) = (0.0, 0.0, 0.0);
    let mut done = 0;
    for _ in 0..splits {
        let mut order = chroms.clone();
        for i in (1..order.len()).rev() {
            order.swap(i, (next() % (i as u64 + 1)) as usize);
        }
        in_a.iter_mut().for_each(|x| *x = false);
        let half = nc / 2;
        for &c in &order[..half] {
            in_a[c as usize] = true;
        }
        let (na, nb) = (half, nc - half);
        // choose on A
        let mut pick: Vec<(&KmerStat, bool)> = Vec::new();
        for st in &usable {
            let (mut pres, mut carry, mut inb, mut tot, mut exp) = (0usize, 0usize, 0f64, 0f64, 0f64);
            for p in st.per.iter().filter(|p| in_a[p.seq as usize]) {
                pres += 1;
                carry += usize::from(p.best * 2 >= p.n);
                inb += p.best as f64;
                tot += p.n as f64;
                exp += p.n as f64 * p.expected as f64;
            }
            if tot == 0.0 || pres * 2 < na {
                continue;
            }
            let is_chosen = carry * 2 >= na && carry >= 2 && (inb - exp) / tot >= min_excess;
            pick.push((st, is_chosen));
        }
        let n_chosen = pick.iter().filter(|x| x.1).count();
        if n_chosen == 0 {
            done += 1;
            continue;
        }
        // score on B
        // (excess concentration, agreement, agreement among carried copies,
        // share of agreed places at ends)
        let score = |want: bool| -> (f64, f64, f64, f64) {
            let (mut ex, mut n) = (0f64, 0f64);
            // per chromosome: (window centre, window, length, carried)
            let mut centres: Vec<Vec<(u32, u32, u32, bool)>> = vec![Vec::new(); is_chrom.len()];
            for (st, c) in &pick {
                if *c != want {
                    continue;
                }
                for p in st.per.iter().filter(|p| !in_a[p.seq as usize]) {
                    ex += p.best as f64 / p.n as f64 - p.expected as f64;
                    n += 1.0;
                    let len = (p.w as f64 / p.expected.max(1e-9) as f64) as u32;
                    centres[p.seq as usize].push((p.at + p.w / 2, p.w, len, p.best * 2 >= p.n));
                }
            }
            // agreement: share within one window of the most popular window
            let agreement = |cs: &[(u32, u32, u32, bool)]| -> Option<(f64, bool)> {
                if cs.len() < 5 {
                    return None;
                }
                let w = cs[0].1.max(1);
                let mut bins: std::collections::HashMap<u32, u32> = std::collections::HashMap::new();
                for c in cs {
                    *bins.entry(c.0 / w).or_default() += 1;
                }
                let (&mode, _) = bins.iter().max_by_key(|x| (*x.1, std::cmp::Reverse(*x.0))).expect("non-empty");
                let near = cs.iter().filter(|c| (c.0 / w).abs_diff(mode) <= 1).count();
                let len = cs[0].2.max(1) as f64;
                let centre = (mode as f64 + 0.5) * w as f64;
                let end = centre.min(len - centre) <= 0.02 * len + w as f64;
                Some((near as f64 / cs.len() as f64, end))
            };
            let (mut ag, mut na_, mut agc, mut nac, mut ends) = (0f64, 0f64, 0f64, 0f64, 0f64);
            for cs in &centres {
                if let Some((a, _)) = agreement(cs) {
                    ag += a;
                    na_ += 1.0;
                }
                let carried: Vec<(u32, u32, u32, bool)> = cs.iter().copied().filter(|c| c.3).collect();
                if let Some((a, e)) = agreement(&carried) {
                    agc += a;
                    nac += 1.0;
                    ends += f64::from(u8::from(e));
                }
            }
            let _ = nb;
            let d = |x: f64, y: f64| if y > 0.0 { x / y } else { 0.0 };
            (d(ex, n), d(ag, na_), d(agc, nac), d(ends, nac))
        };
        let (c1, a1, ac1, e1) = score(true);
        let (c0, a0, ac0, _) = score(false);
        chosen += c1;
        agree += a1;
        other += c0;
        agree_o += a0;
        agree_c += ac1;
        agree_co += ac0;
        at_ends += e1;
        n_ch += n_chosen as f64;
        done += 1;
    }
    let k = done.max(1) as f64;
    HeldOut {
        chosen: chosen / k,
        other: other / k,
        agree: agree / k,
        agree_other: agree_o / k,
        agree_carried: agree_c / k,
        agree_carried_other: agree_co / k,
        at_ends: at_ends / k,
        n_chosen: n_ch / k,
        splits: done,
    }
}

/// Settings for [`analyse`].
#[derive(Clone, Debug)]
pub struct RepeatOptions {
    pub k: usize,
    /// keep one k-mer in `scale` (by hash)
    pub scale: u64,
    pub window_share: f64,
    pub min_window: usize,
    pub bin: usize,
    pub smooth: usize,
    pub smooth_share: f64,
    pub min_excess: f64,
    pub max_peaks: usize,
}

impl Default for RepeatOptions {
    fn default() -> Self {
        Self { k: 21, scale: 32, window_share: 0.02, min_window: 20_000, bin: 50_000, smooth: 5, smooth_share: 0.01, min_excess: 0.3, max_peaks: 3 }
    }
}

impl RepeatOptions {
    pub fn threshold(&self) -> u64 {
        u64::MAX / self.scale.max(1)
    }
}

/// Everything [`analyse`] found.
pub struct RepeatResult {
    /// k-mers with at least `MIN_COPIES` copies, of them interspersed, and
    /// of those concentrated on at least half the chromosomes
    pub kmers: usize,
    pub interspersed: usize,
    pub selected: usize,
    pub held: HeldOut,
    /// candidate loci per sequence (empty for non-chromosomes), best first
    pub peaks: Vec<Vec<Peak>>,
}

/// K-mer statistics, the out-of-sample test and candidate loci.
pub fn analyse(hits: Vec<Hit>, lens: &[usize], is_chrom: &[bool], o: &RepeatOptions) -> RepeatResult {
    let nchrom = is_chrom.iter().filter(|&&c| c).count();
    let stats = kmer_stats(hits, lens, is_chrom, o.window_share, o.min_window);
    let interspersed = stats.iter().filter(|s| s.tandem < 0.5).count();
    let selected: Vec<&KmerStat> = stats
        .iter()
        .filter(|s| s.tandem < 0.5 && s.carrying * 2 >= nchrom && s.concentration - s.expected >= o.min_excess)
        .collect();
    let held = held_out(&stats, is_chrom, o.min_excess, 20);
    let peaks = peaks(&selected, lens, is_chrom, o.bin, o.smooth, o.smooth_share, o.max_peaks);
    RepeatResult { kmers: stats.len(), interspersed, selected: selected.len(), held, peaks }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn seq(&mut self, n: usize) -> Vec<u8> {
            (0..n).map(|_| (self.next() % 4) as u8).collect()
        }
    }

    /// Eight 500 kb chromosomes; `centred`: a 500 bp element 12 times
    /// (1.25 kb apart) around 250 kb on each; always another element 12
    /// times at random places on each.
    fn genome(centred: bool) -> (Vec<Vec<u8>>, Vec<usize>) {
        let mut r = Rng(0x1234_5678);
        let cen = r.seq(500);
        let disp = r.seq(500);
        let mut chroms = Vec::new();
        for _ in 0..8 {
            let mut c = r.seq(500_000);
            if centred {
                for i in 0..12 {
                    let at = 242_000 + i * 1_250;
                    c[at..at + 500].copy_from_slice(&cen);
                }
            }
            for _ in 0..12 {
                let at = (r.next() % 499_000) as usize;
                c[at..at + 500].copy_from_slice(&disp);
            }
            chroms.push(c);
        }
        let lens = chroms.iter().map(|c| c.len()).collect();
        (chroms, lens)
    }

    fn run(centred: bool) -> RepeatResult {
        let (chroms, lens) = genome(centred);
        let o = RepeatOptions { scale: 4, ..Default::default() };
        let hits: Vec<Hit> = chroms.iter().enumerate().flat_map(|(i, c)| sample(i as u32, c, o.k, o.threshold())).collect();
        analyse(hits, &lens, &vec![true; lens.len()], &o)
    }

    #[test]
    fn centred_family_found() {
        let r = run(true);
        assert!(r.held.n_chosen >= 10.0, "{:?}", r.held);
        assert!(r.held.agree_carried - r.held.agree_carried_other >= 0.15, "{:?}", r.held);
        assert!(r.held.at_ends < 0.35);
        for ps in &r.peaks {
            let p = &ps[0];
            assert!(p.start <= 260_000 && p.end >= 240_000, "peak {}-{}", p.start, p.end);
        }
    }

    #[test]
    fn dispersed_family_not_centromeric() {
        let r = run(false);
        assert!(r.held.n_chosen < 10.0 || r.held.agree_carried - r.held.agree_carried_other < 0.15, "{:?}", r.held);
    }

    #[test]
    fn canonical_kmers() {
        // a sequence and its reverse complement keep the same hashes
        let mut r = Rng(7);
        let s = r.seq(2_000);
        let rc: Vec<u8> = s.iter().rev().map(|&b| 3 - b).collect();
        let mut a: Vec<u64> = sample(0, &s, 21, u64::MAX / 2).into_iter().map(|h| h.hash).collect();
        let mut b: Vec<u64> = sample(0, &rc, 21, u64::MAX / 2).into_iter().map(|h| h.hash).collect();
        a.sort();
        b.sort();
        assert!(!a.is_empty());
        assert_eq!(a, b);
    }
}
