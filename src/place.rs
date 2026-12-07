//! Fast read placement for Hi-C contact maps: unique-minimizer lookup.
//!
//! Contact maps at 10 kb or coarser need the locus of each read end, not an
//! alignment. The assembly's canonical (k, w) minimizers go into one
//! open-addressing table of 64-bit entries, a 32-bit fingerprint of the
//! minimizer hash and its (down-shifted) genome position; a minimizer seen
//! twice is kept as a repeat marker. A read is placed by looking up its own
//! minimizers: at least two unique hits within 300 bp of each other, making
//! up at least 3/4 of its unique hits, give the locus. Repeats place
//! nothing, and a read crossing a ligation junction (hits at two loci) is
//! dropped rather than misplaced. No chaining, no alignment, no allocation
//! per read: about a microsecond and a couple of cache misses.

use anyhow::{Context, Result, ensure};
use rayon::prelude::*;
use mmsat::seq::ENC;
use std::path::Path;

const REPEAT: u32 = u32::MAX;
/// Hits closer than this (bp) belong to one locus.
const CLUSTER_BP: u64 = 300;
const MAX_HITS: usize = 64;

/// Size of a [`Placer`] index.
#[derive(Clone, Copy, Debug, Default)]
pub struct PlacerStats {
    /// Minimizers inserted (unique and repeated).
    pub minimizers: u64,
    /// Table slots (8 bytes each).
    pub slots: u64,
}

/// Unique-minimizer index of an assembly; see the module docs.
///
/// ```no_run
/// let p = cdet::place::Placer::build(std::path::Path::new("asm.fa.gz"), 135_000_000, 21, 20)?;
/// if let Some((seq, pos)) = p.place(b"ACGTTGCA...", 100) {
///     println!("sequence {seq} (FASTA order), position {pos}");
/// }
/// # Ok::<(), anyhow::Error>(())
/// ```
pub struct Placer {
    k: u32,
    w: usize,
    table: Vec<u64>,
    mask: u64,
    /// positions are stored >> shift (so genomes over 4 Gb fit in 32 bits)
    shift: u32,
    /// global start of each sequence, in FASTA order
    offsets: Vec<u64>,
    /// cluster tolerance in stored position units
    tol: u32,
    /// Index size.
    pub stats: PlacerStats,
}

#[inline(always)]
fn mix(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51_afd7_ed55_8ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    x ^ (x >> 33)
}

#[inline(always)]
fn fingerprint(h: u64) -> u32 {
    match (h >> 32) as u32 {
        0 => 1,
        f => f,
    }
}

/// Calls `emit(hash, pos)` for each (k, w) minimizer of the canonical
/// k-mers of `codes` (codes above 3 break k-mers); `pos` is the k-mer start.
#[inline]
pub fn minimizers(codes: impl Iterator<Item = u8>, k: u32, w: usize, mut emit: impl FnMut(u64, usize)) {
    debug_assert!((1..=32).contains(&k) && (1..=64).contains(&w));
    let kmask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let rshift = 2 * (k - 1);
    let (mut fw, mut rv) = (0u64, 0u64);
    let mut valid = 0u32;
    // monotone deque of (hash, pos) in a ring of 64
    let mut dq = [(0u64, 0usize); 64];
    let (mut head, mut len) = (0usize, 0usize);
    let mut run = 0usize;
    let mut last = usize::MAX;
    for (i, c) in codes.enumerate() {
        if c > 3 {
            valid = 0;
            run = 0;
            len = 0;
            continue;
        }
        fw = ((fw << 2) | c as u64) & kmask;
        rv = (rv >> 2) | (((3 - c) as u64) << rshift);
        if valid < k {
            valid += 1;
            if valid < k {
                continue;
            }
        }
        let pos = i + 1 - k as usize;
        let h = mix(fw.min(rv));
        while len > 0 && dq[(head + len - 1) & 63].0 >= h {
            len -= 1;
        }
        dq[(head + len) & 63] = (h, pos);
        len += 1;
        while dq[head].1 + w <= pos {
            head = (head + 1) & 63;
            len -= 1;
        }
        run += 1;
        if run >= w && dq[head].1 != last {
            last = dq[head].1;
            emit(dq[head].0, last);
        }
    }
}

impl Placer {
    /// Indexes the assembly at `fasta` (`genome_len` sizes the table).
    pub fn build(fasta: &Path, genome_len: u64, k: u32, w: usize) -> Result<Self> {
        ensure!((15..=32).contains(&k) && (2..=64).contains(&w), "placer needs k 15-32, w 2-64");
        let mut shift = 0u32;
        while (genome_len >> shift) >= (REPEAT - 1) as u64 {
            shift += 1;
        }
        let expected = (2.0 * genome_len as f64 / (w as f64 + 1.0) * 1.15) as u64;
        let slots = ((expected as f64 / 0.7) as u64).max(1 << 16).next_power_of_two();
        let mut table = vec![0u64; slots as usize];
        let mask = slots - 1;
        let mut offsets = Vec::new();
        let mut total = 0u64;
        let mut n_min = 0u64;
        let mut rd = mmft::open(fasta).with_context(|| format!("opening {}", fasta.display()))?;
        // batches of sequence: minimizers in parallel, insertion in order
        let mut batch: Vec<(u64, Vec<u8>)> = Vec::new();
        let mut batch_bp = 0usize;
        let flush = |batch: &mut Vec<(u64, Vec<u8>)>, table: &mut Vec<u64>, n_min: &mut u64| {
            let mins: Vec<Vec<(u64, u32)>> = batch
                .par_iter()
                .map(|(off, codes)| {
                    let mut v = Vec::with_capacity(codes.len() * 2 / (w + 1) + 16);
                    minimizers(codes.iter().copied(), k, w, |h, p| v.push((h, ((off + p as u64) >> shift) as u32)));
                    v
                })
                .collect();
            for v in mins {
                *n_min += v.len() as u64;
                for (h, val) in v {
                    let fp = fingerprint(h);
                    let mut i = (h & mask) as usize;
                    loop {
                        let e = table[i];
                        if e == 0 {
                            table[i] = (fp as u64) << 32 | val as u64;
                            break;
                        }
                        if (e >> 32) as u32 == fp {
                            table[i] = (fp as u64) << 32 | REPEAT as u64;
                            break;
                        }
                        i = (i + 1) & mask as usize;
                    }
                }
            }
            batch.clear();
        };
        while let Some(rec) = rd.next()? {
            let codes: Vec<u8> =
                rec.raw.iter().filter(|&&c| c != b'\n' && c != b'\r').map(|&c| ENC[c as usize]).collect();
            offsets.push(total);
            batch_bp += codes.len();
            batch.push((total, codes));
            total += batch.last().map(|x| x.1.len() as u64).unwrap_or(0);
            if batch_bp >= 200_000_000 {
                flush(&mut batch, &mut table, &mut n_min);
                batch_bp = 0;
            }
        }
        flush(&mut batch, &mut table, &mut n_min);
        ensure!(n_min < (slots as f64 * 0.9) as u64, "placer table too small ({n_min} minimizers, {slots} slots)");
        let tol = ((CLUSTER_BP >> shift).max(1)) as u32;
        Ok(Self { k, w, table, mask, shift, offsets, tol, stats: PlacerStats { minimizers: n_min, slots } })
    }

    #[inline(always)]
    fn get(&self, h: u64) -> Option<u32> {
        let fp = fingerprint(h);
        let mut i = (h & self.mask) as usize;
        loop {
            let e = self.table[i];
            if e == 0 {
                return None;
            }
            if (e >> 32) as u32 == fp {
                return Some(e as u32);
            }
            i = (i + 1) & self.mask as usize;
        }
    }

    /// Number of sequences indexed (FASTA order).
    pub fn n_seqs(&self) -> usize {
        self.offsets.len()
    }

    /// Locus of an ASCII read's first `trim` bases: (sequence index, 0-based
    /// position), or `None` if repetitive, too short or ambiguous.
    #[inline]
    pub fn place(&self, read: &[u8], trim: usize) -> Option<(usize, u64)> {
        let r = &read[..read.len().min(trim)];
        // all minimizer hashes first, prefetching their slots, so the table
        // misses of one read overlap instead of queueing
        let mut hs = [0u64; MAX_HITS];
        let mut nh = 0usize;
        minimizers(r.iter().map(|&c| ENC[c as usize]), self.k, self.w, |h, _| {
            if nh < MAX_HITS {
                hs[nh] = h;
                nh += 1;
                self.prefetch(h);
            }
        });
        let mut hits = [0u32; MAX_HITS];
        let mut n = 0usize;
        for &h in &hs[..nh] {
            if let Some(v) = self.get(h)
                && v != REPEAT
            {
                hits[n] = v;
                n += 1;
            }
        }
        if n < 2 {
            return None;
        }
        let hs = &mut hits[..n];
        hs.sort_unstable();
        let tol = self.tol;
        let (mut bl, mut br) = (0usize, 0usize);
        let mut r_ = 0usize;
        for l in 0..n {
            r_ = r_.max(l);
            while r_ < n && hs[r_] - hs[l] <= tol {
                r_ += 1;
            }
            if r_ - l > br - bl {
                bl = l;
                br = r_;
            }
        }
        let c = br - bl;
        if c < 2 || 4 * c < 3 * n {
            return None;
        }
        let g = (hs[(bl + br) / 2] as u64) << self.shift;
        let si = self.offsets.partition_point(|&o| o <= g).saturating_sub(1);
        Some((si, g - self.offsets[si]))
    }

    #[inline(always)]
    fn prefetch(&self, h: u64) {
        #[cfg(target_arch = "x86_64")]
        {
            let p = self.table.as_ptr().wrapping_add((h & self.mask) as usize) as *const i8;
            // a hint only: never faults, whatever the address
            unsafe { std::arch::x86_64::_mm_prefetch::<{ std::arch::x86_64::_MM_HINT_T0 }>(p) };
        }
        #[cfg(not(target_arch = "x86_64"))]
        let _ = h;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn minimizers_are_strand_symmetric() {
        let s = b"ACGTTGCATGCATTTACGGATCCGATCGATCGGGCTAGCTAGCATCGATCAGCTACGATCAGCTAGCTAGGCTAGCATCGAT";
        let rc = mmsat::seq::revcomp(&mmsat::seq::encode(s));
        let (mut a, mut b) = (Vec::new(), Vec::new());
        minimizers(s.iter().map(|&c| ENC[c as usize]), 21, 8, |h, _| a.push(h));
        minimizers(rc.iter().copied(), 21, 8, |h, _| b.push(h));
        a.sort_unstable();
        b.sort_unstable();
        assert!(!a.is_empty());
        assert_eq!(a, b);
    }
}
