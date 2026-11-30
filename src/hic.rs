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
use satin::Sequence;
use std::collections::HashMap;
use std::path::Path;

pub struct HicOptions {
    pub min_mapq: u8,
    pub target_bins: usize,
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

/// Bins the contacts of `cram` between chromosomes (`is_chrom`).
pub fn load(cram: &Path, seqs: &[Sequence], is_chrom: &[bool], o: &HicOptions) -> Result<(Bins, HicStats)> {
    let genome: usize = seqs.iter().zip(is_chrom).filter(|x| *x.1).map(|x| x.0.len()).sum();
    let size = nice_bin(genome, o.target_bins);
    let mut chroms = Vec::new();
    let mut first = 0;
    for (i, s) in seqs.iter().enumerate() {
        if is_chrom[i] {
            let nb = s.len().div_ceil(size);
            chroms.push((i, first, nb));
            first += nb;
        }
    }
    let n = first;
    let mut chrom_of = vec![0usize; n];
    for (ci, &(_, f, nb)) in chroms.iter().enumerate() {
        chrom_of[f..f + nb].fill(ci);
    }
    let mut r = mmst::open_cram(cram).with_context(|| format!("opening {}", cram.display()))?;
    // CRAM reference ids -> first bin of that chromosome
    let by_name: HashMap<&str, usize> =
        chroms.iter().map(|&(si, f, _)| (seqs[si].name.as_str(), f)).collect();
    let ref_first: Vec<Option<usize>> =
        r.header.refs.iter().map(|(name, _)| by_name.get(name.as_str()).copied()).collect();
    if ref_first.iter().all(|x| x.is_none()) {
        anyhow::bail!("no CRAM reference name matches an assembly chromosome");
    }
    // fine bins: about a tenth of a coarse bin, at least 10 kb
    const FINE: [usize; 8] = [10_000, 20_000, 25_000, 50_000, 100_000, 200_000, 250_000, 500_000];
    let fine = FINE.iter().copied().rev().find(|&f| f <= size / 10).unwrap_or(10_000).min(size);
    let mut fine_first = Vec::with_capacity(chroms.len());
    let mut fine_n = 0;
    for &(si, _, _) in &chroms {
        fine_first.push(fine_n);
        fine_n += seqs[si].len().div_ceil(fine);
    }
    let by_name_ci: HashMap<&str, usize> =
        chroms.iter().enumerate().map(|(ci, &(si, _, _))| (seqs[si].name.as_str(), ci)).collect();
    let ref_chrom: Vec<Option<usize>> =
        r.header.refs.iter().map(|(name, _)| by_name_ci.get(name.as_str()).copied()).collect();
    let mut fine_pairs: Vec<(u32, u32)> = Vec::new();
    let mut m = vec![0u32; n * n];
    let (mut used, mut trans) = (0u64, 0u64);
    let opts = mmst::hic::ContactOptions { min_mapq: o.min_mapq, ..Default::default() };
    let st = mmst::hic::contacts(&mut r, &opts, |cs| {
        for c in cs {
            let (Some(Some(f1)), Some(Some(f2))) = (ref_first.get(c.r1 as usize), ref_first.get(c.r2 as usize)) else {
                continue;
            };
            let a = f1 + (c.p1.saturating_sub(1) as usize) / size;
            let b = f2 + (c.p2.saturating_sub(1) as usize) / size;
            if a >= n || b >= n {
                continue;
            }
            m[a * n + b] += 1;
            if a != b {
                m[b * n + a] += 1;
            }
            used += 1;
            if chrom_of[a] != chrom_of[b] {
                trans += 1;
                if let (Some(Some(c1)), Some(Some(c2))) = (ref_chrom.get(c.r1 as usize), ref_chrom.get(c.r2 as usize)) {
                    let fa = fine_first[*c1] + (c.p1.saturating_sub(1) as usize) / fine;
                    let fb = fine_first[*c2] + (c.p2.saturating_sub(1) as usize) / fine;
                    fine_pairs.push((fa as u32, fb as u32));
                }
            }
        }
    })
    .map_err(|e| anyhow::anyhow!("{e}"))?;
    let summary = format!(
        "{} records, {} primary ({} paired), {} duplicates, {} below MAPQ {}, {} pair + {} chimeric contacts",
        st.records, st.primary, st.paired, st.duplicates, st.low_mapq, o.min_mapq, st.pair_contacts, st.chimeric_contacts
    );
    let stats = HicStats { contacts: st.pair_contacts + st.chimeric_contacts, used, trans, summary };
    let lens = chroms.iter().map(|&(si, _, _)| seqs[si].len()).collect();
    Ok((Bins { size, chroms, n, m, chrom_of, fine, fine_first, fine_n, fine_pairs, lens }, stats))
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
    // start: per chromosome, the bin whose best single-partner-chromosome
    // enrichment summed over partners is highest
    let mut pred: Vec<usize> = (0..nc)
        .map(|ci| {
            let (_, f, nb) = b.chroms[ci];
            (f..f + nb)
                .filter(|&a| ok(a))
                .max_by(|&x, &y| {
                    let s = |a: usize| -> f64 {
                        (0..nc)
                            .filter(|&cj| cj != ci)
                            .map(|cj| {
                                let (_, g, mb) = b.chroms[cj];
                                (g..g + mb)
                                    .filter(|&c| ok(c))
                                    .map(|c| b.at(a, c) as f64 * tot / (t[a] * t[c]))
                                    .fold(0.0, f64::max)
                            })
                            .sum()
                    };
                    s(x).total_cmp(&s(y))
                })
                .unwrap_or(f)
        })
        .collect();
    for _ in 0..10 {
        let mut changed = false;
        for ci in 0..nc {
            let (_, f, nb) = b.chroms[ci];
            let others: Vec<usize> = (0..nc).filter(|&cj| cj != ci).flat_map(|cj| near(cj, pred[cj])).collect();
            let best = (f..f + nb).filter(|&a| ok(a)).max_by(|&x, &y| {
                let r = |a: usize| {
                    let (o, e) = obs_exp(b, &t, tot, &near(ci, a), &others);
                    if e > 0.0 { o / e } else { 0.0 }
                };
                r(x).total_cmp(&r(y))
            });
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
    HicResult {
        bin: b.size,
        per_chrom: per,
        call_enrichment,
        predicted_enrichment: if pe > 0.0 { po / pe } else { 0.0 },
        end_enrichment: if ee > 0.0 { eo / ee } else { 0.0 },
    }
}
