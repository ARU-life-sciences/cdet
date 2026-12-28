//! Centromere caller (M2): from satellite arrays to a genome class and one
//! call per chromosome.
//!
//! Families are scored genome-wide, not array by array ("largest array =
//! centromere" fails on HSat2/3, knobs, rDNA, subtelomeric satellites). A
//! centromeric satellite family puts one concentrated, large locus on most
//! chromosomes:
//!
//!   score = carry × concentration × size × dispersion
//!
//! - carry: share of chromosomes with a major locus (≥ 20 kb of the family)
//! - concentration: mean share of a chromosome's family bp in its largest locus
//! - size: median largest-locus bp, 20 kb → 0 to 500 kb → 1 on a log scale
//! - dispersion: 1 / (1 + max(0, n − 3) / 3), n the median number of major
//!   loci per chromosome (the median, so that a few chromosomes with many
//!   loci do not sink a family: the orangutan alpha satellite has 1-4 on
//!   most chromosomes but 12-36 along the acrocentrics' short arms)
//!
//! When several families are centromeric, a chromosome's call is the locus
//! of the highest-scoring family in the region (major loci chained across
//! gaps of at most [`REGION_GAP`]) of its largest locus: a centromeric satellite
//! beside a larger pericentromeric one, as the mouse minor and major
//! satellites.
//!
//! A family on most chromosomes in many loci each (Luzula, Rhynchospora) is
//! the signature of satellite-based holocentromeres (judged on the mean
//! number of loci per chromosome). Telomere-motif and
//! microsatellite (< 10 bp) families never count. An optional lineage prior
//! (built-in clade table) overrides the evidence for holocentric clades.
//! By default (not with `--keep-caps`), families whose largest locus sits at a chromosome end
//! on most chromosomes (subterminal caps: chimpanzee, gorilla, bonobo) are
//! set aside when another family still scores as a satellite, unless their
//! largest loci lie next to that family's loci (a telocentric centromere
//! beside its pericentromeric satellite, as in the mouse).

use mmsat::{Array, Report, SeqInfo};

/// Arrays of one family on one sequence closer than this form one locus.
pub const LOCUS_GAP: usize = 100_000;
/// A family whose consensus shares at least this share of its 12-mers with a
/// centromeric family's consensus (circular, either strand) is related to it,
/// and its arrays within [`LOCUS_GAP`] of that family's loci join them as
/// candidates ([`call_loci`]). In the Sumatran orangutan, active alpha arrays
/// of 4.7 and 8.7 Mb come out with an 82 or 92 bp period (families F6, F3,
/// sharing the 171 bp monomer's first 41 bp) and held the CENP-A domain on 3
/// chromosomes: CENP-A hits 20 -> 23 of 25, no call changed on the other
/// genomes with truth except locus edges (mean Jaccard 0.373 -> 0.383).
pub const RELATED_SHARE: f64 = 0.5;
/// A locus with at least this much satellite is a major locus.
pub const MAJOR: usize = 20_000;
/// Families with shorter monomers are microsatellites.
pub const MIN_CEN_PERIOD: usize = 10;
/// A locus within this distance of a chromosome end (or 5% of a shorter
/// chromosome's length) is at the end.
pub const END_ZONE: usize = 1_000_000;
/// Unless `--keep-caps`: a family whose largest locus is at a chromosome end on
/// at least this share of the chromosomes carrying it is a subterminal cap.
/// The 32 bp cap satellite of chimpanzee, gorilla and bonobo: 71-88%; the
/// centromeric families of the benchmark and the six T2T apes: 0-24%.
pub const CAP_AT_ENDS: f64 = 0.5;
/// Unless `--keep-caps`: a cap is kept when, on at least [`ABUT_SHARE`] of
/// the chromosomes carrying it, its largest locus lies within this distance
/// of a major locus of a satellite family that is not a cap. Mouse minor
/// satellite to major satellite: C57BL/6J 16 of 16 chromosomes within
/// 250 kb, CAST/EiJ 14 of 19 (median 112 kb); ape StSat caps to alpha
/// satellite: gorilla 0 of 24 (nearest 283 kb), bonobo 1 of 21, chimpanzee
/// 0 of 23.
pub const ABUT_GAP: usize = 250_000;
/// See [`ABUT_GAP`].
pub const ABUT_SHARE: f64 = 0.5;
/// The outer share of a chromosome at each end where a dispersed family's
/// loci are subterminal ([`subterminal`], [`HOLO_INTERIOR`]).
pub const SUBTERMINAL: f64 = 0.05;
/// A dispersed family ([`holo_satellite`]) marks a holocentric genome only if
/// it keeps at least this many major loci per chromosome (the mean over the
/// chromosomes carrying it) beyond the [`SUBTERMINAL`] zones: Luzula sylvatica
/// 28.3, Rhynchospora breviuscula 39.2, R. pubera 38.6 (24-43 for zones of
/// 2-10%). The siamang's alpha satellite keeps 5.0 (3-8): blocks at both ends
/// of 23 of its 26 chromosomes and a few inside, the active array among them.
/// Below it the family is the centromeric satellite of a monocentric genome,
/// and each chromosome's call, at low confidence, is its largest locus beyond
/// the zones: the siamang's active array (CenSat) on 16 of 26 chromosomes,
/// against 0 when it was classed holocentric (a prototype counting major loci
/// only: 11, 14, 15 and 19 for zones of 3, 4, 5 and 6%; half the active arrays
/// are 10-400 kb). Set on this one genome; also takes einkorn TA299's satellite
/// step (8.6), whose transposon calls win as before.
pub const HOLO_INTERIOR: f64 = 15.0;
/// When several families are centromeric, major loci of those families on
/// a chromosome chained across gaps of at most this form one region, and the
/// call is the locus of the highest-scoring family in the region of the
/// largest locus ([`region_pick`]). Mouse: the minor satellite (the
/// centromere) lies within 250 kb of the larger major satellite on 30 of 35
/// chromosomes; 2 Mb also takes in the major satellite's further blocks.
pub const REGION_GAP: usize = 2_000_000;

/// The dispersion factor of a family with `n` major loci on a typical
/// chromosome (the median over the chromosomes carrying it).
pub fn dispersion(n: f64) -> f64 {
    1.0 / (1.0 + (n - 3.0).max(0.0) / 3.0)
}

/// Which of a chromosome's loci of the centromeric families to call. `ls`
/// is sorted by satellite bp, largest first; `score[i]` is the genome-wide
/// score of the family of `ls[i]`'s largest array. In the region of the
/// largest locus (major loci, at least [`MAJOR`], chained across gaps of at
/// most [`REGION_GAP`]), the major locus of the highest-scoring family; on
/// equal scores, the larger. Minor loci neither join nor bridge a region:
/// on Juncus' 9-12 Mb chromosomes, 1-3 kb arrays of the better family would
/// otherwise take calls from 44-237 kb loci.
pub fn region_pick(ls: &[Locus], score: &[f64]) -> usize {
    if ls.len() < 2 || ls[0].sat_bp < MAJOR {
        return 0;
    }
    // loci of one chromosome are disjoint, so in order of start their ends
    // increase too
    let mut by: Vec<usize> = (0..ls.len()).filter(|&i| ls[i].sat_bp >= MAJOR).collect();
    by.sort_by_key(|&i| ls[i].start);
    let p = by.iter().position(|&i| i == 0).expect("the largest locus");
    let (mut lo, mut hi) = (p, p);
    while lo > 0 && ls[by[lo]].start.saturating_sub(ls[by[lo - 1]].end) <= REGION_GAP {
        lo -= 1;
    }
    while hi + 1 < by.len() && ls[by[hi + 1]].start.saturating_sub(ls[by[hi]].end) <= REGION_GAP {
        hi += 1;
    }
    let region = &by[lo..=hi];
    let mut pick = 0;
    for i in 1..ls.len() {
        if region.contains(&i) && score[i] > score[pick] {
            pick = i;
        }
    }
    pick
}

/// Is the interval [start, end) at an end of a sequence of length `len`?
pub fn at_end(start: usize, end: usize, len: usize) -> bool {
    let z = END_ZONE.min(len / 20);
    start < z || end + z > len
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Prior {
    HolocentricNoCenh3,
    HolocentricCenh3,
    Monocentric,
}

impl Prior {
    pub fn name(&self) -> &'static str {
        match self {
            Prior::HolocentricNoCenh3 => "holocentric (no CENH3)",
            Prior::HolocentricCenh3 => "holocentric (CENH3 present)",
            Prior::Monocentric => "monocentric",
        }
    }
    pub fn holocentric(&self) -> bool {
        !matches!(self, Prior::Monocentric)
    }
}

/// Clade priors (docs/cdet_scoping.typ, table "clade priors"). Checked
/// most specific first: a genus entry beats its family.
const CLADES: &[(&str, Prior)] = &[
    // monocentric exceptions inside holocentric-looking clades
    ("Juncus", Prior::Monocentric),
    // holocentric, CENH3 present
    ("Luzula", Prior::HolocentricCenh3),
    ("Rhynchospora", Prior::HolocentricCenh3),
    ("Cyperaceae", Prior::HolocentricCenh3),
    ("Droseraceae", Prior::HolocentricCenh3),
    ("Nematoda", Prior::HolocentricCenh3),
    // holocentric, CENH3 lost
    ("Lepidoptera", Prior::HolocentricNoCenh3),
    ("Trichoptera", Prior::HolocentricNoCenh3),
    ("Hemiptera", Prior::HolocentricNoCenh3),
    ("Psocodea", Prior::HolocentricNoCenh3),
    ("Phthiraptera", Prior::HolocentricNoCenh3),
    ("Odonata", Prior::HolocentricNoCenh3),
    ("Dermaptera", Prior::HolocentricNoCenh3),
];

/// The prior for a lineage given as taxon names (any separators among
/// `;`, `,`, `|`, newline); the first table entry found wins.
pub fn prior_for(lineage: &str) -> Option<(Prior, &'static str)> {
    let names: Vec<String> = lineage
        .split([';', ',', '|', '\n'])
        .map(|t| t.trim().to_ascii_lowercase())
        .filter(|t| !t.is_empty())
        .collect();
    CLADES
        .iter()
        .find(|(c, _)| names.iter().any(|n| n == &c.to_ascii_lowercase()))
        .map(|&(c, p)| (p, c))
}

/// Per-family features over chromosomes.
#[derive(Clone, Debug, Default)]
pub struct FamilyFeatures {
    pub family: usize,
    pub cons_len: usize,
    pub total_bp: usize,
    pub carrying: usize,
    pub chromosomes: usize,
    pub concentration: f64,
    /// mean number of major loci per carrying chromosome
    pub loci_per_chrom: f64,
    /// median of the same (the upper one for an even count), for [`dispersion`]
    pub median_loci: f64,
    pub median_major: usize,
    /// share of the carrying chromosomes whose largest locus of the family
    /// is at a chromosome end ([`at_end`])
    pub at_ends: f64,
    /// largest locus (seq, start, end) on each chromosome carrying the family
    pub top_loci: Vec<(usize, usize, usize)>,
    /// every major locus (seq, start, end) on those chromosomes
    pub major_loci: Vec<(usize, usize, usize)>,
    pub excluded: Option<&'static str>,
    pub score: f64,
}

#[derive(Clone, Debug)]
pub struct Locus {
    #[allow(dead_code)]
    pub seq: usize,
    pub start: usize,
    pub end: usize,
    /// satellite bp in the locus
    pub sat_bp: usize,
    /// arrays (indices into the report), largest first
    pub arrays: Vec<usize>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Confidence {
    Low,
    Medium,
    High,
}

impl Confidence {
    pub fn name(&self) -> &'static str {
        match self {
            Confidence::High => "high",
            Confidence::Medium => "medium",
            Confidence::Low => "low",
        }
    }
}

#[derive(Clone, Debug)]
pub struct ChromCall {
    pub seq: usize,
    pub locus: Option<Locus>,
    pub confidence: Option<Confidence>,
    /// other candidate loci of the centromeric families on this chromosome
    pub alternatives: usize,
    pub second_bp: usize,
    /// all candidate loci: the satellite call first ([`region_pick`]), then
    /// the others, most satellite first
    pub candidates: Vec<Locus>,
    /// evidence behind the call: "satellite", "repeats", either with
    /// "+hic", or "hic"
    pub source: &'static str,
    /// the repeat peak on this chromosome: its strength against the next
    /// peak (infinite if alone) and its concentrated k-mers
    pub repeat: Option<(f64, usize)>,
    /// Hi-C's own centromere interval, when Hi-C is informative
    pub hic_peak: Option<(usize, usize)>,
    pub note: String,
}

#[derive(Clone, Debug)]
pub struct Calls {
    pub class: String,
    pub confidence: Confidence,
    pub prior: Option<(Prior, &'static str)>,
    pub features: Vec<FamilyFeatures>,
    pub centromeric: Vec<usize>,
    /// families related to a centromeric one ([`RELATED_SHARE`]): (family,
    /// centromeric family, 12-mer share); their arrays join its candidate loci
    pub related: Vec<(usize, usize, f64)>,
    /// in a holocentric genome, the dispersed satellite family taken for
    /// its centromeric units (if any)
    pub holo_family: Option<usize>,
    /// the family that passed [`holo_satellite`] and its major loci per
    /// chromosome beyond the [`SUBTERMINAL`] zones ([`HOLO_INTERIOR`])
    pub interior: Option<(usize, f64)>,
    /// that family stayed below [`HOLO_INTERIOR`]: the centromeric satellite
    /// of a monocentric genome, called on its loci beyond the zones
    pub dispersed: bool,
    /// unless `--keep-caps`: the cap families found and whether they were set aside
    pub caps: Option<Caps>,
    pub chroms: Vec<ChromCall>,
}

/// The subterminal-cap decision.
#[derive(Clone, Debug, Default)]
pub struct Caps {
    /// families scoring as satellites whose largest locus is at a chromosome
    /// end on at least [`CAP_AT_ENDS`] of their chromosomes
    pub caps: Vec<Cap>,
    /// no other family scores as a satellite (a telocentric genome's
    /// centromeric satellite sits at the ends): every cap is kept
    pub alone: bool,
}

/// One subterminal cap family.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Cap {
    pub family: usize,
    /// chromosomes carrying it
    pub chroms: usize,
    /// chromosomes where its largest locus lies within [`ABUT_GAP`] of a
    /// major locus of a satellite family that is not a cap
    pub abutting: usize,
    /// those satellite families
    pub neighbours: Vec<usize>,
    pub set_aside: bool,
}

fn telomeric(cons: &[u8]) -> bool {
    // TTAGGG (vertebrates), TTTAGGG (plants), TTAGG (insects), TTGGGG,
    // TTAGGC; either strand, any rotation
    const MOTIFS: [&[u8]; 5] = [b"TTAGGG", b"TTTAGGG", b"TTAGG", b"TTGGGG", b"TTAGGC"];
    if cons.is_empty() {
        return false;
    }
    let text = mmsat::seq::decode(cons).into_bytes();
    let rc = mmsat::seq::decode(&mmsat::seq::revcomp(cons)).into_bytes();
    MOTIFS.iter().any(|m| {
        let unit: Vec<u8> = m.iter().copied().cycle().take(m.len() * 4).collect();
        let k = 5.min(m.len());
        let kmers: std::collections::HashSet<&[u8]> = unit.windows(k).collect();
        let frac = |t: &[u8]| {
            let n = t.len().saturating_sub(k - 1).max(1);
            t.windows(k).filter(|w| kmers.contains(w)).count() as f64 / n as f64
        };
        frac(&text).max(frac(&rc)) >= 0.5
    })
}

/// Loci of the given families on each sequence: arrays merged across gaps
/// of at most [`LOCUS_GAP`].
pub fn loci(arrays: &[Array], fams: &[usize], nseq: usize) -> Vec<Vec<Locus>> {
    let mut by: Vec<Vec<usize>> = vec![Vec::new(); nseq];
    for (i, a) in arrays.iter().enumerate() {
        if fams.contains(&a.family) {
            by[a.seq].push(i);
        }
    }
    by.into_iter()
        .enumerate()
        .map(|(seq, mut idx)| {
            idx.sort_by_key(|&i| arrays[i].start);
            let mut out: Vec<Locus> = Vec::new();
            for i in idx {
                let a = &arrays[i];
                match out.last_mut() {
                    Some(l) if a.start <= l.end + LOCUS_GAP => {
                        l.end = l.end.max(a.end);
                        l.sat_bp += a.len();
                        l.arrays.push(i);
                    }
                    _ => out.push(Locus { seq, start: a.start, end: a.end, sat_bp: a.len(), arrays: vec![i] }),
                }
            }
            for l in out.iter_mut() {
                l.arrays.sort_by_key(|&i| std::cmp::Reverse(arrays[i].len()));
            }
            out
        })
        .collect()
}

/// Candidate loci for the call: [`loci`] of the centromeric families `fams`,
/// then each array of a related family ([`RELATED_SHARE`]; `related` holds
/// (family, centromeric family) pairs) joins the nearest locus within
/// [`LOCUS_GAP`] that holds an array of its centromeric family. Related
/// arrays never form or bridge loci of their own, nor join another family's
/// locus (in the donkey, an F8 array related to F4 lengthened the 37cen
/// locus of EAS1, which then read as not hypomethylated); loci that then
/// overlap merge. Each locus lists its arrays of `fams` first (largest
/// first), so its first array gives the family. Wider gaps were tried for
/// the call and rejected: joining arrays up to 300 kb apart gained CENP-A
/// hits where active alpha arrays are split (CHM13 chr3, bonobo chr2 and
/// chr5, Bornean orangutan chr12), but chained fragments along the arms
/// elsewhere (donkey chr1's call moved to a 32 Mb field and missed; mouse
/// calls grew from under 1 Mb to 8-13 Mb), also when both sides had to hold
/// at least the gap in satellite. Letting related arrays bridge loci of their
/// own family (every step within [`LOCUS_GAP`]) joined the Sumatran
/// orangutan's chr21 active array, split by half-period arrays (CENP-A 23 ->
/// 24/25), but grew five of its calls by 0.8-7.7 Mb (one to 19.6 Mb) and cut
/// CAST/EiJ's mean Jaccard from 0.695 to 0.536; not adopted.
pub fn call_loci(arrays: &[Array], fams: &[usize], related: &[(usize, usize)], nseq: usize) -> Vec<Vec<Locus>> {
    let mut per = loci(arrays, fams, nseq);
    for (i, a) in arrays.iter().enumerate() {
        let Some(&(_, parent)) = related.iter().find(|x| x.0 == a.family) else { continue };
        let d = |l: &Locus| if a.end <= l.start { l.start - a.end } else { a.start.saturating_sub(l.end) };
        let ok = |l: &Locus| d(l) <= LOCUS_GAP && l.arrays.iter().any(|&j| arrays[j].family == parent);
        if let Some(l) = per[a.seq].iter_mut().filter(|l| ok(l)).min_by_key(|l| d(l)) {
            l.start = l.start.min(a.start);
            l.end = l.end.max(a.end);
            l.sat_bp += a.len();
            l.arrays.push(i);
        }
    }
    for ls in per.iter_mut() {
        ls.sort_by_key(|l| l.start);
        let mut out: Vec<Locus> = Vec::new();
        for l in ls.drain(..) {
            match out.last_mut() {
                Some(p) if l.start <= p.end => {
                    p.end = p.end.max(l.end);
                    p.sat_bp += l.sat_bp;
                    p.arrays.extend(l.arrays);
                }
                _ => out.push(l),
            }
        }
        for l in out.iter_mut() {
            l.arrays.sort_by_key(|&i| (!fams.contains(&arrays[i].family), std::cmp::Reverse(arrays[i].len())));
        }
        *ls = out;
    }
    per
}

/// Share of the 12-mers of consensus `a` (circular, either strand) found in
/// consensus `b` (circular). Consensus sequences are mmsat-encoded.
pub fn kmer_share(a: &[u8], b: &[u8]) -> f64 {
    const K: usize = 12;
    let circ = |c: &[u8]| -> Vec<u8> {
        let t = mmsat::seq::decode(c).into_bytes();
        let mut v = t.clone();
        v.extend(t.iter().cycle().take(K - 1));
        v
    };
    if a.len() < K || b.len() < K {
        return 0.0;
    }
    let bt = circ(b);
    let set: std::collections::HashSet<&[u8]> = bt.windows(K).collect();
    let share = |t: &[u8]| t.windows(K).filter(|w| set.contains(w)).count() as f64 / t.windows(K).count().max(1) as f64;
    share(&circ(a)).max(share(&circ(&mmsat::seq::revcomp(a))))
}

fn features(r: &Report, seqs: &[SeqInfo], is_chrom: &[bool]) -> Vec<FamilyFeatures> {
    let nseq = is_chrom.len();
    let nchrom = is_chrom.iter().filter(|&&c| c).count();
    (0..r.families.len())
        .map(|f| {
            let fam = &r.families[f];
            let mut ft = FamilyFeatures {
                family: f,
                cons_len: fam.consensus.len(),
                total_bp: fam.total_bp,
                chromosomes: nchrom,
                ..Default::default()
            };
            if fam.consensus.len() < MIN_CEN_PERIOD {
                ft.excluded = Some("microsatellite");
            } else if telomeric(&fam.consensus) {
                ft.excluded = Some("telomeric motif");
            }
            let per = loci(&r.arrays, &[f], nseq);
            let (mut conc, mut nloci, mut majors, mut ends) = (Vec::new(), Vec::new(), Vec::new(), 0usize);
            for (seq, ls) in per.iter().enumerate() {
                if !is_chrom[seq] || ls.is_empty() {
                    continue;
                }
                let cbp: usize = ls.iter().map(|l| l.sat_bp).sum();
                let top = ls.iter().max_by_key(|l| l.sat_bp).expect("non-empty");
                let big = top.sat_bp;
                if big >= MAJOR {
                    conc.push(big as f64 / cbp as f64);
                    nloci.push(ls.iter().filter(|l| l.sat_bp >= MAJOR).count() as f64);
                    majors.push(big);
                    ends += at_end(top.start, top.end, seqs[seq].len) as usize;
                    ft.top_loci.push((seq, top.start, top.end));
                    ft.major_loci.extend(ls.iter().filter(|l| l.sat_bp >= MAJOR).map(|l| (seq, l.start, l.end)));
                }
            }
            ft.carrying = conc.len();
            if !conc.is_empty() {
                ft.at_ends = ends as f64 / conc.len() as f64;
                ft.concentration = conc.iter().sum::<f64>() / conc.len() as f64;
                ft.loci_per_chrom = nloci.iter().sum::<f64>() / nloci.len() as f64;
                nloci.sort_by(f64::total_cmp);
                ft.median_loci = nloci[nloci.len() / 2];
                majors.sort_unstable();
                ft.median_major = majors[majors.len() / 2];
            }
            if ft.excluded.is_none() && nchrom > 0 {
                let carry = ft.carrying as f64 / nchrom as f64;
                let size = ((ft.median_major.max(1) as f64 / MAJOR as f64).ln() / 25f64.ln()).clamp(0.0, 1.0);
                ft.score = carry * ft.concentration * size * dispersion(ft.median_loci);
            }
            ft
        })
        .collect()
}

/// Is a family the signature of satellite-based holocentromeres?
fn holo_satellite(f: &FamilyFeatures) -> bool {
    f.excluded.is_none()
        && f.chromosomes > 0
        && f.carrying as f64 >= 0.5 * f.chromosomes as f64
        && f.loci_per_chrom >= 8.0
        && f.concentration <= 0.6
}

/// Is [start, end) in the outer [`SUBTERMINAL`] share of a sequence of
/// length `len`, at either end?
pub fn subterminal(start: usize, end: usize, len: usize) -> bool {
    let z = (SUBTERMINAL * len as f64) as usize;
    start < z || end + z > len
}

/// The mean number of major loci of family `f` per chromosome carrying one,
/// counting only loci beyond the [`SUBTERMINAL`] zones.
fn interior_loci(arrays: &[Array], seqs: &[SeqInfo], is_chrom: &[bool], f: usize) -> f64 {
    let per = loci(arrays, &[f], is_chrom.len());
    let (mut carrying, mut n) = (0usize, 0usize);
    for (seq, ls) in per.iter().enumerate() {
        if !is_chrom[seq] || !ls.iter().any(|l| l.sat_bp >= MAJOR) {
            continue;
        }
        carrying += 1;
        n += ls.iter().filter(|l| l.sat_bp >= MAJOR && !subterminal(l.start, l.end, seqs[seq].len)).count();
    }
    if carrying == 0 {
        0.0
    } else {
        n as f64 / carrying as f64
    }
}

/// Subterminal caps (set aside unless `--keep-caps`): among the families that score as
/// satellites (>= 0.25), those whose largest locus is at a chromosome end on
/// at least [`CAP_AT_ENDS`] of their chromosomes. They are excluded when
/// another family still scores as a satellite, unless their largest loci lie
/// next to that family's loci ([`ABUT_GAP`], [`ABUT_SHARE`]: a telocentric
/// centromere beside its pericentromeric satellite). With no other
/// satellite family (a telocentric genome) every cap is kept.
pub fn set_aside_caps(feats: &mut [FamilyFeatures]) -> Caps {
    let cap = |f: &FamilyFeatures| f.at_ends >= CAP_AT_ENDS;
    let sat = |f: &FamilyFeatures| f.excluded.is_none() && f.score >= 0.25;
    let others: Vec<usize> = (0..feats.len()).filter(|&i| sat(&feats[i]) && !cap(&feats[i])).collect();
    let alone = others.is_empty();
    let mut caps = Vec::new();
    for i in (0..feats.len()).filter(|&i| sat(&feats[i]) && cap(&feats[i])) {
        let f = &feats[i];
        let mut neighbours = Vec::new();
        let mut abutting = 0;
        for &(seq, s, e) in &f.top_loci {
            let mut hit = false;
            for &o in &others {
                let near = feats[o].major_loci.iter().any(|&(q, os, oe)| q == seq && os.max(s).saturating_sub(oe.min(e)) <= ABUT_GAP);
                if near {
                    hit = true;
                    if !neighbours.contains(&feats[o].family) {
                        neighbours.push(feats[o].family);
                    }
                }
            }
            abutting += hit as usize;
        }
        let chroms = f.top_loci.len();
        let next_to = chroms > 0 && abutting as f64 >= ABUT_SHARE * chroms as f64;
        neighbours.sort_unstable();
        caps.push(Cap { family: f.family, chroms, abutting, neighbours, set_aside: !alone && !next_to });
    }
    for c in caps.iter().filter(|c| c.set_aside) {
        if let Some(f) = feats.iter_mut().find(|f| f.family == c.family) {
            f.excluded = Some("subterminal caps");
        }
    }
    Caps { caps, alone }
}

pub fn call(r: &Report, seqs: &[SeqInfo], is_chrom: &[bool], lineage: Option<&str>, skip_caps: bool) -> Calls {
    let mut feats = features(r, seqs, is_chrom);
    let caps = skip_caps.then(|| set_aside_caps(&mut feats));
    let prior = lineage.and_then(prior_for);
    let best_f = feats.iter().filter(|f| f.excluded.is_none()).max_by(|a, b| a.score.total_cmp(&b.score));
    let best = best_f.map(|f| f.score).unwrap_or(0.0);
    let best_bp = best_f.map(|f| f.total_bp).unwrap_or(0);
    // a dispersed family that outweighs the best concentrated one is the
    // centromeric satellite of a holocentric genome (Luzula's 124 bp unit,
    // 69 Mb in ~20 loci per chromosome, against a 5 Mb block satellite)
    let holo_family = feats.iter().filter(|f| holo_satellite(f) && f.total_bp >= 2 * best_bp).max_by_key(|f| f.total_bp).map(|f| f.family);
    // unless it stays dispersed beyond the chromosome ends (the siamang's
    // alpha satellite: subterminal blocks, active arrays inside)
    let prior_holo = prior.is_some_and(|(p, _)| p.holocentric());
    let interior = holo_family.map(|f| (f, interior_loci(&r.arrays, seqs, is_chrom, f)));
    let dispersed = interior.filter(|&(_, n)| !prior_holo && n < HOLO_INTERIOR);
    let holo_family = if dispersed.is_some() { None } else { holo_family };
    let holo = holo_family.is_some();
    let (class, confidence, sat) = match prior {
        Some((p, _)) if p.holocentric() => {
            let c = if holo { "holocentric (prior; satellite-based units)" } else { "holocentric (prior)" };
            (c.to_string(), Confidence::High, false)
        }
        _ if holo => ("holocentric (dispersed centromeric satellite)".to_string(), Confidence::Medium, false),
        _ if dispersed.is_some() => ("satellite".to_string(), Confidence::Low, true),
        _ if best >= 0.5 => ("satellite".to_string(), Confidence::High, true),
        _ if best >= 0.25 => ("satellite".to_string(), Confidence::Low, true),
        _ => ("no satellite centromere".to_string(), Confidence::Medium, false),
    };
    let centromeric: Vec<usize> = if let Some((f, _)) = dispersed {
        vec![f]
    } else if sat {
        feats
            .iter()
            .filter(|f| f.excluded.is_none() && f.score >= 0.25f64.max(0.5 * best))
            .map(|f| f.family)
            .collect()
    } else {
        Vec::new()
    };
    // families related to a centromeric family join its candidate loci
    let related: Vec<(usize, usize, f64)> = feats
        .iter()
        .filter(|f| f.excluded.is_none() && !centromeric.contains(&f.family))
        .filter_map(|f| {
            centromeric
                .iter()
                .map(|&c| (f.family, c, kmer_share(&r.families[f.family].consensus, &r.families[c].consensus)))
                .filter(|x| x.2 >= RELATED_SHARE)
                .max_by(|a, b| a.2.total_cmp(&b.2))
        })
        .collect();
    let rel: Vec<(usize, usize)> = related.iter().map(|x| (x.0, x.1)).collect();
    let per = call_loci(&r.arrays, &centromeric, &rel, seqs.len());
    let chroms = (0..seqs.len())
        .filter(|&s| is_chrom[s])
        .map(|s| {
            let mut ls = per[s].clone();
            let mut note = String::new();
            if let Some((f, _)) = dispersed {
                let len = seqs[s].len;
                let inner = ls.iter().filter(|l| !subterminal(l.start, l.end, len)).count();
                if inner > 0 && inner < ls.len() {
                    note = format!("{} subterminal F{} loci set aside (dispersed family)", ls.len() - inner, f + 1);
                    ls.retain(|l| !subterminal(l.start, l.end, len));
                }
            }
            ls.sort_by_key(|l| std::cmp::Reverse(l.sat_bp));
            if centromeric.len() > 1 {
                let fam = |l: &Locus| r.arrays[l.arrays[0]].family;
                let score: Vec<f64> = ls.iter().map(|l| feats[fam(l)].score).collect();
                let p = region_pick(&ls, &score);
                if p > 0 {
                    note = format!("F{} locus beside a larger F{} locus at {}-{}", fam(&ls[p]) + 1, fam(&ls[0]) + 1, ls[0].start, ls[0].end);
                    let l = ls.remove(p);
                    ls.insert(0, l);
                }
            }
            let second = ls.get(1).map(|l| l.sat_bp).unwrap_or(0);
            let alternatives = ls.len().saturating_sub(1);
            let candidates = ls.clone();
            let top = ls.into_iter().next();
            // a dispersed family's loci differ in size but not in kind: its
            // calls stay low confidence (siamang high-confidence calls by size
            // would be right on 8 of 12)
            let confidence = top.as_ref().map(|l| {
                if dispersed.is_some() {
                    Confidence::Low
                } else if l.sat_bp >= 100_000 && l.sat_bp >= 3 * second {
                    Confidence::High
                } else if l.sat_bp >= 50_000 && l.sat_bp >= 2 * second {
                    Confidence::Medium
                } else {
                    Confidence::Low
                }
            });
            let source = if top.is_some() { "satellite" } else { "-" };
            ChromCall {
                seq: s,
                locus: top,
                confidence,
                alternatives,
                second_bp: second,
                candidates,
                source,
                repeat: None,
                hic_peak: None,
                note,
            }
        })
        .collect();
    let holo_family = if class.starts_with("holocentric") { holo_family } else { None };
    Calls { class, confidence, prior, features: feats, centromeric, related, holo_family, interior, dispersed: dispersed.is_some(), caps, chroms }
}

/// Which sequences are chromosomes: those whose FASTA description names a
/// chromosome, if any does; otherwise those at least 2% of the longest
/// (and 100 kb), or at least `min_len` when given.
pub fn chromosomes(seqs: &[SeqInfo], descs: &[String], min_len: Option<usize>) -> Vec<bool> {
    if let Some(m) = min_len {
        return seqs.iter().map(|s| s.len >= m).collect();
    }
    let named: Vec<bool> = descs
        .iter()
        .map(|d| {
            let d = d.to_ascii_lowercase();
            d.contains("chromosome") && !d.contains("unlocalized") && !d.contains("unplaced")
        })
        .collect();
    if named.iter().any(|&b| b) {
        return named;
    }
    let longest = seqs.iter().map(|s| s.len).max().unwrap_or(0);
    let m = (longest / 50).max(100_000);
    seqs.iter().map(|s| s.len >= m).collect()
}

/// Per-locus enrichment for a Hi-C call to reach medium confidence, and
/// the genome-wide rule when the held-out test cannot run (fewer than four
/// chromosomes).
pub const HIC_INFORMATIVE: f64 = 2.0;

/// Held-out clustering above random interior bins needed for Hi-C to be
/// informative. On a 26-genome ToL panel, holocentric genomes scored
/// -0.03 to 0.06 and genomes with known clustering 0.4 to 5.8.
pub const HIC_HELD_OUT_EXCESS: f64 = 0.3;

/// Above this share of held-out loci next to chromosome ends, clustering is
/// taken to come from telomeres rather than centromeres (two ducks: 36-42%).
pub const HIC_MAX_AT_ENDS: f64 = 0.35;

/// Whether Hi-C clustering points at centromeres, and why.
pub fn hic_informative(predicted: f64, held: &crate::hic::HeldOut) -> (bool, String) {
    if held.splits == 0 {
        let ok = predicted >= HIC_INFORMATIVE;
        return (ok, format!("held-out test not run (under 4 chromosomes); search O/E {predicted:.2}"));
    }
    let excess = held.enrichment - held.random;
    if excess < HIC_HELD_OUT_EXCESS {
        (false, format!("no clustering out of sample (excess {excess:.2})"))
    } else if held.at_ends >= HIC_MAX_AT_ENDS {
        (false, format!("clustering next to chromosome ends ({:.0}% of loci): telomeres", 100.0 * held.at_ends))
    } else {
        (true, format!("clustering out of sample (excess {excess:.2})"))
    }
}

/// Fewest k-mers chosen per split for a repeat family to be judged.
pub const REPEAT_MIN_CHOSEN: f64 = 50.0;
/// Least excess agreement out of sample (k-mers chosen on half the
/// chromosomes pick one place on the others, against other k-mers as
/// common). ToL and benchmark genomes: maize 0.33, einkorn 0.27, Juncus
/// 0.33, Geum 0.69, Ailanthus 0.82; Arabidopsis (satellite) 0.01.
pub const REPEAT_MIN_AGREEMENT: f64 = 0.15;
/// Above this share of agreed places at chromosome ends, the family is
/// subtelomeric (Pieris: 92%).
pub const REPEAT_MAX_AT_ENDS: f64 = 0.35;

/// Whether the genome has a centromeric repeat family, and why.
pub fn repeat_informative(r: &crate::repeats::RepeatResult) -> (bool, String) {
    let h = &r.held;
    if h.splits == 0 {
        return (false, "out-of-sample test not run (under 4 chromosomes)".into());
    }
    let excess = h.agree_carried - h.agree_carried_other;
    if h.n_chosen < REPEAT_MIN_CHOSEN {
        (false, format!("no concentrated repeat family ({:.0} k-mers per split)", h.n_chosen))
    } else if h.at_ends >= REPEAT_MAX_AT_ENDS {
        (false, format!("repeat family at chromosome ends ({:.0}% of places): subtelomeric", 100.0 * h.at_ends))
    } else if excess < REPEAT_MIN_AGREEMENT {
        (false, format!("concentrated k-mers do not agree on one place out of sample (excess {excess:.2})"))
    } else {
        (true, format!("one repeat family per chromosome out of sample (agreement excess {excess:.2}, {:.0} k-mers)", h.n_chosen))
    }
}

/// How close (bp) a satellite call must be to its chromosome's strongest
/// repeat peak for the two to count as the same centromere.
pub const REPEAT_SAT_TOL: usize = 2_000_000;

/// Calls from a centromeric repeat family, weighed against the satellite
/// calls. Without satellite calls (no satellite centromere, or a dispersed
/// satellite read as holocentric), the repeat family gives every
/// chromosome's call: its strongest peak, the others kept as candidates for
/// Hi-C to choose among (class "transposon"). With satellite calls, the
/// satellite stands if its loci sit at the repeat peaks on at least half
/// the chromosomes (maize: CentC inside the CRM clusters), and the repeat
/// family then only calls chromosomes the satellite missed; if they mostly
/// disagree, the family whose loci cluster more in Hi-C wins (`hic`:
/// satellite and repeat calls' O/E), or without Hi-C the repeat family,
/// whose one-locus-per-chromosome pattern was tested out of sample. A clade
/// prior of holocentricity is never overridden. Returns what was decided.
pub fn integrate_repeats(c: &mut Calls, peaks: &[Vec<crate::repeats::Peak>], informative: bool, hic: Option<(Option<f64>, Option<f64>)>) -> String {
    if !informative {
        return "satellite calls kept (no repeat family)".into();
    }
    if c.prior.is_some_and(|(p, _)| p.holocentric()) {
        return "holocentric prior kept".into();
    }
    let satellite = c.class == "satellite";
    let near = |l: &Locus, p: &crate::repeats::Peak| -> bool {
        let d = if l.end <= p.start { p.start - l.end } else { l.start.saturating_sub(p.end) };
        d <= REPEAT_SAT_TOL
    };
    let (mut both, mut agree) = (0, 0);
    for cc in &c.chroms {
        if let (Some(l), Some(p)) = (&cc.locus, peaks[cc.seq].first()) {
            both += 1;
            agree += usize::from(near(l, p));
        }
    }
    let (repeats_win, why) = if !satellite {
        (true, format!("repeat family called ({})", c.class))
    } else if agree * 2 >= both.max(1) {
        (false, format!("satellite and repeat loci agree on {agree}/{both} chromosomes"))
    } else if let Some((sat, rep)) = hic {
        let (s, r) = (sat.unwrap_or(0.0), rep.unwrap_or(0.0));
        (r > s, format!("satellite and repeat loci agree on {agree}/{both} chromosomes; Hi-C O/E satellite {s:.2}, repeats {r:.2}"))
    } else {
        (true, format!("satellite and repeat loci agree on {agree}/{both} chromosomes; repeat family chosen (tested out of sample)"))
    };
    let mut used = 0;
    for cc in c.chroms.iter_mut() {
        if !repeats_win && cc.locus.is_some() {
            continue;
        }
        let ps = &peaks[cc.seq];
        let Some(p) = ps.first() else {
            if repeats_win {
                cc.locus = None;
                cc.candidates.clear();
                cc.confidence = None;
                cc.source = "-";
                cc.note = "no repeat peak".into();
            }
            continue;
        };
        let cands: Vec<Locus> = ps.iter().map(|p| Locus { seq: cc.seq, start: p.start, end: p.end, sat_bp: 0, arrays: Vec::new() }).collect();
        let ratio = if p.second > 0.0 { p.weight / p.second } else { f64::INFINITY };
        cc.locus = Some(cands[0].clone());
        cc.alternatives = cands.len() - 1;
        cc.second_bp = 0;
        cc.candidates = cands;
        cc.confidence = Some(if ratio >= 3.0 { Confidence::Medium } else { Confidence::Low });
        cc.source = "repeats";
        cc.repeat = Some((ratio, p.kmers));
        cc.note = String::new();
        used += 1;
    }
    if repeats_win && used > 0 {
        c.class = "transposon (concentrated repeat family; no satellite centromere)".into();
        c.confidence = Confidence::Medium;
        c.centromeric.clear();
        c.holo_family = None;
        c.dispersed = false;
    }
    format!("{why}; {}", if repeats_win { "repeat calls" } else { "satellite calls, repeats fill gaps" })
}

/// Do the repeat calls cluster in Hi-C like centromeres? Their O/E over
/// random interior bins must be at least half Hi-C's own held-out excess.
/// Einkorn 4.5 of 5.7, Geum 4.0 of 2.4, Plecotus 0.45 of 0.75 pass; in
/// Eisenia (satellite centromeres) the repeat loci barely cluster (0.12
/// of 3.5), so Hi-C, not the repeat family, fills the gaps there.
pub fn repeat_calls_cluster(repeat_oe: Option<f64>, held: &crate::hic::HeldOut) -> bool {
    let Some(r) = repeat_oe else { return false };
    let excess = held.enrichment - held.random;
    excess > 0.0 && r - held.random >= 0.5 * excess
}

/// How close (bp) Hi-C's peak must be to a repeat locus to confirm it:
/// repeat loci are megabases wide already, unlike satellite array cores.
pub fn repeat_hic_tol(bin: usize) -> usize {
    (2 * bin).max(2_000_000)
}

/// Folds Hi-C evidence into the calls. `pred[i]`: Hi-C-only centromere
/// (start, end, O/E) for chromosome i (in `c.chroms` order); `tol`: how far
/// (bp) a call may sit from the Hi-C peak and still agree (array cores map
/// poorly, so the peak sits on their flanks).
pub fn integrate_hic(c: &mut Calls, pred: &[Option<(usize, usize, f64)>], informative: bool, tol: usize, rtol: usize, repeats_cluster: bool) {
    if !informative || c.class.starts_with("holocentric") {
        return;
    }
    let dist = |l: &Locus, s: usize, e: usize| -> usize {
        if e <= l.start {
            l.start - e
        } else if s >= l.end {
            s - l.end
        } else {
            0
        }
    };
    let satellite = c.class == "satellite";
    let repeats = c.class.starts_with("transposon");
    for (cc, p) in c.chroms.iter_mut().zip(pred) {
        let Some((ps, pe, oe)) = *p else { continue };
        cc.hic_peak = Some((ps, pe));
        if satellite || repeats {
            // Hi-C confirms or chooses among repeat candidates; the repeat
            // locus stays the call (on Geum and Ailanthus it fits the
            // centromere better than the Hi-C peak, which sits on its flank)
            let from_repeats = cc.source == "repeats";
            let hic_locus = Locus { seq: cc.seq, start: ps, end: pe, sat_bp: 0, arrays: Vec::new() };
            let tol = if from_repeats { rtol } else { tol };
            match &cc.locus {
                Some(l) if dist(l, ps, pe) <= tol => {
                    if from_repeats {
                        cc.source = "repeats+hic";
                        cc.confidence = Some(Confidence::High);
                    } else {
                        cc.source = "satellite+hic";
                        cc.confidence = cc.confidence.map(|x| if x == Confidence::Low { Confidence::Medium } else { Confidence::High });
                    }
                }
                Some(_) => {
                    if let Some(alt) = cc.candidates.iter().skip(1).find(|l| dist(l, ps, pe) <= tol).cloned() {
                        if from_repeats {
                            cc.note = "Hi-C chose another repeat candidate".into();
                            cc.locus = Some(alt);
                            cc.source = "repeats+hic";
                        } else {
                            cc.locus = Some(alt);
                            cc.source = "satellite+hic";
                            cc.note = "Hi-C chose a smaller satellite locus".into();
                        }
                        cc.confidence = Some(Confidence::Medium);
                    } else if from_repeats && !repeats_cluster {
                        // the repeat loci do not cluster: Hi-C calls
                        cc.note = format!("repeat locus {}-{} does not cluster in Hi-C", cc.locus.as_ref().map_or(0, |l| l.start), cc.locus.as_ref().map_or(0, |l| l.end));
                        cc.locus = Some(hic_locus);
                        cc.source = "hic";
                        cc.confidence = Some(if oe >= HIC_INFORMATIVE { Confidence::Medium } else { Confidence::Low });
                    } else {
                        cc.confidence = Some(Confidence::Low);
                        cc.note = "Hi-C peak elsewhere".into();
                    }
                }
                None => {
                    cc.locus = Some(hic_locus);
                    cc.source = "hic";
                    cc.confidence = Some(if oe >= HIC_INFORMATIVE { Confidence::Medium } else { Confidence::Low });
                }
            }
        } else {
            cc.locus = Some(Locus { seq: cc.seq, start: ps, end: pe, sat_bp: 0, arrays: Vec::new() });
            cc.source = "hic";
            cc.confidence = Some(if oe >= HIC_INFORMATIVE { Confidence::Medium } else { Confidence::Low });
        }
    }
    if !satellite && !repeats {
        c.class = "hic (centromere clustering; no satellite centromere)".into();
        c.confidence = Confidence::Medium;
    } else {
        // Hi-C confirming most calls makes the genome's class certain
        let called = c.chroms.iter().filter(|x| x.locus.is_some()).count();
        let confirmed = c.chroms.iter().filter(|x| x.source.ends_with("+hic")).count();
        if called > 0 && confirmed * 4 >= called * 3 {
            c.confidence = Confidence::High;
        }
    }
}

/// Least genome-wide CpG methylation for 5mC to be weighed: insects and
/// many other invertebrates methylate few CpGs.
pub const METH_MIN_GENOME: f64 = 0.10;
/// Fewest calls per 5 kb bin (median over the chromosomes).
pub const METH_MIN_BIN_CALLS: u64 = 5;
/// A locus at least this much less methylated than its flanks counts as
/// hypomethylated (donkey: centromeric arrays' median step 0.07, other
/// arrays' -0.05).
pub const METH_MIN_STEP: f64 = 0.05;
/// How much more hypomethylated another candidate must be to replace a call.
pub const METH_MARGIN: f64 = 0.05;
/// Least excess over chance with which methylation must pick the call on
/// chromosomes whose call is certain without it.
pub const METH_MIN_AGREEMENT: f64 = 0.25;
/// Fewest such chromosomes for that test.
pub const METH_MIN_TESTED: usize = 3;

/// Methylation checked against the calls that are certain without it.
#[derive(Clone, Copy, Debug, Default)]
pub struct MethCheck {
    pub genome_mean: f64,
    pub median_bin_calls: u64,
    /// chromosomes whose call is the largest satellite locus with high
    /// confidence (and Hi-C agreeing, if given) and that have at least two
    /// scored candidates
    pub tested: usize,
    /// of those, where the call is the most hypomethylated candidate
    pub agree: usize,
    /// agreement expected by chance (mean of 1 / scored candidates)
    pub chance: f64,
}

/// The candidate a call is, if it is one.
fn call_index(cc: &ChromCall) -> Option<usize> {
    let l = cc.locus.as_ref()?;
    cc.candidates.iter().position(|x| x.start == l.start && x.end == l.end)
}

/// The scored candidate with the largest step, and how many were scored.
fn best_step(steps: &[Option<crate::meth::LocusMeth>]) -> Option<(usize, usize)> {
    let scored = steps.iter().filter(|s| s.is_some()).count();
    steps.iter().enumerate().filter_map(|(i, s)| s.map(|v| (i, v.step))).max_by(|a, b| a.1.total_cmp(&b.1)).map(|(i, _)| (i, scored))
}

/// Tests methylation on the chromosomes whose call is certain without it.
/// `steps[i][j]`: methylation of `c.chroms[i].candidates[j]` (None: too few calls).
pub fn meth_check(c: &Calls, steps: &[Vec<Option<crate::meth::LocusMeth>>], genome_mean: f64, median_bin_calls: u64) -> MethCheck {
    let mut m = MethCheck { genome_mean, median_bin_calls, ..Default::default() };
    if c.class != "satellite" {
        return m;
    }
    let mut chance = 0.0;
    for (cc, st) in c.chroms.iter().zip(steps) {
        let certain = cc.confidence == Some(Confidence::High) && call_index(cc) == Some(0) && matches!(cc.source, "satellite" | "satellite+hic");
        if let (true, Some((best, scored))) = (certain, best_step(st))
            && scored >= 2
            && st[0].is_some()
        {
            m.tested += 1;
            m.agree += usize::from(best == 0);
            chance += 1.0 / scored as f64;
        }
    }
    m.chance = if m.tested > 0 { chance / m.tested as f64 } else { 0.0 };
    m
}

/// Whether methylation can be trusted to choose among satellite loci, and why.
pub fn meth_informative(m: &MethCheck) -> (bool, String) {
    let rate = if m.tested > 0 { m.agree as f64 / m.tested as f64 } else { 0.0 };
    if m.median_bin_calls < METH_MIN_BIN_CALLS {
        (false, format!("too few calls ({} per 5 kb bin)", m.median_bin_calls))
    } else if m.genome_mean.is_nan() || m.genome_mean < METH_MIN_GENOME {
        (false, format!("little CpG methylation (genome mean {:.3})", m.genome_mean))
    } else if m.tested < METH_MIN_TESTED {
        (false, format!("not testable: {} chromosomes with a certain call among several scored candidates", m.tested))
    } else if rate - m.chance < METH_MIN_AGREEMENT {
        (false, format!("does not pick the certain calls ({}/{}, chance {:.2})", m.agree, m.tested, m.chance))
    } else {
        (true, format!("picks the certain calls on {}/{} chromosomes (chance {:.2})", m.agree, m.tested, m.chance))
    }
}

/// Folds methylation into satellite calls (`steps` as for [`meth_check`]).
/// Where satellite size alone made the call (source "satellite"), the
/// candidate with the largest step replaces it if that step is at least
/// [`METH_MIN_STEP`], exceeds the call's by [`METH_MARGIN`], and the
/// candidate is also less methylated inside: both measures must agree when
/// methylation goes against size (on the donkey, a subtelomeric locus with
/// unusually methylated flanks had the larger step but not the lower
/// methylation). Where Hi-C chose a smaller
/// locus over the largest, methylation siding with the largest by the
/// margin restores it (two lines of evidence against one). Calls that
/// satellite size and Hi-C agree on are never moved. Agreement adds
/// "+meth" to the source. Returns what was decided per chromosome.
pub fn integrate_meth(c: &mut Calls, steps: &[Vec<Option<crate::meth::LocusMeth>>], informative: bool) -> Vec<&'static str> {
    let mut out = vec!["-"; c.chroms.len()];
    if c.class != "satellite" {
        return out;
    }
    for ((cc, st), dec) in c.chroms.iter_mut().zip(steps).zip(out.iter_mut()) {
        let (Some(cur), Some((best, scored))) = (call_index(cc), best_step(st)) else { continue };
        let (cm, bm) = (st[cur], st[best]);
        let (cs, bs) = (cm.map(|x| x.step), bm.map_or(f64::NAN, |x| x.step));
        let hypo = bs >= METH_MIN_STEP;
        if best == cur || cs.is_some_and(|x| (bs - x).abs() < 1e-12) {
            *dec = if hypo { "agrees" } else { "not hypomethylated" };
            if hypo && informative {
                match cc.source {
                    "satellite" => {
                        cc.source = "satellite+meth";
                        if scored >= 2 && cc.confidence == Some(Confidence::Low) {
                            cc.confidence = Some(Confidence::Medium);
                        }
                    }
                    "satellite+hic" => cc.source = "satellite+hic+meth",
                    _ => {}
                }
            }
            continue;
        }
        let margin = cs.is_some_and(|x| bs - x >= METH_MARGIN);
        let lower = matches!((cm, bm), (Some(x), Some(y)) if y.inside < x.inside);
        *dec = "disagrees";
        if !informative || !hypo || !margin {
            continue;
        }
        let why = format!(
            "step {bs:.2} against {:.2}, inside {:.2} against {:.2}",
            cs.unwrap_or(f64::NAN),
            bm.map_or(f64::NAN, |x| x.inside),
            cm.map_or(f64::NAN, |x| x.inside)
        );
        match cc.source {
            "satellite" if lower => {
                cc.locus = Some(cc.candidates[best].clone());
                cc.source = "satellite+meth";
                cc.confidence = Some(Confidence::Low);
                cc.note = format!("methylation chose another satellite locus ({why})");
                *dec = "chose";
            }
            "satellite+hic" if cur != 0 && best == 0 => {
                cc.locus = Some(cc.candidates[0].clone());
                cc.source = "satellite+meth";
                cc.confidence = Some(Confidence::Medium);
                cc.note = format!("methylation sides with the largest satellite locus against Hi-C ({why})");
                *dec = "restored";
            }
            _ => {}
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn locus(start: usize, end: usize) -> Locus {
        Locus { seq: 0, start, end, sat_bp: end - start, arrays: Vec::new() }
    }

    fn chrom(cands: &[(usize, usize)], call: usize, source: &'static str, conf: Confidence) -> ChromCall {
        let candidates: Vec<Locus> = cands.iter().map(|&(a, b)| locus(a, b)).collect();
        ChromCall {
            seq: 0,
            locus: Some(candidates[call].clone()),
            confidence: Some(conf),
            alternatives: candidates.len() - 1,
            second_bp: 0,
            candidates,
            source,
            repeat: None,
            hic_peak: None,
            note: String::new(),
        }
    }

    /// A locus scored with flanks at 0.6.
    fn lm(step: f64) -> Option<crate::meth::LocusMeth> {
        Some(crate::meth::LocusMeth { inside: 0.6 - step, flank: 0.6, step, calls: 1000 })
    }

    fn calls(chroms: Vec<ChromCall>) -> Calls {
        Calls { class: "satellite".into(), confidence: Confidence::High, prior: None, features: Vec::new(), centromeric: Vec::new(), related: Vec::new(), holo_family: None, interior: None, dispersed: false, caps: None, chroms }
    }

    fn fam(family: usize, score: f64, at_ends: f64) -> FamilyFeatures {
        FamilyFeatures { family, score, at_ends, carrying: 20, chromosomes: 25, ..Default::default() }
    }

    #[test]
    fn ends_of_chromosomes() {
        let mb = 1_000_000;
        assert!(at_end(10_000, 3 * mb, 100 * mb));
        assert!(at_end(50 * mb, 99_500_000, 100 * mb));
        assert!(!at_end(mb, 99 * mb, 100 * mb));
        // 5% of a short chromosome
        assert!(at_end(100_000, 200_000, 4 * mb));
        assert!(!at_end(250_000, 3_700_000, 4 * mb));
    }

    /// A family with its largest locus at `tops` (one per chromosome 0, 1,
    /// ...) and further major loci.
    fn placed(family: usize, score: f64, at_ends: f64, tops: &[(usize, usize)], more: &[(usize, usize, usize)]) -> FamilyFeatures {
        let top_loci: Vec<_> = tops.iter().enumerate().map(|(q, &(s, e))| (q, s, e)).collect();
        let mut major_loci = top_loci.clone();
        major_loci.extend_from_slice(more);
        FamilyFeatures { top_loci, major_loci, carrying: tops.len(), ..fam(family, score, at_ends) }
    }

    fn set_aside(c: &Caps) -> Vec<usize> {
        c.caps.iter().filter(|c| c.set_aside).map(|c| c.family).collect()
    }

    #[test]
    fn dispersion_of_a_typical_chromosome() {
        assert_eq!(dispersion(1.0), 1.0);
        assert_eq!(dispersion(3.0), 1.0);
        assert_eq!(dispersion(6.0), 0.5);
        // orangutan alpha satellite: mean 10.3 loci per chromosome, median 3
        assert!(dispersion(10.3) < 0.3);
    }

    #[test]
    fn region_pick_prefers_the_better_family_nearby() {
        let mb = 1_000_000;
        // a large locus of a weaker family (pericentromeric), a small one of
        // the best family 1 Mb away (centromeric), and a locus of an even
        // better family 40 Mb away (outside the region)
        let ls = vec![locus(10 * mb, 15 * mb), locus(50 * mb, 51 * mb), locus(9 * mb - 200_000, 9 * mb)];
        assert_eq!(region_pick(&ls, &[0.6, 0.95, 0.9]), 2);
        // the region chains across loci: 15 -> 16 Mb, 16.5 -> 18 Mb
        let ls = vec![locus(10 * mb, 15 * mb), locus(16 * mb, 16 * mb + 500_000), locus(18 * mb, 18 * mb + 200_000)];
        assert_eq!(region_pick(&ls, &[0.6, 0.5, 0.9]), 2);
        // a gap over REGION_GAP breaks the region
        let ls = vec![locus(10 * mb, 15 * mb), locus(17 * mb + 1, 17 * mb + 200_000)];
        assert_eq!(region_pick(&ls, &[0.6, 0.9]), 0);
        // equal scores keep the largest; one locus is the call
        let ls = vec![locus(10 * mb, 15 * mb), locus(16 * mb, 16 * mb + 500_000)];
        assert_eq!(region_pick(&ls, &[0.8, 0.8]), 0);
        assert_eq!(region_pick(&ls[..1], &[0.8]), 0);
        // minor loci (< MAJOR) are never picked and do not bridge a gap
        let ls = vec![locus(10 * mb, 10 * mb + 200_000), locus(11 * mb, 11 * mb + 1_000)];
        assert_eq!(region_pick(&ls, &[0.3, 0.9]), 0);
        let ls = vec![locus(10 * mb, 10 * mb + 200_000), locus(13 * mb, 13 * mb + 50_000), locus(11 * mb, 11 * mb + 1_000)];
        assert_eq!(region_pick(&ls, &[0.3, 0.9, 0.3]), 0);
    }

    #[test]
    fn caps_set_aside_unless_alone() {
        let mb = 1_000_000;
        // chimpanzee: alpha 0.91 mid-chromosome, StSat 0.74 at the ends (tens
        // of Mb from the alpha), a minor cap family below 0.25 left alone
        let mut f = vec![
            placed(0, 0.74, 0.74, &[(0, mb / 2), (99 * mb, 100 * mb)], &[]),
            placed(1, 0.91, 0.0, &[(40 * mb, 43 * mb), (50 * mb, 52 * mb)], &[]),
            fam(2, 0.21, 0.75),
        ];
        let c = set_aside_caps(&mut f);
        assert_eq!(c.caps.len(), 1);
        assert_eq!((c.caps[0].abutting, c.caps[0].chroms, set_aside(&c), c.alone), (0, 2, vec![0], false));
        assert_eq!(f[0].excluded, Some("subterminal caps"));
        assert_eq!((f[1].excluded, f[2].excluded), (None, None));
        // telocentric: the only satellite family is at the ends: kept
        let mut t = vec![placed(0, 0.8, 0.95, &[(0, mb / 2)], &[]), fam(1, 0.1, 0.0)];
        let c = set_aside_caps(&mut t);
        assert!(c.alone && set_aside(&c).is_empty());
        assert_eq!(t[0].excluded, None);
        // an excluded family does not count as the other satellite
        let mut m = vec![fam(0, 0.6, 0.9), FamilyFeatures { excluded: Some("microsatellite"), ..fam(1, 0.9, 0.0) }];
        let c = set_aside_caps(&mut m);
        assert!(c.alone && set_aside(&c).is_empty());
    }

    #[test]
    fn caps_next_to_another_satellite_kept() {
        let mb = 1_000_000;
        // mouse: the minor satellite (cap) ends where the major satellite
        // starts, or within ABUT_GAP of one of its major loci
        let minor = [(30_000, 800_000), (30_000, 600_000), (40_000, 500_000), (20_000, 700_000)];
        let major_tops = [(800_000, 9 * mb), (3 * mb, 9 * mb), (2 * mb, 12 * mb), (5 * mb, 8 * mb)];
        let side = [(1, 600_000 + ABUT_GAP, 2 * mb), (2, 500_000 + ABUT_GAP + 1, 900_000)];
        let mut f = vec![placed(0, 0.82, 0.88, &minor, &[]), placed(1, 0.49, 0.42, &major_tops, &side)];
        let c = set_aside_caps(&mut f);
        // chromosomes 0 (touching) and 1 (exactly ABUT_GAP) abut; 2 is 1 bp too far, 3 far
        assert_eq!((c.caps[0].abutting, c.caps[0].chroms, c.caps[0].neighbours.clone()), (2, 4, vec![1]));
        assert!(set_aside(&c).is_empty() && !c.alone);
        assert_eq!(f[0].excluded, None);
        // next to another satellite on 1 of 4 chromosomes only: set aside
        let mut g = vec![placed(0, 0.82, 0.88, &minor, &[]), placed(1, 0.49, 0.42, &major_tops[..1], &[(1, 50 * mb, 51 * mb)])];
        let c = set_aside_caps(&mut g);
        assert_eq!((c.caps[0].abutting, set_aside(&c)), (1, vec![0]));
        assert_eq!(g[0].excluded, Some("subterminal caps"));
        // a neighbouring cap does not count: two caps side by side with an
        // interior satellite elsewhere are both set aside
        let mut h = vec![
            placed(0, 0.82, 0.88, &minor, &[]),
            placed(1, 0.6, 0.9, &[(800_000, 2 * mb)], &[]),
            placed(2, 0.5, 0.0, &[(40 * mb, 41 * mb)], &[]),
        ];
        let c = set_aside_caps(&mut h);
        assert_eq!(set_aside(&c), vec![0, 1]);
    }

    #[test]
    fn meth_chooses_restores_and_keeps() {
        let two = [(0, 100), (500, 600)];
        let mut c = calls(vec![
            chrom(&two, 0, "satellite", Confidence::Low),     // methylation prefers 1: chosen
            chrom(&two, 1, "satellite+hic", Confidence::Medium), // Hi-C chose the smaller; methylation the largest: restored
            chrom(&two, 0, "satellite+hic", Confidence::High),   // certain: never moved
            chrom(&two, 0, "satellite", Confidence::Low),     // within the margin: kept
            chrom(&two, 0, "satellite", Confidence::Low),     // agrees: confirmed
        ]);
        let steps = vec![
            vec![lm(0.01), lm(0.12)],
            vec![lm(0.15), lm(0.02)],
            vec![lm(0.01), lm(0.30)],
            vec![lm(0.04), lm(0.08)],
            vec![lm(0.10), lm(0.02)],
            // larger step but more methylated inside (flanks unusually high): kept
            vec![lm(0.10), Some(crate::meth::LocusMeth { inside: 0.58, flank: 0.78, step: 0.20, calls: 1000 })],
        ];
        c.chroms.push(chrom(&two, 0, "satellite", Confidence::Low));
        let d = integrate_meth(&mut c, &steps, true);
        assert_eq!(d, vec!["chose", "restored", "disagrees", "disagrees", "agrees", "disagrees"]);
        assert_eq!(c.chroms[5].locus.as_ref().unwrap().start, 0);
        assert_eq!(c.chroms[0].locus.as_ref().unwrap().start, 500);
        assert_eq!(c.chroms[0].source, "satellite+meth");
        assert_eq!(c.chroms[1].locus.as_ref().unwrap().start, 0);
        assert_eq!(c.chroms[2].locus.as_ref().unwrap().start, 0);
        assert_eq!(c.chroms[2].source, "satellite+hic");
        assert_eq!(c.chroms[3].locus.as_ref().unwrap().start, 0);
        assert_eq!(c.chroms[4].source, "satellite+meth");
        assert_eq!(c.chroms[4].confidence, Some(Confidence::Medium));
        // not informative: decisions reported, nothing changed
        let mut c2 = calls(vec![chrom(&two, 0, "satellite", Confidence::Low)]);
        assert_eq!(integrate_meth(&mut c2, &steps[..1], false), vec!["disagrees"]);
        assert_eq!(c2.chroms[0].locus.as_ref().unwrap().start, 0);
        assert_eq!(c2.chroms[0].source, "satellite");
    }

    #[test]
    fn meth_informative_from_certain_calls() {
        let three = [(0, 100), (500, 600), (900, 1000)];
        let ch: Vec<ChromCall> = (0..4).map(|_| chrom(&three, 0, "satellite+hic", Confidence::High)).collect();
        let c = calls(ch);
        let good: Vec<Vec<Option<crate::meth::LocusMeth>>> = (0..4).map(|i| vec![lm(0.1), lm(if i == 3 { 0.2 } else { 0.0 }), None]).collect();
        let m = meth_check(&c, &good, 0.6, 50);
        assert_eq!((m.tested, m.agree), (4, 3));
        assert!((m.chance - 0.5).abs() < 1e-9);
        assert!(meth_informative(&m).0);
        let bad: Vec<Vec<Option<crate::meth::LocusMeth>>> = (0..4).map(|i| vec![lm(0.1), lm(if i < 2 { 0.2 } else { 0.0 }), None]).collect();
        assert!(!meth_informative(&meth_check(&c, &bad, 0.6, 50)).0);
        assert!(!meth_informative(&meth_check(&c, &good, 0.02, 50)).0, "insect-like methylation");
        assert!(!meth_informative(&meth_check(&c, &good, 0.6, 2)).0, "too thin");
    }

    #[test]
    fn clade_prior() {
        assert_eq!(prior_for("Eukaryota; Metazoa; Arthropoda; Insecta; Lepidoptera; Pieridae").unwrap().0, Prior::HolocentricNoCenh3);
        assert_eq!(prior_for("Viridiplantae;Poales;Juncaceae;Juncus").unwrap().0, Prior::Monocentric);
        assert_eq!(prior_for("Viridiplantae;Poales;Juncaceae;Luzula").unwrap().0, Prior::HolocentricCenh3);
        assert!(prior_for("Eukaryota;Metazoa;Chordata;Mammalia").is_none());
    }

    #[test]
    fn telomere_families() {
        let enc = mmsat::seq::encode;
        assert!(telomeric(&enc(b"TTTAGGG")));
        assert!(telomeric(&enc(b"CCCTAACCCTAA")));
        assert!(telomeric(&enc(b"TTAGGTTAGGTTAGG")));
        assert!(!telomeric(&enc(b"AAAACACTAACCAACCTTCTTCTTGCTTCTCAAAGCTTTCATGGTGTAGCCAAAG")));
    }

    #[test]
    fn related_families_share_kmers() {
        let enc = mmsat::seq::encode;
        // Sumatran orangutan alpha satellite (F1, 171 bp) and its half-period F6
        // (82 bp), consensus sequences from cdet 0.4.0 on mPonAbe1
        let f1 = enc(b"AAAAACTAGACAGAAGCATTCTCAGAAACTTCTTTGTGATGTGTGCATTCAACTCACAGAGTTGAACCTTCCTTTTGATAGAGCAGTTTTGAAACACTCTTTTTGTAGAATCTGCAAGTGTATATTTGGAGCGCTTTGAGGCCTATGGTGGAAAAGGAAATATCTTCACAT");
        let f6 = enc(b"AAAAACTAGACAGAAGCATTCTCAGAAACTTCTTTGTGATGAGTGCATTCAGCCTATGCTGGAAAAGGAAATATCTTCACAT");
        assert!(kmer_share(&f6, &f1) >= RELATED_SHARE);
        // either strand, any rotation
        let rc = mmsat::seq::revcomp(&f6);
        let rot: Vec<u8> = rc[30..].iter().chain(&rc[..30]).copied().collect();
        assert!((kmer_share(&rot, &f1) - kmer_share(&f6, &f1)).abs() < 1e-9);
        // an unrelated satellite: the mouse minor satellite (GenBank X14462.1)
        let minor = enc(b"GGAAAATGATAAAAACCTACACTGTAGAACATATTAGATGAGTGAGTTACACTGAAAAACACATTCGTTGGAAACCGGCATTGTAGAACAGTGTATATCAATGAGTTACAATTAGAAACAT");
        assert!(kmer_share(&minor, &f1) < 0.1);
        assert_eq!(kmer_share(&enc(b"ACGT"), &f1), 0.0);
    }

    fn arr(family: usize, start: usize, end: usize) -> Array {
        Array {
            seq: 0,
            start,
            end,
            consensus: Vec::new(),
            consensus_family: Vec::new(),
            hor_unit: None,
            period_est: mmsat::period::PeriodEst { top: 171, fund: 171, mult: 1, top_count: 1, n: 1 },
            copies: Vec::new(),
            summary: None,
            score: 0.0,
            family,
            strand: true,
            hor: None,
            gc: 0.4,
            detector: Default::default(),
            stats: None,
        }
    }

    #[test]
    fn related_arrays_attach_but_never_bridge() {
        // families 0 and 3 centromeric, 1 related to 0, 4 related to 3, 2 unrelated
        let a = vec![
            arr(0, 1_000_000, 2_000_000),
            arr(1, 2_050_000, 3_000_000), // 50 kb away: joins
            arr(0, 3_150_000, 3_200_000), // 150 kb from the related array: its own locus
            arr(1, 5_000_000, 6_000_000), // far from any locus: dropped
            arr(2, 1_000_000, 9_000_000), // unrelated: never joins
            arr(3, 7_000_000, 7_500_000),
            arr(1, 7_520_000, 7_600_000), // beside family 3's locus, not its own: dropped
            arr(4, 6_950_000, 6_990_000), // beside its own family's locus: joins
        ];
        let per = call_loci(&a, &[0, 3], &[(1, 0), (4, 3)], 1);
        let got: Vec<(usize, usize, usize, usize)> = per[0].iter().map(|l| (l.start, l.end, l.sat_bp, l.arrays[0])).collect();
        assert_eq!(got, vec![(1_000_000, 3_000_000, 1_950_000, 0), (3_150_000, 3_200_000, 50_000, 2), (6_950_000, 7_500_000, 540_000, 5)]);
        // without related families: the 0.4.0 loci
        let plain = call_loci(&a, &[0, 3], &[], 1);
        assert_eq!(plain[0].len(), 3);
        assert_eq!((plain[0][0].start, plain[0][0].end), (1_000_000, 2_000_000));
    }

    #[test]
    fn subterminal_zones_and_interior_loci() {
        let mb = 1_000_000;
        assert!(subterminal(0, 10, 100 * mb));
        assert!(subterminal(4_900_000, 6 * mb, 100 * mb));
        assert!(!subterminal(5 * mb, 6 * mb, 100 * mb));
        assert!(!subterminal(90 * mb, 95 * mb, 100 * mb));
        assert!(subterminal(90 * mb, 95_000_001, 100 * mb));
        // family 0 on one 100 Mb chromosome: blocks in both 5 Mb end zones,
        // three major loci inside, one minor locus inside; family 1 elsewhere
        let a = vec![
            arr(0, 100_000, 3 * mb),
            arr(0, 20 * mb, 20 * mb + 50_000),
            arr(0, 40 * mb, 40 * mb + 30_000),
            arr(0, 60 * mb, 60 * mb + 20_000),
            arr(0, 70 * mb, 70 * mb + 5_000),
            arr(0, 97 * mb, 99 * mb),
            arr(1, 50 * mb, 51 * mb),
        ];
        let seqs = vec![SeqInfo { name: "c".into(), len: 100 * mb }];
        assert_eq!(interior_loci(&a, &seqs, &[true], 0), 3.0);
        assert_eq!(interior_loci(&a, &seqs, &[true], 1), 1.0);
        assert_eq!(interior_loci(&a, &seqs, &[false], 0), 0.0);
        assert_eq!(interior_loci(&a, &seqs, &[true], 2), 0.0);
    }
}

/// A holocentric family's arrays on one chromosome.
pub struct HoloChrom {
    pub arrays: usize,
    pub bp: usize,
    /// first array start and last array end
    pub first: usize,
    pub last: usize,
}

/// The arrays of `family` on each sequence.
pub fn holo_chroms(r: &Report, family: usize, nseq: usize) -> Vec<Option<HoloChrom>> {
    let mut v: Vec<Option<HoloChrom>> = (0..nseq).map(|_| None).collect();
    for a in r.arrays.iter().filter(|a| a.family == family) {
        let h = v[a.seq].get_or_insert(HoloChrom { arrays: 0, bp: 0, first: usize::MAX, last: 0 });
        h.arrays += 1;
        h.bp += a.len();
        h.first = h.first.min(a.start);
        h.last = h.last.max(a.end);
    }
    v
}
