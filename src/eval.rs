//! `cdet eval`: score arrays or centromere calls against truth intervals
//! (BED6 + kind column, as in bench/truth).

use anyhow::{Context, Result, bail};
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::Path;

struct Truth {
    chrom: String,
    start: usize,
    end: usize,
    name: String,
    kind: String,
}

fn read_truth(p: &Path) -> Result<Vec<Truth>> {
    let text = fs::read_to_string(p).with_context(|| format!("reading {}", p.display()))?;
    text.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 7 {
                bail!("truth line needs 7 columns (BED6 + kind): {l}");
            }
            Ok(Truth {
                chrom: f[0].into(),
                start: f[1].parse()?,
                end: f[2].parse()?,
                name: f[3].into(),
                kind: f[6].into(),
            })
        })
        .collect()
}

/// TSV rows without '#' lines.
fn rows(p: &Path) -> Result<Vec<Vec<String>>> {
    let text = fs::read_to_string(p).with_context(|| format!("reading {}", p.display()))?;
    Ok(text
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| l.split('\t').map(String::from).collect())
        .collect())
}

fn ov(a: usize, b: usize, c: usize, d: usize) -> usize {
    b.min(d).saturating_sub(a.max(c))
}

/// Array recall per truth interval for one family (auto: the family covering
/// most truth bp), and the family's precision against `prec_kinds`.
pub fn arrays(truth: &Path, arrays: &Path, kinds: &[String], family: &str, prec_kinds: &[String], verbose: bool) -> Result<()> {
    let t: Vec<Truth> = read_truth(truth)?;
    let tr: Vec<&Truth> = t.iter().filter(|x| kinds.contains(&x.kind)).collect();
    if tr.is_empty() {
        bail!("no truth intervals of kind {}", kinds.join(","));
    }
    let a = rows(arrays)?;
    let mut by: HashMap<&str, Vec<(usize, usize, &Vec<String>)>> = HashMap::new();
    for r in &a {
        by.entry(r[0].as_str()).or_default().push((r[1].parse()?, r[2].parse()?, r));
    }
    let fam = if family == "auto" {
        let mut c: BTreeMap<&str, usize> = BTreeMap::new();
        for x in &tr {
            for (s, e, r) in by.get(x.chrom.as_str()).into_iter().flatten() {
                *c.entry(r[5].as_str()).or_default() += ov(x.start, x.end, *s, *e);
            }
        }
        c.into_iter().max_by_key(|x| x.1).map(|x| x.0.to_string()).unwrap_or_else(|| "-".into())
    } else {
        family.to_string()
    };
    let (mut tot, mut cov, mut hor) = (0usize, 0usize, 0usize);
    for x in &tr {
        let hits: Vec<_> = by
            .get(x.chrom.as_str())
            .into_iter()
            .flatten()
            .filter(|(s, e, r)| r[5] == fam && ov(x.start, x.end, *s, *e) > 0)
            .collect();
        let f: usize = hits.iter().map(|(s, e, _)| ov(x.start, x.end, *s, *e)).sum();
        let h: usize = hits.iter().filter(|(_, _, r)| r[12] != "0").map(|(s, e, _)| ov(x.start, x.end, *s, *e)).sum();
        let len = x.end - x.start;
        tot += len;
        cov += f;
        hor += h;
        if verbose {
            println!(
                "interval\t{}\t{}\t{}\t{}\t{len}\t{:.3}\t{:.3}",
                x.chrom,
                x.start,
                x.end,
                x.name,
                f as f64 / len as f64,
                h as f64 / len as f64
            );
        }
    }
    let pk: &[String] = if prec_kinds.is_empty() { kinds } else { prec_kinds };
    let mut pt: HashMap<&str, Vec<(usize, usize)>> = HashMap::new();
    for x in t.iter().filter(|x| pk.contains(&x.kind)) {
        pt.entry(x.chrom.as_str()).or_default().push((x.start, x.end));
    }
    let (mut fbp, mut inside) = (0usize, 0usize);
    for r in a.iter().filter(|r| r[5] == fam) {
        let (s, e): (usize, usize) = (r[1].parse()?, r[2].parse()?);
        fbp += e - s;
        inside += pt.get(r[0].as_str()).into_iter().flatten().map(|&(x, y)| ov(s, e, x, y)).sum::<usize>();
    }
    println!("#arrays\tkinds\tfamily\tintervals\ttruth_bp\trecall_bp\thor_bp\tfamily_bp\tprecision");
    println!(
        "arrays\t{}\t{fam}\t{}\t{tot}\t{:.4}\t{:.4}\t{fbp}\t{:.4}",
        kinds.join(","),
        tr.len(),
        cov as f64 / tot.max(1) as f64,
        hor as f64 / tot.max(1) as f64,
        if fbp > 0 { inside as f64 / fbp as f64 } else { 0.0 }
    );
    Ok(())
}

/// Per chromosome with truth: hit (call overlaps truth), within `tol`, bp
/// Jaccard against the union of truth intervals.
pub fn calls(truth: &Path, calls: &Path, kinds: &[String], tol: usize, verbose: bool) -> Result<()> {
    let t = read_truth(truth)?;
    let mut tr: BTreeMap<&str, Vec<(usize, usize)>> = BTreeMap::new();
    for x in t.iter().filter(|x| kinds.contains(&x.kind)) {
        tr.entry(x.chrom.as_str()).or_default().push((x.start, x.end));
    }
    if tr.is_empty() {
        bail!("no truth intervals of kind {}", kinds.join(","));
    }
    let c: HashMap<String, Vec<String>> = rows(calls)?.into_iter().map(|r| (r[0].clone(), r)).collect();
    let (mut n, mut hits, mut near, mut jsum) = (0usize, 0usize, 0usize, 0f64);
    for (chrom, iv) in &tr {
        n += 1;
        let call = c.get(*chrom).filter(|r| r[2] == "centromere");
        let Some(r) = call else {
            if verbose {
                println!("chrom\t{chrom}\tmiss\tno call");
            }
            continue;
        };
        let (s, e): (usize, usize) = (r[3].parse()?, r[4].parse()?);
        let o: usize = iv.iter().map(|&(a, b)| ov(s, e, a, b)).sum();
        let tbp: usize = iv.iter().map(|&(a, b)| b - a).sum();
        let j = o as f64 / (tbp + (e - s) - o) as f64;
        let d = iv
            .iter()
            .map(|&(a, b)| if ov(s, e, a, b) > 0 { 0 } else if e <= a { a - e } else { s - b })
            .min()
            .unwrap_or(usize::MAX);
        hits += (o > 0) as usize;
        near += (d <= tol) as usize;
        jsum += j;
        if verbose {
            println!("chrom\t{chrom}\t{}\t{s}\t{e}\tdistance={d}\tjaccard={j:.3}\tconfidence={}", if o > 0 { "hit" } else { "miss" }, r[12]);
        }
    }
    println!("#calls\tkinds\tchromosomes\thits\twithin_tol\ttol_bp\trecall\tmean_jaccard");
    println!(
        "calls\t{}\t{n}\t{hits}\t{near}\t{tol}\t{:.3}\t{:.3}",
        kinds.join(","),
        hits as f64 / n as f64,
        jsum / n as f64
    );
    Ok(())
}
