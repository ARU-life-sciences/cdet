//! Read placement: unique-minimizer placer vs rammap (sr, chaining only),
//! on the first N raw Hi-C reads of an unaligned CRAM.
use std::time::Instant;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (fa, cram, n): (&str, &str, usize) = (&a[1], &a[2], a[3].parse().unwrap());
    let trim = 100;
    let mut rd = mmft::open(fa).unwrap();
    let (mut seqs, mut total) = (Vec::new(), 0u64);
    while let Some(r) = rd.next().unwrap() {
        let b = r.bases().into_owned();
        total += b.len() as u64;
        seqs.push((String::from_utf8_lossy(r.id()).into_owned(), b));
    }
    let t = Instant::now();
    let pl = cdet::place::Placer::build(std::path::Path::new(fa), total, 21, 20).unwrap();
    eprintln!("placer index {:.1}s", t.elapsed().as_secs_f64());
    let t = Instant::now();
    let al = rammap::Aligner::builder(rammap::Preset::Sr).cigar(false).from_seqs(seqs.clone()).unwrap();
    eprintln!("rammap index {:.1}s", t.elapsed().as_secs_f64());
    // first n reads
    let mut r = mmst::open_cram(cram).unwrap();
    let want = mmst::Want { seq: true, ..Default::default() };
    let mut reads: Vec<Vec<u8>> = Vec::new();
    while reads.len() < n {
        let Some(c) = r.next_container().unwrap() else { break };
        let (ch, sl) = c.parse().unwrap();
        for s in &sl {
            for rec in mmst::cram::decode_slice(&ch, s, &want).unwrap() {
                reads.push(rec.seq);
            }
        }
    }
    reads.truncate(n);
    let t = Instant::now();
    let kp: Vec<_> = reads.iter().map(|s| pl.place(s, trim)).collect();
    let tk = t.elapsed().as_secs_f64() * 1e6 / n as f64;
    let t = Instant::now();
    let rp: Vec<_> = reads
        .iter()
        .map(|s| {
            let m = al.map_seq("", &s[..s.len().min(trim)]);
            m.mappings.iter().find(|m| m.is_primary && m.mapq >= 10).map(|m| (m.target_id as usize, m.target_start as u64))
        })
        .collect();
    let tr = t.elapsed().as_secs_f64() * 1e6 / n as f64;
    let (mut both, mut agree, mut konly, mut ronly) = (0, 0, 0, 0);
    for (k, r) in kp.iter().zip(&rp) {
        match (k, r) {
            (Some((a, p)), Some((b, q))) => {
                both += 1;
                if a == b && p.abs_diff(*q) <= 1000 {
                    agree += 1;
                }
            }
            (Some(_), None) => konly += 1,
            (None, Some(_)) => ronly += 1,
            _ => {}
        }
    }
    let f = |x: usize| 100.0 * x as f64 / n as f64;
    println!("reads {n}; placer {tk:.2} us/read, rammap {tr:.1} us/read ({:.0}x)", tr / tk);
    println!("placed: placer {:.1}%, rammap MAPQ>=10 {:.1}%", f(both + konly), f(both + ronly));
    println!("both placed {:.1}%: agree within 1 kb {:.2}% of those", f(both), 100.0 * agree as f64 / both.max(1) as f64);
    println!("placer only {:.1}%, rammap only {:.1}%", f(konly), f(ronly));
}
