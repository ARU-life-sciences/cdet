//! Single-thread rammap throughput on reads sampled from an assembly.
use std::time::Instant;
fn main() {
    let fa = std::env::args().nth(1).expect("FASTA");
    let mut rd = mmft::open(&fa).unwrap();
    let mut seqs = Vec::new();
    while let Some(r) = rd.next().unwrap() {
        seqs.push((String::from_utf8_lossy(r.id()).into_owned(), r.bases().to_ascii_uppercase()));
    }
    let mut x = 88172645463325252u64;
    let mut rnd = || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; x };
    let big: Vec<usize> = (0..seqs.len()).filter(|&i| seqs[i].1.len() > 1_000_000).collect();
    for &len in &[75usize, 150] {
        let reads: Vec<Vec<u8>> = (0..20_000).map(|_| {
            let s = &seqs[big[(rnd() as usize) % big.len()]].1;
            let p = (rnd() as usize) % (s.len() - len);
            s[p..p + len].to_vec()
        }).collect();
        for &(cig, occ) in &[(false, 0usize), (false, 10), (true, 0)] {
            let mut b = rammap::Aligner::builder(rammap::Preset::Sr).cigar(cig);
            if occ > 0 { b = b.mid_occ(occ); }
            let al = b.from_seqs(seqs.clone()).unwrap();
            let t = Instant::now();
            let mut placed = 0;
            for r in &reads {
                let m = al.map_seq("r", r);
                if m.mappings.iter().any(|m| m.is_primary && m.mapq >= 10) { placed += 1; }
            }
            let us = t.elapsed().as_secs_f64() * 1e6 / reads.len() as f64;
            println!("len {len} cigar {cig} mid_occ {occ}: {us:.1} us/read, {placed}/{} placed MAPQ>=10", reads.len());
        }
    }
}
