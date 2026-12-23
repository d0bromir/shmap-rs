//! How often does a substitution leave the canonical hash unchanged?
//!
//! `canonical` is `h_fw ^ h_rc`. Position `i` of a window rotates by `k-1-i`
//! forward and by `i` reverse, so for odd `k` the centre has `i == k-1-i` and a
//! complement-pair substitution there cancels exactly. That predicts a blind
//! spot of ~1/(3k) of substitutions. This probe measures it rather than trusting
//! the algebra, and tests whether it explains RESULTS.md 9's survival anomaly:
//! D2's measured 25-mer survival was 88.28% against 88.2% predicted by (1-e)^k.
//!
//! Two measurements:
//!
//!   census    every single substitution of every window of a random reference,
//!             classified by centre/off-centre and complement/non-complement.
//!             Establishes the true collision rate and whether the centre case
//!             is the whole of it.
//!   survival  simulate substitutions at rate e and compare, per reference
//!             window, exact sequence survival against canonical-hash survival.
//!             The gap is the collision's contribution; comparing hash survival
//!             to (1-e)^k says whether it accounts for the anomaly.
//!
//! Substitutions only, no indels: windows then align 1:1 between reference and
//! read, which is what makes the per-window comparison exact.
//!
//!   cargo run --release --example centre_collision_probe

use anyhow::{Result, ensure};
use clap::Parser;
use shmap::hash::{KmerHasher, NtRollingHash};
use shmap::types::Hash;

#[derive(Parser)]
struct Args {
    /// k-mer lengths to test. Odd lengths have a centre position; even ones do
    /// not, so the pair separates the structural effect from any background.
    #[arg(long, value_delimiter = ',', default_value = "25,24")]
    k: Vec<i32>,
    /// Substitution rates for the survival measurement. The first is D2's
    /// measured error rate.
    #[arg(long, value_delimiter = ',', default_value = "0.00498,0.005,0.01,0.02,0.05")]
    error: Vec<f64>,
    /// Reference length for the survival measurement.
    #[arg(long, default_value_t = 2_000_000)]
    ref_len: usize,
    /// Reference length for the exhaustive census. Kept smaller because the
    /// census is O(len * k * 3) window hashes.
    #[arg(long, default_value_t = 20_000)]
    census_len: usize,
    #[arg(long, default_value_t = 0x1234_5678_9abc_def0)]
    seed: u64,
}

struct Rng(u64);

impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1);
        self.0
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next_u64() >> 33) as usize % n
    }
    fn base(&mut self) -> u8 {
        b"ACGT"[self.below(4)]
    }
    fn chance(&mut self, p: f64) -> bool {
        (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64) < p
    }
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        _ => b'C',
    }
}

/// Canonical hashes of every window, via the production hasher.
fn window_hashes(seq: &[u8], k: i32) -> Vec<Hash> {
    let ks = k as usize;
    if seq.len() < ks {
        return Vec::new();
    }
    let hasher = NtRollingHash::new(k);
    let (mut fw, mut rc) = hasher.first(&seq[..ks]);
    let mut out = Vec::with_capacity(seq.len() - ks + 1);
    out.push(hasher.canonical(fw, rc).0);
    for (&in_c, &out_c) in seq[ks..].iter().zip(seq.iter()) {
        (fw, rc) = hasher.roll(fw, rc, out_c, in_c);
        out.push(hasher.canonical(fw, rc).0);
    }
    out
}

/// Canonical hash of one window, computed from scratch. Used by the census,
/// which mutates a single base and needs the hash of the result.
fn hash_window(seq: &[u8], k: i32) -> Hash {
    let hasher = NtRollingHash::new(k);
    let (fw, rc) = hasher.first(&seq[..k as usize]);
    hasher.canonical(fw, rc).0
}

#[derive(Default)]
struct Census {
    trials: u64,
    unchanged: u64,
    centre_trials: u64,
    centre_unchanged: u64,
    centre_complement_trials: u64,
    centre_complement_unchanged: u64,
    offcentre_complement_trials: u64,
    offcentre_complement_unchanged: u64,
    noncomplement_trials: u64,
    noncomplement_unchanged: u64,
}

fn census(seq: &[u8], k: i32) -> Census {
    let ks = k as usize;
    let mut c = Census::default();
    let centre = (ks - 1) / 2;
    let has_centre = ks % 2 == 1;
    let hasher = NtRollingHash::new(k);
    for i in 0..seq.len().saturating_sub(ks - 1) {
        let window = &seq[i..i + ks];
        let (fw, rc) = hasher.first(window);
        let base_hash = hasher.canonical(fw, rc).0;
        for j in 0..ks {
            let old = window[j];
            for nu in *b"ACGT" {
                if nu == old {
                    continue;
                }
                let mut mutated = window.to_vec();
                mutated[j] = nu;
                let h = hash_window(&mutated, k);
                let same = h == base_hash;
                let is_complement = nu == complement(old);
                let is_centre = has_centre && j == centre;

                c.trials += 1;
                c.unchanged += same as u64;
                if is_centre {
                    c.centre_trials += 1;
                    c.centre_unchanged += same as u64;
                    if is_complement {
                        c.centre_complement_trials += 1;
                        c.centre_complement_unchanged += same as u64;
                    }
                } else if is_complement {
                    c.offcentre_complement_trials += 1;
                    c.offcentre_complement_unchanged += same as u64;
                }
                if !is_complement {
                    c.noncomplement_trials += 1;
                    c.noncomplement_unchanged += same as u64;
                }
            }
        }
    }
    c
}

fn pct(n: u64, d: u64) -> f64 {
    if d == 0 { 0.0 } else { 100.0 * n as f64 / d as f64 }
}

fn main() -> Result<()> {
    let args = Args::parse();
    ensure!(!args.k.is_empty(), "need at least one k");
    for &k in &args.k {
        ensure!((2..=63).contains(&k), "k must be between 2 and 63");
    }
    for &e in &args.error {
        ensure!(e.is_finite() && (0.0..1.0).contains(&e), "invalid error rate");
    }
    ensure!(args.ref_len > 64 && args.census_len > 64, "reference too short");

    let mut rng = Rng(args.seed);

    println!("== census: every single substitution of every window ==");
    println!(
        "k\ttrials\tunchanged_pct\tcentre_comp_unchanged_pct\toffcentre_comp_unchanged_pct\tnoncomp_unchanged_pct\tpredicted_1_over_3k_pct"
    );
    for &k in &args.k {
        let seq: Vec<u8> = (0..args.census_len).map(|_| rng.base()).collect();
        let c = census(&seq, k);
        println!(
            "{k}\t{}\t{:.4}\t{:.2}\t{:.4}\t{:.4}\t{:.4}",
            c.trials,
            pct(c.unchanged, c.trials),
            pct(c.centre_complement_unchanged, c.centre_complement_trials),
            pct(c.offcentre_complement_unchanged, c.offcentre_complement_trials),
            pct(c.noncomplement_unchanged, c.noncomplement_trials),
            100.0 / (3.0 * k as f64)
        );
        eprintln!(
            "k={k} centre_trials={} centre_unchanged={} centre_comp_trials={} offcentre_comp_trials={} noncomp_trials={}",
            c.centre_trials,
            c.centre_unchanged,
            c.centre_complement_trials,
            c.offcentre_complement_trials,
            c.noncomplement_trials
        );
    }

    println!();
    println!("== survival: exact sequence vs canonical hash, substitutions only ==");
    println!("k\terror\tpredicted_pct\texact_pct\thash_pct\tcollision_excess_pp\thash_minus_predicted_pp");
    for &k in &args.k {
        let reference: Vec<u8> = (0..args.ref_len).map(|_| rng.base()).collect();
        let ref_hashes = window_hashes(&reference, k);
        let n = ref_hashes.len() as f64;
        for &e in &args.error {
            // Independent draw per rate so the comparison is not nested.
            let mut read = reference.clone();
            let mut errors = 0usize;
            for b in read.iter_mut() {
                if rng.chance(e) {
                    let old = *b;
                    let mut nu = rng.base();
                    while nu == old {
                        nu = rng.base();
                    }
                    *b = nu;
                    errors += 1;
                }
            }
            let read_hashes = window_hashes(&read, k);
            let ks = k as usize;
            let mut exact = 0usize;
            let mut hash_same = 0usize;
            for i in 0..ref_hashes.len() {
                if reference[i..i + ks] == read[i..i + ks] {
                    exact += 1;
                }
                if ref_hashes[i] == read_hashes[i] {
                    hash_same += 1;
                }
            }
            let predicted = 100.0 * (1.0 - e).powi(k);
            let exact_pct = 100.0 * exact as f64 / n;
            let hash_pct = 100.0 * hash_same as f64 / n;
            println!(
                "{k}\t{e:.5}\t{predicted:.4}\t{exact_pct:.4}\t{hash_pct:.4}\t{:.4}\t{:+.4}",
                hash_pct - exact_pct,
                hash_pct - predicted
            );
            eprintln!(
                "k={k} e={e:.5} realised_error={:.5} windows={}",
                errors as f64 / reference.len() as f64,
                ref_hashes.len()
            );
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn centre_complement_swap_collides_and_others_do_not() {
        let k = 25;
        let centre = (k as usize - 1) / 2;
        let mut seq: Vec<u8> = (0..200)
            .map(|i| {
                let mut s = 0xdead_beef_cafe_1234u64.wrapping_add(i as u64);
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(s >> 60) as usize % 4]
            })
            .collect();
        let base = hash_window(&seq[..k as usize], k);
        let old = seq[centre];
        seq[centre] = complement(old);
        assert_eq!(hash_window(&seq[..k as usize], k), base);
        // Non-complement at the centre is visible.
        let nu = [b'A', b'C', b'G', b'T']
            .into_iter()
            .find(|&b| b != old && b != complement(old))
            .unwrap();
        seq[centre] = nu;
        assert_ne!(hash_window(&seq[..k as usize], k), base);
    }

    #[test]
    fn even_k_has_no_centre_blind_spot() {
        // For even k there is no position with i == k-1-i, so the structural
        // cancellation cannot occur. The census rate should be far below 1/(3k).
        let k = 24;
        let seq: Vec<u8> = (0..3000)
            .map(|i| {
                let mut s = 0x1234_5678_9abc_def0u64.wrapping_add(i as u64);
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(s >> 60) as usize % 4]
            })
            .collect();
        let c = census(&seq, k);
        assert_eq!(c.centre_trials, 0, "even k has no centre position");
        assert!(
            pct(c.unchanged, c.trials) < 100.0 / (3.0 * k as f64) / 10.0,
            "even k should not show the odd-k blind spot"
        );
    }
}
