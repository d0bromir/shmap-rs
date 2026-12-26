//! `bestFixedLength`, `findBestMapping`, the `lcs*` helpers, `mappingScore`,
//! and `match_rest`.
//!
//! `find_theta_Containment` is dropped: it's confirmed dead (its one call
//! site is commented out in the C++, and it has no test coverage either),
//! matching this port's other confirmed-dead-code removals.

use super::SHMapper;
use crate::buckets::Buckets;
use crate::mapping::Mapping;
use crate::sketch::RefSegment;
use crate::types::{BucketContent, BucketLoc, H2Seed, Kmer, Metric, QPos, RPos, Seeds, SegmId, codirection_kmer_kmer};

thread_local! {
    /// Reused anchor buffer for `collect_anchors`; see `find_best_mapping`.
    static ANCHOR_SCRATCH: std::cell::RefCell<Vec<u64>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// `tpos` in the high word, `seed_num << 1 | (codir > 0)` in the low one, so
/// that sorting the packed value sorts by `tpos`.
#[inline(always)]
fn pack_anchor(tpos: RPos, seed_num: QPos, codir: i32) -> u64 {
    debug_assert!(tpos >= 0 && seed_num >= 0 && (codir == 1 || codir == -1));
    ((tpos as u64) << 32) | ((seed_num as u64) << 1) | (codir > 0) as u64
}

#[inline(always)]
fn unpack_anchor(a: u64) -> (RPos, QPos, i32) {
    (
        (a >> 32) as RPos,
        ((a & 0xffff_ffff) >> 1) as QPos,
        if a & 1 == 1 { 1 } else { -1 },
    )
}

/// Per-read memo of [`SHMapper::find_best_mapping`] results across the two
/// [`SHMapper::match_rest`] passes a read makes (best, then second-best).
///
/// Both passes sweep the *same* `sorted_buckets` slice in the same order,
/// and on the `Containment`/`Jaccard` path `find_best_mapping` reduces to
/// `best_fixed_length(segm, buckets.begin(b), buckets.end(b), p_ht,
/// diff_hist, p_sz - k, lmax, metric)` — every argument of which is either a
/// per-read constant or a pure function of `b`. In particular it does not
/// read `content` (which the pruning pass mutates between the two calls),
/// and it leaves `diff_hist` exactly as it found it: the `l` loop undoes
/// every decrement the `r` loop made, which is what that function's closing
/// `debug_assert_eq!(intersection, 0)` pins. So the second pass recomputes
/// bit-identical results for every bucket the first pass already scored, and
/// memoizing them is output-preserving rather than an approximation. Only
/// `sh` differs between the passes, and that is stamped on after the fact.
///
/// The two passes' refined sets overlap but neither contains the other: pass
/// 1's `thr` ratchets upward as `best` improves, so a bucket pruned late in
/// pass 1 can still clear pass 2's flat `best * (1 - min_diff)`. Misses are
/// therefore normal and are simply recomputed.
///
/// Entries are pushed in `sorted_buckets` order, so replay is a monotone
/// cursor rather than a lookup structure — no hashing, and the whole thing
/// is one reusable `Vec`.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
enum Mode {
    /// Neither recording nor replaying — every bucket is scored from
    /// scratch, exactly as before the memo existed. This is what
    /// `SHMAP_NO_REFINE_MEMO` selects, so one binary can A/B the memo with
    /// nothing else differing.
    #[default]
    Off,
    Record,
    Replay,
}

#[derive(Default)]
pub struct RefineCache {
    entries: Vec<(u32, Mapping)>,
    cursor: usize,
    mode: Mode,
}

impl RefineCache {
    pub fn new() -> Self {
        Self::default()
    }

    /// Whether the memo is compiled-in *and* enabled for this run. Read
    /// once per process, not per read.
    pub fn enabled() -> bool {
        static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *ENABLED.get_or_init(|| std::env::var_os("SHMAP_NO_REFINE_MEMO").is_none())
    }

    /// Begins the first pass: forget the previous read and record results.
    pub fn start_recording(&mut self) {
        self.entries.clear();
        self.cursor = 0;
        self.mode = Mode::Record;
    }

    /// Begins the second pass: replay what the first pass recorded, and
    /// stop recording (there is no third pass to serve).
    pub fn start_replay(&mut self) {
        self.cursor = 0;
        self.mode = Mode::Replay;
    }

    /// Index of the memoized result for `sorted_buckets[idx]`, if the
    /// recording pass scored that bucket.
    fn lookup(&mut self, idx: u32) -> Option<usize> {
        if self.mode != Mode::Replay {
            return None;
        }
        // `idx` increases across the sweep and `entries` is in the same
        // order, so this advance is amortized O(1).
        while self.cursor < self.entries.len() && self.entries[self.cursor].0 < idx {
            self.cursor += 1;
        }
        match self.entries.get(self.cursor) {
            Some(&(at, _)) if at == idx => Some(self.cursor),
            _ => None,
        }
    }

    fn get(&self, i: usize) -> &Mapping {
        &self.entries[i].1
    }

    fn record(&mut self, idx: u32, mapping: &Mapping) {
        if self.mode == Mode::Record {
            self.entries.push((idx, mapping.clone()));
        }
    }
}

impl<'idx, const NBP: bool, const OS: bool, const AP: bool> SHMapper<'idx, NBP, OS, AP> {
    /// All query positions (in `p`) whose k-mer hash also appears in
    /// bucket `b`'s span of the reference sketch `t`.
    pub fn lcs_get_ppos_in_t(
        &self,
        t: &[Kmer],
        buckets: &Buckets<'idx, AP>,
        b: &BucketLoc,
        p_ht: &H2Seed,
    ) -> Vec<QPos> {
        let mut ppos_in_t = Vec::with_capacity(p_ht.len());
        let begin = buckets.begin(b);
        let end = (t.len() as RPos).min(buckets.end(b));
        debug_assert!(begin < t.len() as RPos);
        let mut l = begin;
        while l < end {
            if let Some(seed) = p_ht.get(&t[l as usize].h) {
                for &ppos in seed.pmatches.iter() {
                    ppos_in_t.push(ppos);
                }
            }
            l += 1;
        }
        ppos_in_t
    }

    /// Longest increasing subsequence, via patience sorting (`lcs[i]` =
    /// smallest tail value of any increasing subsequence of length `i+1`
    /// seen so far); returns only its *length* via the caller.
    pub fn lcs_get_lis(&self, ppos_in_t: &[QPos]) -> Vec<QPos> {
        let mut lis: Vec<QPos> = Vec::with_capacity(ppos_in_t.len());
        for &x in ppos_in_t {
            let mut l: i64 = -1;
            let mut r: i64 = lis.len() as i64;
            while l + 1 < r {
                let mid = (l + r) / 2;
                if lis[mid as usize] < x {
                    l = mid;
                } else {
                    r = mid;
                }
            }
            if r == lis.len() as i64 {
                lis.push(x);
            } else {
                lis[r as usize] = x;
            }
        }
        lis
    }

    /// Longest common subsequence of query positions matched in bucket
    /// `b`, checked both forward and reverse (to catch either strand).
    pub fn lcs(&self, t: &[Kmer], buckets: &Buckets<'idx, AP>, b: &BucketLoc, p_ht: &H2Seed) -> QPos {
        let mut ppos_in_t = self.lcs_get_ppos_in_t(t, buckets, b, p_ht);
        let lcs_fwd = self.lcs_get_lis(&ppos_in_t);
        ppos_in_t.reverse();
        let lcs_rev = self.lcs_get_lis(&ppos_in_t);
        lcs_fwd.len().max(lcs_rev.len()) as QPos
    }

    pub fn mapping_score(&self, intersection: QPos, m: QPos, s_sz: QPos, metric: Metric) -> f64 {
        match metric {
            Metric::Jaccard => intersection as f64 / (m + s_sz - intersection) as f64,
            Metric::Containment => intersection as f64 / m as f64,
            _ => panic!("Invalid metric for bucket mapping"),
        }
    }

    /// Collects every reference hit of every one of the read's unique k-mers
    /// that falls within `[from, to)` of `segm_id`, as `(tpos, seed_num,
    /// codirection)` anchors — the same range-restricted lookup
    /// `matches_in_bucket` (`src/shmap/pruning.rs`) does, but keeping
    /// individual positions instead of folding them into a count. `tpos`
    /// only, so only meaningful for `!AP`.
    ///
    /// Codirection is read from `segm.kmers[tpos].strand`, not `hit.strand`
    /// (a `Hit`'s own copy of it) — the two can disagree, since a hit's
    /// strand is fixed when the index is built (`src/index.rs`) while
    /// `best_fixed_length` (the function this must match) reads it fresh
    /// off `t[r]` on every sweep. Found by byte-diffing this function's
    /// output against `best_fixed_length`'s on the full B06-scale corpus:
    /// three records out of 300000 differed only in the `strand:i:` tag.
    fn collect_anchors(
        &self,
        segm: &RefSegment,
        segm_id: SegmId,
        from: RPos,
        to: RPos,
        p_unique: &Seeds,
        anchors: &mut Vec<u64>,
    ) {
        anchors.clear();
        let t = &segm.kmers;
        for seed in p_unique {
            if seed.hits_in_t == 0 {
                continue;
            } else if seed.hits_in_t == 1 {
                let hit = self.tidx.single_hit(seed.kmer.h);
                if hit.segm_id == segm_id && from <= hit.tpos && hit.tpos < to {
                    let codir = if t[hit.tpos as usize].strand == seed.kmer.strand {
                        1
                    } else {
                        -1
                    };
                    anchors.push(pack_anchor(hit.tpos, seed.seed_num, codir));
                }
            } else {
                let hits = self.tidx.multi_hits(seed.kmer.h);
                let start = hits.partition_point(|hit| {
                    if hit.segm_id != segm_id {
                        hit.segm_id < segm_id
                    } else {
                        hit.tpos < from
                    }
                });
                for hit in &hits[start..] {
                    if hit.segm_id != segm_id || hit.tpos >= to {
                        break;
                    }
                    let codir = if t[hit.tpos as usize].strand == seed.kmer.strand {
                        1
                    } else {
                        -1
                    };
                    anchors.push(pack_anchor(hit.tpos, seed.seed_num, codir));
                }
            }
        }
    }

    /// Finds the best `Containment` window using only the sparse anchors
    /// `collect_anchors` found, instead of `best_fixed_length`'s dense scan
    /// of every reference position in `[from, to)` — most of which have no
    /// anchor at all on a short-read bucket widened by the automatic
    /// short-read half-length floor ([`crate::buckets::SHORT_READ_HALFLEN`])
    /// (RESULTS.md §11: matches/bucket measures 1.36 there against 19.6 on a
    /// long read, i.e. most of the window is empty).
    ///
    /// Exact, not a heuristic: `intersection` only changes where an anchor
    /// enters or leaves the window, so evaluating just those points
    /// (`r_idx` walks anchors as the window's *rightmost* member, `l` is
    /// then the smallest position that still includes it) reproduces the
    /// same maximum as the dense scan, and visiting candidates in the same
    /// ascending-`l` order with the same strict `>` comparison reproduces
    /// the same tie-break too — whichever `l` the dense scan would reach
    /// *first*, since a later `l` reaching the same intersection again
    /// cannot exceed a strictly-greater existing best.
    ///
    /// One thing this can't skip: the dense scan only checks the score
    /// *once* per `l`, after extending `r` as far as it will go for that
    /// `l` — including reference positions whose seed is over `occs_in_p`
    /// and so don't advance `intersection`, but still add to
    /// `same_strand_seeds` unconditionally. So a `l` is only a checkpoint
    /// here once every anchor that would share it (including those clamped
    /// duplicates) has entered — checking on every anchor instead
    /// (an earlier version of this function did) under-counts
    /// `same_strand_seeds` whenever a clamped duplicate enters after the
    /// last change to `intersection`, since its contribution would sit
    /// after the last recorded update. Found by byte-diffing this
    /// function's output against `best_fixed_length`'s on the full
    /// B06-scale corpus: 3 records out of 300000 differed only in the
    /// `strand:i:` tag, and manual comparison against the dense scan's own
    /// per-`l` trace on one of them (`src/shmap/scoring.rs` history) pinned
    /// the exact mechanism above.
    ///
    /// Only valid for `Containment`, where the score (`intersection / m`)
    /// doesn't depend on the window's total k-mer count. `Jaccard`'s does,
    /// and reproducing its boundary-clamped denominator this way needs more
    /// care than this function does, so it keeps using the dense scan.
    #[allow(clippy::too_many_arguments)]
    fn best_containment_window_via_anchors(
        &self,
        segm: &RefSegment,
        from: RPos,
        to: RPos,
        anchors: &mut [u64],
        diff_hist: &mut [QPos],
        p_sz: QPos,
        m: QPos,
        forbidden: Option<&Mapping>,
        max_overlap: f64,
    ) -> Mapping {
        // `tpos` is the high word and unique per anchor, so this is the same
        // order as sorting by `tpos` alone.
        anchors.sort_unstable();
        let t = &segm.kmers;
        let end = (t.len() as RPos).min(to);

        let mut intersection: QPos = 0;
        let mut same_strand_seeds: i32 = 0;
        let mut best = Mapping::default();
        let mut l_idx = 0usize;
        let window_start = |tpos: RPos| (tpos - m + 1).max(from);

        for r_idx in 0..anchors.len() {
            let (tpos, seed_num, codir) = unpack_anchor(anchors[r_idx]);
            // Unconditional, unlike `intersection`: `best_fixed_length` adds
            // codirection for every `p_ht` match regardless of the
            // `diff_hist` clamp, since it isn't part of what that clamp
            // bounds (only `occs_in_p`-limited intersection is).
            same_strand_seeds += codir;
            let cnt = &mut diff_hist[seed_num as usize];
            *cnt -= 1;
            if *cnt >= 0 {
                intersection += 1;
            }

            let l = window_start(tpos);
            while l_idx <= r_idx && unpack_anchor(anchors[l_idx]).0 < l {
                let (_, out_seed_num, out_codir) = unpack_anchor(anchors[l_idx]);
                same_strand_seeds -= out_codir;
                let cnt = &mut diff_hist[out_seed_num as usize];
                *cnt += 1;
                if *cnt >= 1 {
                    intersection -= 1;
                }
                l_idx += 1;
            }

            // Only a checkpoint once every anchor sharing this `l` (window
            // start) has entered — see the doc comment above.
            let is_last_at_this_l = r_idx + 1 >= anchors.len() || window_start(unpack_anchor(anchors[r_idx + 1]).0) > l;
            if !is_last_at_this_l {
                continue;
            }

            let r = (l + m).min(end);
            let score = intersection as f64 / m as f64;
            if l < r
                && score > best.score()
                // `is_none_or` keeps the array reads inside the closure, so
                // the common `forbidden == None` path (every long-read pass,
                // every best pass) does not touch `t` here at all.
                && forbidden.is_none_or(|f| f.span_overlap(segm.id, t[l as usize].r, t[(r - 1) as usize].r) < max_overlap)
            {
                best.update(
                    0,
                    p_sz - 1,
                    t[l as usize].r,
                    t[(r - 1) as usize].r,
                    segm,
                    intersection,
                    score,
                    same_strand_seeds,
                    t[(r - 1) as usize].r - t[l as usize].r + 1,
                );
            }
        }
        // Drain remaining anchors so `diff_hist` (and the implicit
        // intersection) return to the at-rest state the caller expects,
        // matching `best_fixed_length`'s closing `debug_assert_eq!`.
        while l_idx < anchors.len() {
            let (_, out_seed_num, out_codir) = unpack_anchor(anchors[l_idx]);
            same_strand_seeds -= out_codir;
            let cnt = &mut diff_hist[out_seed_num as usize];
            *cnt += 1;
            if *cnt >= 1 {
                intersection -= 1;
            }
            l_idx += 1;
        }
        let _ = same_strand_seeds;
        debug_assert_eq!(intersection, 0);

        best
    }

    /// Sweeps `[from, to)` of `segm`'s k-mer sketch (clamped to its
    /// bounds), maintaining `diff_hist` incrementally, tracking the best
    /// `Containment`/`Jaccard` score over windows bounded by `m` (in
    /// reference-position units when `AP`, sketch-index units otherwise).
    ///
    /// This is `SHMapper`'s own `bestFixedLength` — distinct from
    /// `refine::Matcher`'s same-named method (different signature/metric
    /// set; see that module's doc comment for why they're kept separate).
    #[allow(clippy::too_many_arguments)]
    pub fn best_fixed_length(
        &self,
        segm: &RefSegment,
        from: RPos,
        to: RPos,
        p_ht: &H2Seed,
        diff_hist: &mut [QPos],
        p_sz: QPos,
        m: QPos,
        metric: Metric,
        forbidden: Option<&Mapping>,
        max_overlap: f64,
    ) -> Mapping {
        let t = &segm.kmers;
        let mut l = from.max(0);
        let mut r = l;
        let end = (t.len() as RPos).min(to);
        debug_assert!(l < t.len() as RPos);

        let mut intersection: QPos = 0;
        let mut same_strand_seeds: i32 = 0;
        let mut best = Mapping::default();

        // Weighted containment runs alongside the plain count rather than
        // replacing it: `intersection` is still what gets reported and what
        // `diff_hist`'s invariant is checked against, so the default path is
        // untouched and the debug_assert at the end still means what it did.
        let weighted = !self.rarity.is_empty();
        // Support is accumulated whenever weights exist, because tie-breaking
        // needs it. Only --rarity-weight lets it drive the score itself.
        let score_weighted = weighted && self.rarity_scores;
        let mut w_intersection: f64 = 0.0;

        while l < end {
            let tl = t[l as usize];
            while r < end {
                let tr = t[r as usize];
                let in_window = if AP { tr.r < tl.r + m } else { r < l + m };
                if !in_window {
                    break;
                }
                if let Some(seed) = p_ht.get(&tr.h) {
                    same_strand_seeds += codirection_kmer_kmer(&seed.kmer, &tr);
                    // Indexed by the seed's dense `seed_num`, not hashed again:
                    // this loop sweeps every reference k-mer of every candidate
                    // bucket, and hashing the same key twice (once for `p_ht`,
                    // once for the counter) was the hottest operation in
                    // `refine`.
                    let cnt = &mut diff_hist[seed.seed_num as usize];
                    *cnt -= 1;
                    if *cnt >= 0 {
                        intersection += 1;
                        if weighted {
                            w_intersection += self.rarity[seed.seed_num as usize];
                        }
                    }
                }
                debug_assert!(l <= r);
                r += 1;
            }

            let s_kmers = r - l;
            let score = if score_weighted {
                (w_intersection / self.m_weight).clamp(0.0, 1.0)
            } else {
                self.mapping_score(intersection, m, s_kmers, metric)
            };
            debug_assert!((-0.0..=1.0).contains(&score));
            if l < r
                && score > best.score()
                // `is_none_or` keeps the array reads inside the closure, so
                // the common `forbidden == None` path (every long-read pass,
                // every best pass) does not touch `t` here at all.
                && forbidden.is_none_or(|f| f.span_overlap(segm.id, t[l as usize].r, t[(r - 1) as usize].r) < max_overlap)
            {
                // Support of the window that actually wins, not of the sweep's
                // final state — the two differ, and the loser's value would be
                // meaningless as a tie-break.
                best.local_stats.rarity_support = w_intersection;
                best.update(
                    0,
                    p_sz - 1,
                    t[l as usize].r,
                    t[(r - 1) as usize].r,
                    segm,
                    intersection,
                    score,
                    same_strand_seeds,
                    t[(r - 1) as usize].r - t[l as usize].r + 1,
                );
            }

            if let Some(seed) = p_ht.get(&tl.h) {
                same_strand_seeds -= codirection_kmer_kmer(&seed.kmer, &tl);
                let cnt = &mut diff_hist[seed.seed_num as usize];
                *cnt += 1;
                if *cnt >= 1 {
                    intersection -= 1;
                    if weighted {
                        w_intersection -= self.rarity[seed.seed_num as usize];
                    }
                }
            }

            debug_assert!(intersection >= 0);
            l += 1;
        }
        debug_assert_eq!(intersection, 0);

        best
    }

    /// Dispatches to the right scoring approach for `metric`, then stamps
    /// the result with `b`/`sh` regardless of which one ran.
    #[allow(clippy::too_many_arguments)]
    pub fn find_best_mapping(
        &self,
        buckets: &Buckets<'idx, AP>,
        b: BucketLoc,
        content: &BucketContent,
        p_ht: &H2Seed,
        p_unique: &Seeds,
        diff_hist: &mut [QPos],
        p_sz: QPos,
        m: QPos,
        lmax: QPos,
        sh: f64,
        metric: Metric,
        k: QPos,
        forbidden: Option<&Mapping>,
        max_overlap: f64,
    ) -> Mapping {
        let mut best_in_bucket = match metric {
            Metric::BucketSh => {
                let mut mapping = Mapping::default();
                mapping.update(
                    0,
                    p_sz - 1,
                    content.r_min,
                    content.r_max,
                    self.tidx.get_segment(b.segm_id),
                    content.matches,
                    sh,
                    content.codirection,
                    content.r_max - content.r_min,
                );
                mapping
            }
            Metric::BucketLcs => {
                let lcs_cnt = self.lcs(&self.tidx.get_segment(b.segm_id).kmers, buckets, &b, p_ht);
                debug_assert!(content.matches >= lcs_cnt);
                let lcs_score = lcs_cnt as f64 / m as f64;
                debug_assert!((0.0..=1.0).contains(&lcs_score));
                let mut mapping = Mapping::default();
                mapping.update(
                    0,
                    p_sz - 1,
                    content.r_min,
                    content.r_max,
                    self.tidx.get_segment(b.segm_id),
                    content.matches,
                    lcs_score,
                    content.codirection,
                    content.r_max - content.r_min,
                );
                mapping
            }
            Metric::Containment if !AP && self.rarity.is_empty() && buckets.halflen > lmax => {
                let segm = self.tidx.get_segment(b.segm_id);
                let (from, to) = (buckets.begin(&b), buckets.end(&b));
                // One buffer per thread, grown once: a fresh `Vec` per refined
                // bucket regrew 4, 8, 16... 7.6 M times on 400k short reads.
                let mut anchors = ANCHOR_SCRATCH.with(|s| std::mem::take(&mut *s.borrow_mut()));
                self.collect_anchors(segm, b.segm_id, from, to, p_unique, &mut anchors);
                let scored = self.best_containment_window_via_anchors(
                    segm,
                    from,
                    to,
                    &mut anchors,
                    diff_hist,
                    p_sz - k,
                    lmax,
                    forbidden,
                    max_overlap,
                );
                ANCHOR_SCRATCH.with(|s| *s.borrow_mut() = anchors);
                scored
            }
            Metric::Containment | Metric::Jaccard => self.best_fixed_length(
                self.tidx.get_segment(b.segm_id),
                buckets.begin(&b),
                buckets.end(&b),
                p_ht,
                diff_hist,
                p_sz - k,
                lmax,
                metric,
                forbidden,
                max_overlap,
            ),
        };
        best_in_bucket.set_bucket(b);
        best_in_bucket.set_sh(sh);
        best_in_bucket
    }

    /// Sweeps `sorted_buckets` (best-matches-first), pruning via
    /// [`Self::seed_heuristic_pass`] and scoring survivors via
    /// [`Self::find_best_mapping`]; returns the best mapping clearing
    /// `thr` (and, if `forbidden` is given, not overlapping it by more
    /// than `max_overlap`).
    #[allow(clippy::too_many_arguments)]
    pub fn match_rest(
        &mut self,
        p_sz: QPos,
        m: QPos,
        lmax: QPos,
        p_unique: &Seeds,
        buckets: &Buckets<'idx, AP>,
        sorted_buckets: &mut [(BucketLoc, BucketContent)],
        diff_hist: &mut [QPos],
        p_ht: &H2Seed,
        mut thr: f64,
        forbidden: Option<&Mapping>,
        verbose: i32,
        max_overlap: f64,
        metric: Metric,
        k: QPos,
        cache: &mut RefineCache,
    ) -> Option<Mapping> {
        // Both inert upstream: `lost_on_seeding` is a hardcoded 0 (`int
        // lost_on_seeding = (0);`), and `lost_on_pruning` (threaded through
        // as an out-parameter here in the C++) is never actually written
        // to from a real outcome anywhere in `match_rest` — its caller
        // just always reports 1. Ported as the same inert bumps rather
        // than "fixed", since — unlike the per-read Counters reset bug —
        // these are self-consistent (not unboundedly growing) and only
        // ever feed a diagnostic stat, not a PAF tag.
        self.counters.inc("lost_on_seeding", 0);

        let mut best: Option<Mapping> = None;

        // `find_best_mapping` is only a pure function of the bucket location
        // on the fixed-length metrics; `BucketSh`/`BucketLcs` both build
        // their result out of `content`, which the pruning pass mutates
        // between the two sweeps, so they must not be memoized.
        let memoizable = matches!(metric, Metric::Containment | Metric::Jaccard);

        // The second-best sweep over buckets widened past the read's own
        // sketch size (`Buckets::set_halflen`'s short-read floor): there the
        // best window and its repeat-copy rival can be the only two windows
        // in one wide bucket, and the post-hoc `Mapping::overlap` reject below
        // would drop that bucket on its global best alone and never see the
        // rival. In this pass, for the bucket(s) whose best window overlaps
        // `forbidden`, `find_best_mapping` is asked to skip overlapping
        // windows *as it scores them* so the rival surfaces. Every other
        // bucket, and every non-widened pass (the best pass, and every
        // long-read pass, where `halflen == lmax`), is untouched — same memo,
        // same result.
        let widened_secondbest = forbidden.is_some() && buckets.halflen > lmax;

        for (idx, (b, content)) in sorted_buckets.iter_mut().enumerate() {
            let b: BucketLoc = *b;
            let mut sh = 1.0;
            if self.seed_heuristic_pass(buckets, p_unique, m, &b, content, &mut sh, thr) {
                self.timers.start("refine");

                // With a tie-break band a bucket scoring slightly BELOW the
                // incumbent must still be scored — it can win on rare-k-mer
                // support. Without one this is exactly `thr`.
                let admit = if self.rarity_tiebreak > 0.0 {
                    thr - self.rarity_tiebreak * thr.abs()
                } else {
                    thr
                };
                let memo = if memoizable { cache.lookup(idx as u32) } else { None };
                // Widened second-best pass only: drop the memo for the
                // bucket(s) whose recorded best collides with `forbidden`, so
                // it is recomputed below with the overlap filter and the wide
                // bucket's repeat-copy rival surfaces. `widened_secondbest` is
                // false on every other pass, so this whole block folds away
                // and `memo` is exactly what `cache.lookup` returned.
                let memo = if widened_secondbest {
                    match memo {
                        Some(i) if forbidden.is_some_and(|f| Mapping::overlap(cache.get(i), f) >= max_overlap) => None,
                        other => other,
                    }
                } else {
                    memo
                };
                let best_in_bucket = match memo {
                    Some(i) => {
                        self.counters.inc1("refine_memo_hits");
                        // Cloning a `Mapping` allocates (it owns its segment
                        // name), and the large majority of scored buckets
                        // lose to `thr` — so check the memoized score first
                        // and only materialize a winner.
                        if cache.get(i).score() > admit {
                            let mut winner = cache.get(i).clone();
                            winner.set_sh(sh);
                            Some(winner)
                        } else {
                            None
                        }
                    }
                    None => {
                        self.counters.inc1("refined_buckets");
                        let scored = self.find_best_mapping(
                            buckets,
                            b,
                            content,
                            p_ht,
                            p_unique,
                            diff_hist,
                            p_sz,
                            m,
                            lmax,
                            sh,
                            metric,
                            k,
                            if widened_secondbest { forbidden } else { None },
                            max_overlap,
                        );
                        if memoizable && !widened_secondbest {
                            cache.record(idx as u32, &scored);
                        }
                        if scored.score() > admit { Some(scored) } else { None }
                    }
                };

                if let Some(best_in_bucket) = best_in_bucket {
                    if verbose >= 2 {
                        eprintln!("Final bucket: {b} sh: {sh:.3} score: {:.3}", best_in_bucket.score());
                    }
                    self.counters.inc1("final_buckets");
                    if forbidden.is_none_or(|f| Mapping::overlap(&best_in_bucket, f) < max_overlap) {
                        // Default: strictly-better wins, so among equal-scoring
                        // buckets the first one swept takes it. In a satellite
                        // array that is a coin flip between near-identical
                        // copies, and it is where the placement errors are.
                        //
                        // With a tie-break band, scores within `band` of each
                        // other are treated as tied and decided by rarity-
                        // weighted support: the copy sharing more of the read's
                        // RARE k-mers is the one it came from. Scores and the
                        // `-t` cutoff are untouched, so this can only change
                        // which bucket wins, never whether the read maps.
                        let take = match &best {
                            None => true,
                            Some(cur) => {
                                let tied = self.rarity_tiebreak > 0.0
                                    && (best_in_bucket.score() - cur.score()).abs()
                                        <= self.rarity_tiebreak * cur.score().abs();
                                if tied {
                                    best_in_bucket.local_stats.rarity_support > cur.local_stats.rarity_support
                                } else {
                                    best_in_bucket.score() > cur.score()
                                }
                            }
                        };
                        if take {
                            // Never lower the bar: a tie-break winner can score
                            // marginally below the incumbent, and letting `thr`
                            // follow it down would re-admit buckets already
                            // rejected.
                            thr = thr.max(best_in_bucket.score());
                            best = Some(best_in_bucket);
                        }
                    }
                }
                self.timers.stop("refine");
            }
        }

        best
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::SketchIndex;
    use crate::types::{H2Seed, Seed};

    #[test]
    fn lcs_over_a_bucket_matches_expected_length() {
        let t = vec![
            Kmer::new(10, 0x111111, true),
            Kmer::new(20, 0x222222, true),
            Kmer::new(30, 0x111111, true),
            Kmer::new(40, 0x444444, false),
            Kmer::new(50, 0x555555, false),
            Kmer::new(60, 0x111111, false),
            Kmer::new(70, 0x222222, false),
        ];

        let mut tidx = SketchIndex::new();
        tidx.segments
            .push(RefSegment::new(t.clone(), "test".to_string(), 10, 0));

        let mut buckets: Buckets<false> = Buckets::new(&tidx);
        buckets.set_halflen(2, crate::buckets::MIN_HALFLEN);
        let bucket = BucketLoc::new(0, 1);

        let mut p_ht: H2Seed = H2Seed::default();
        p_ht.insert(
            0x111111,
            Seed::new(Kmer::new(1, 0x111111, false), 99, 3, 0, vec![5, 1].into()),
        );
        p_ht.insert(
            0x222222,
            Seed::new(Kmer::new(2, 0x222222, false), 999, 2, 1, vec![4, 2].into()),
        );
        p_ht.insert(
            0x444444,
            Seed::new(Kmer::new(3, 0x444444, false), 9, 1, 2, vec![3].into()),
        );

        let mapper: SHMapper<false, false, false> = SHMapper::new(&tidx);
        let lcs_cnt = mapper.lcs(&t, &buckets, &bucket, &p_ht);
        assert_eq!(lcs_cnt, 3);
    }
}
