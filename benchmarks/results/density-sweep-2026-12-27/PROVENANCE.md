# Density sweep on published mappers: does the density result replicate?

Measured 2026-12-26/27 on `galaxy` (aarch64). Working directory
`/data/mybook/scratch/density-sweep`.

## Question

`RESULTS.md` §8 finds that raising shmap's sampling rate from `r=0.01` to `r=0.10`
recovers essentially all of the accuracy gap to Winnowmap2, while three scoring-side
interventions fail. Is that a property of *sketch density*, or of shmap's particular
algorithm? The test is to sweep density on two published mappers and see whether
accuracy follows.

## Method

| | |
|---|---|
| reads | B02 subset, **50,000** of the 125,000 (`sub50k.fa`, first 50k of `~/wgs24k/reads_24kbp_1x.fa`) |
| reference | CHM13, `~/bench-refs/REF-HS1.oneline.fa` |
| minimap2 | 2.27, `-x map-pb -w W -t 32` |
| Winnowmap2 | 2.03, `-W REF-HS1.repetitive.k15.txt -w W -t 32 -x map-pb` |
| W | 5, 10, 20, 50, 100, 200 |
| scoring | [`simulate/score_primary.py`](../../../simulate/score_primary.py) — **one primary record per read**, mapeval overlap (intersection/union > 0.1) |

A 50k subset gives roughly ±0.05 pp, enough for a trend at a fifth of the cost. The
full 125k was tried first and abandoned: `winnowmap -w 5` burned **6 h 14 m CPU** and
37.7 GB RSS with a 0-byte PAF, and its own log warns that a lower `-w` increases
runtime and memory (162,375,023 distinct minimizers, average spacing 2.983).

**Scoring every record would be wrong.** minimap2 emits 65,786 records for 50,000
reads at `w=5`; on the full set, 163,496 for 125,000. Counting secondaries as failures
reports 77.47% instead of 99.6%.

## The density axes are not the same

`-w` is a minimizer **window**; `r` is a FracMinHash **rate**. Minimizer density is
approximately `2/(w+1)`:

| W | density |
|---:|---:|
| 5 | 33.33% |
| 10 | 18.18% |
| 20 | 9.52% |
| 50 | 3.92% |
| 100 | 1.98% |
| 200 | 1.00% |

shmap `r=0.01` is **1.00%**; `r=0.10` is 10%. So **every window from 5 to 50 is denser
than shmap's sparse setting** — `w=50` is still ~4x denser. Matching `r=0.01` requires
`w ≈ 200`. The first sweep (5–50) therefore never entered the regime where shmap's
deficit lives, and its flat result was **inconclusive, not contradictory**. Points 100
and 200 were added to settle it.

## Results

See [`sweep_scores.tsv`](sweep_scores.tsv) and [`timings.tsv`](timings.tsv).

| W | density | minimap2 acc | wall | Winnowmap2 acc | wall | wm wrong_q60 |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 33.33% | 99.538% | 187 s | 99.618% | 8025 s | 0 |
| 10 | 18.18% | 99.538% | 99 s | 99.624% | 3677 s | 0 |
| 20 | 9.52% | 99.550% | 65 s | 99.616% | 1594 s | 0 |
| 50 | 3.92% | 99.540% | 47 s | 99.596% | 529 s | 0 |
| 100 | 1.98% | 99.476% | 43 s | 99.558% | 248 s | 2 |
| 200 | 1.00% | **99.308%** | 41 s | **99.478%** | 145 s | **15** |

minimap2 makes **zero** wrong-at-mapq-60 placements at every window.

One read is unplaced at `minimap2 -w 200`, so that point's denominator is 49,999
rather than 50,000; every other point scores all 50,000. The accuracy column is
computed over each point's own denominator.

## What it shows

**The density result replicates, but only below ~4% density.** Above that both
mappers are on a plateau: from `w=5` to `w=50` accuracy moves 0.012 pp (minimap2) and
0.028 pp (Winnowmap2) while wall time falls 4x and 15x. Below it, accuracy falls:
minimap2 loses **0.232 pp** from `w=50` to `w=200`, Winnowmap2 **0.118 pp**.

So densifying beyond ~4% buys nothing and costs 4–15x time; sparsifying below it does
cost accuracy. That is the same shape §8 reports for shmap, whose `r=0.01` sits at the
sparse end and gains 0.44 pp on densifying to `r=0.10`.

**Two further observations.**

- **Weighted sampling is more robust to sparsity**, as designed: Winnowmap2 loses
  0.118 pp where minimap2 loses 0.232 pp over the same range.
- **Confident errors appear only when sparse.** Winnowmap2's wrong-at-mapq-60 count is
  0 at every window down to 50, then 2 at `w=100` and **15** at `w=200`. Sparsity does
  not merely lose placements; it produces confident wrong ones. That is the
  confidence/accuracy decoupling of §8 appearing on a published mapper.

## Limits

- **50,000 reads, not 125,000.** ±0.05 pp; the 0.012–0.028 pp plateau spreads are
  within that noise and should be read as "flat", not as a ranking.
- **Not density-matched to shmap point-for-point.** `w=200` ≈ `r=0.01` in expected
  density, but minimizers and FracMinHash select differently, so this is an
  approximate correspondence, not an identity.
- **One dataset, one error profile.** B02, 0.5% substitutions, 24 kb. No indels, no
  cross-individual divergence.
- **`-w` is not the only density knob.** minimap2 v2.22+ also retains high-occurrence
  minimizers, so its effective density is not exactly `2/(w+1)`; the formula is the
  random-sequence approximation used to choose the range.

## Reproducing

```
# 50k subset
head -100000 ~/wgs24k/reads_24kbp_1x.fa > sub50k.fa
for W in 5 10 20 50 100 200; do
  minimap2 -x map-pb -w $W -t 32 CHM13.fa sub50k.fa > s_mm_w$W.paf
  winnowmap -W repetitive.k15.txt -w $W -t 32 -x map-pb CHM13.fa sub50k.fa > s_wm_w$W.paf
done
python3 simulate/score_primary.py s_mm_w*.paf s_wm_w*.paf
```
