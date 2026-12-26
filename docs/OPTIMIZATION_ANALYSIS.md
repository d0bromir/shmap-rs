# Can shmap-rs be made substantially faster *and* more accurate?

An analysis grounded in the measurements in [`../RESULTS.md`](../RESULTS.md), not
in speculation. Written 2026-12-26.

**Short answer.** Not both at once, under the current score. There is a lower bound
that ties repeat accuracy to seeding work, and a proved-tight pruning bound that
blocks the obvious speed route. Two changes do survive the analysis, and neither is
free: one buys accuracy at bounded cost, the other buys speed by giving up
byte-identity with the reference implementation.

---

## 1. Where the time actually goes

B04, Containment, share of `query_mapping` (RESULTS.md §5):

| stage | share |
|---|---:|
| `match_rest` (pruning + refine) | 36.0% |
| ⌐ `refine` | 22.3% |
| `prepare` | 20.4% |
| ⌐ `collect_kmer_info` | 11.5% |
| `match_seeds` | 20.9% |
| `sketching` | 20.7% |
| `bucket_merge` | 1.9% |

Two facts constrain everything below.

**The dominant stages are memory-latency-bound, not compute-bound.** That is why
SIMD (Q8), software prefetch (Q9) and 2-bit packing (Q10) all measured negative or
neutral: they attack arithmetic that is not the bottleneck.

**Almost all candidate work is wasted.** On 400k short reads, 601.4M buckets are
seeded and 593.9M fail the first pruning check at `thr = theta` — **98.6%**; only
7.6M reach `refine` ([`SPEEDUP_PROPOSALS.md`](SPEEDUP_PROPOSALS.md)). The cost is not
scoring candidates; it is *constructing and rejecting* them. The same document
records ~2,800 index hits per short read, one binary search each.

## 2. What has already been tried

Eleven optimizations are recorded as ruled out in RESULTS.md §11, each with a
measurement: NUMA index replication (net regression), SIMD, prefetch, 2-bit
packing, occupancy-chosen accumulator (cancels out), dead/duplicated per-read work
(~4%, taken), `target-cpu=native` (regression), `--max-dense-slots`, narrowing the
refine sweep, and discriminative sketching (fails at genome scale).

One of these is not an empirical negative but a **proof**: the Jaccard pruning
bound `hseed` is *the tightest admissible bound the tracked counts allow* (Q7).
That is the important one, because it closes the most obvious route.

## 3. Why pruning cannot be tightened

The tempting improvement is a positional bound. A true placement is collinear, so
the number of matched seeds on a single diagonal — or its LIS — is at most the
distinct matched count, and usually far below it. Maintaining a diagonal histogram
is cheap and incremental. It would prune much harder.

**It is not admissible here.** shmap scores by *k-mer set overlap*, which is
position-blind: a bucket's score counts matching k-mers regardless of their
arrangement. Non-collinear matches genuinely contribute to the score the mapper
computes. A collinearity bound would therefore reject buckets whose actual score
passes — a false negative, which breaks exactness.

This is not an implementation detail to be engineered around; it is a property of
the objective. **Tightening the bound requires changing the score**, and RESULTS.md
§8 measured three scoring changes: all three lost accuracy monotonically.

So: given the score, pruning is already optimal. Given a different score, accuracy
regresses. That door is closed from both sides.

## 4. The accuracy–speed bound

Let

- `r` — sampling rate,
- `L` — read length in k-mers,
- `D` — number of *copy-discriminating* k-mer positions the read spans (PSVs that
  distinguish its true copy from its paralogues).

FracMinHash retains each position independently with probability `r`, so the number
of retained discriminating k-mers is `Binomial(D, r)` and

```
P(no discriminating evidence retained) = (1 - r)^D
```

To place correctly with failure probability at most `ε` you need `(1-r)^D ≤ ε`, so

```
r  ≥  1 - ε^(1/D)  ≈  ln(1/ε) / D      (for small r)
```

Index probes scale with the retained read k-mers, i.e. with `r·L`. Substituting:

```
probes  ≳  L · ln(1/ε) / D
```

**In repeats `D ≪ L`** — a read spans few PSVs but many k-mers. So the seeding work
is lower-bounded by `L/D`, which is large. You cannot drive `r → 0` for speed and
keep repeat accuracy: the evidence is simply not in the sample.

This is the mechanism RESULTS.md §8 observed empirically (three scoring-side
interventions failing because "the limit is information, not arithmetic"), stated
as a bound. It also explains why raising `r` from 0.01 to 0.10 recovered essentially
all of the accuracy gap: it multiplied the expected retained evidence tenfold.

**The only escape is to make `r` spatially varying.** Raise it where `D` is small
(repeats) and keep it low where `D` is large (unique sequence). Then the total
probes are `Σ r(x)` over the read, and the bound is satisfied locally without paying
genome-wide.

That is *selective density*. The bound says it is not one option among many — it is
the shape any solution must take.

**Why the naive version of this fails.** Discriminative sketching tried to raise the
effective rate by force-retaining unique-near-repetitive k-mers. On HS1 that
predicate matched **1.54 billion** k-mers — ~50% of all windows, a 50× overshoot —
because real repeats are interspersed, so almost every unique k-mer is within `k-1`
of a repetitive one. The bound is satisfied, but at a cost that defeats the purpose.
**The predicate must select regions, not individual k-mers.**

## 5. What survives

### 5.1 Accuracy: index-time region selection (bounded, concrete)

Selective density currently derives regions from a **first mapping pass**
(`mapq < 60`, padded, merged). That costs a second pass and caps the gain: its
ceiling is 528 of 582 recoverable reads, because a read whose truth lies outside the
derived regions can never be rescued.

Deriving regions at **index time** from local k-mer multiplicity instead would:

- remove the second pass entirely — one index, one pass;
- make the region set **read-set-independent**, so it is a property of the reference
  rather than of one read sample;
- keep the cost bounded *by construction*, since regions are contiguous intervals
  rather than a per-k-mer predicate that can degenerate.

This is the concrete next experiment, and it is already named as open in
RESULTS.md §11. The risk is known and must be tested first: a multiplicity-based
region criterion could also over-select, as the per-k-mer version did. **Run the
genome-scale cost probe before any accuracy work** — that ordering is what killed
discriminative sketching for an hour of compute instead of weeks.

Expected gain: most of the 78–90% already measured, at *less* than the 3.0–3.5× wall
selective density currently costs, because the second pass disappears. Not a new
accuracy ceiling — the same one, cheaper.

### 5.2 Speed: minimizer-window seeding (real, but costs byte-identity)

The remaining lever is **candidate generation**, not pruning. Today every retained
read k-mer probes the index (~2,800 hits per short read). Minimizers reduce that by
a factor of roughly `w` with a *provable* coverage guarantee: any window of `w`
consecutive k-mers contains its minimizer, so a match spanning at least `w` k-mers
cannot be missed if seeding uses window minimizers.

This is exactly why minimap2 is faster — measured here at **3.5× faster** than
shmap-rs on the cross-individual workload, with zero confident misplacements.

**The cost is the port's defining property.** Changing which candidates are
generated changes tie-breaks and therefore output. It cannot be byte-identical to
the reference C++. It would be a new mode with its own correctness gate, not an
optimization of the existing one — and it moves shmap-rs toward being a
minimap2-like mapper rather than a faithful implementation of a different algorithm.

Whether that is worth doing is a product decision, not a performance one. The
measurements say the speed is available; they also say what it costs.

## 6. What cannot work, and why

| idea | why not |
|---|---|
| Tighter pruning bound | `hseed` proved tightest for the tracked counts (Q7); positional bounds are inadmissible because the score is position-blind |
| Better scoring to fix repeats | three interventions measured, all monotonically worse; the limit is retained information, not arithmetic |
| Uniform densification | satisfies the bound but costs 7× memory and 6.6× wall on real reads |
| Per-k-mer discriminative retention | predicate captures ~50% of a real genome; 107 GB peak |
| SIMD / prefetch / packing | dominant stages are memory-latency-bound; all measured negative or neutral |
| Both large speed *and* large accuracy gain at once | the bound ties repeat accuracy to seeding work `≳ L·ln(1/ε)/D`; only spatially varying `r` escapes, and that is a cost reallocation, not a free gain |

## 7. Honest bottom line

There is no change that makes shmap-rs substantially faster **and** substantially
more accurate while keeping its score and its byte-identity. The pruning bound is
proved tight, the scoring alternatives are measured worse, and the accuracy bound
ties repeat placement to seeding work.

What is available:

1. **Index-time region selection** — the same accuracy gain as selective density,
   cheaper, read-set-independent. Bounded, concrete, and the next thing to try. Test
   its genome-scale cost first.
2. **Minimizer-window seeding** — real speed, provable coverage, at the cost of
   byte-identity. A different tool, honestly labelled.

The one thing the measurements do support claiming today is **memory**: 2.62 GB
against minimap2's 8.15 GB and Winnowmap2's 8.86 GB, roughly threefold, which is what
the read-sized accumulator buys. That is a real and distinctive property, and it is
not threatened by either bound above.
