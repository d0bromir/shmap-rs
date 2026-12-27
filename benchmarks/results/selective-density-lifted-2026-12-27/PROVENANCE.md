# Selective density on lifted truth

Measured 2026-12-27 on `galaxy` (aarch64), `/data/mybook/scratch/xind-truth`.
Binary built at `2cf9577`. Reads: the 107,506 labelled cross-individual reads from
[`../cross-individual-2026-12-26/`](../cross-individual-2026-12-26/PROVENANCE.md).

## Question

`RESULTS.md` §8 measured selective density on B02 — reads simulated from the reference
they are mapped against — and found it recovers 78–90% of the global-density gain.
Does that hold when truth comes from a different individual?

## Method

The stock binary driven by [`profiling/selective_density.py`](../../../profiling/selective_density.py),
unchanged:

1. pass 1 at `r=0.01` over the whole reference (`k=25 t=0.4 d=0.075 o=0.3`, Containment, 32 threads)
2. `regions` — reference intervals of every `mapq < 60` placement, padded 30 kb, merged
3. `mini-ref` — those intervals cut out as `chrom:start` records
4. `select` — the reads pass 1 left ambiguous
5. pass 2 at `r=0.10` against the mini-reference only
6. `merge` — translate pass-2 coordinates back and substitute

Scored with [`simulate/score_lifted.py`](../../../simulate/score_lifted.py) against the
lifted truth, same overlap rule as every other figure here.

Region derivation used **no annotation and no truth**: 655 intervals, **108.2 Mbp**
(3.5% of the genome), **3,207 of 107,506 reads (2.98%)** re-mapped.

## Results

See [`sd_scores.tsv`](sd_scores.tsv).

| | accuracy | correct | wrong at mapq 60 | wall | peak RSS |
|---|---:|---:|---:|---:|---:|
| pass 1, `r=0.01` | 99.149% | 106,591 | **70** | 402 s | 2.62 GB |
| **selective** | **99.258%** | 106,708 | **209** | +5.4 s | +1.43 GB |
| global dense, `r=0.10` | 99.281% | 106,733 | **69** | 509.8 s | 17.63 GB |

**Selective density captures 82.4% of the global-density gain** — 117 of 142 reads —
for **+1.3% wall** and no memory blowup. Global densification buys the remaining 25
reads for **1.27x wall and 6.7x memory**. That reproduces the B02 finding (78–90%) on
truth from a different individual.

## The catch, and its mechanism

**Selective density triples confident errors: 70 → 209. Global densification does not
(69).** Same reads, same dense rate, opposite effect on confidence.

The cause is structural, not statistical. Pass 2 maps against a **108 Mbp
mini-reference**, so a read whose paralogues lie outside the selected regions faces no
competition there and is reported at mapq 60. A full-reference dense pass sees those
paralogues and stays uncertain. The merge then substitutes that inflated confidence
into the genome-wide output.

So the two-pass scheme's accuracy gain is real, but **its mapq is not on the same scale
as a full-reference mapq** and must not be consumed as if it were. `correct_q60` rises
492 while total correct rises only 117 — confidence is inflated on correct placements
too, which is the same effect seen from the other side.

This is the acceptance-rule problem of `RESULTS.md` §8 appearing with a mechanism: there,
requiring mapq 60 from the dense pass rescued nothing; here, accepting its mapq
manufactures confident errors. Both follow from the dense pass being scored against a
reference that lacks the competing loci.

**Implication for the method:** the fix is to not trust pass-2 mapq — recompute
confidence against the full reference, or cap it. Untested here; the accuracy gain
stands independently of it.

## Why the headroom is smaller than on B02

| | B02 | lifted truth |
|---|---|---|
| dense regions | 181–241 Mbp | **108.2 Mbp** |
| ambiguous reads | 4.8–6.6% | **2.98%** |
| gain captured | 78–90% | **82.4%** |

The lifted set **already excludes the 13.54% of reads with no 1:1 counterpart** — the
SVs, missing sequence and alignment breaks, i.e. the hardest cases. What remains is
easier, so there is less for a dense pass to fix. The smaller region set is a property
of the read set, not a weakening of the method.

## Limits

- **One run per configuration**, no confidence intervals. The 25-read difference
  between selective and global dense is small.
- Containment only; Jaccard and bucket_SH not run here.
- One error profile (0.5% substitutions, 24 kb), one reference, one source individual.
- The mapq inflation is diagnosed from the reference sizes and the counts, not from an
  ablation that recomputes confidence. The proposed fix is untested.

## Reproducing

```
S=target/release/shmap; R=CHM13.fa; Q=xind_reads.fa
$S -p $Q -s $R -k 25 -r 0.01 -t 0.4 -d 0.075 -o 0.3 -m Containment -@ 32 > pass1.paf
python3 profiling/selective_density.py regions pass1.paf regions.bed --pad 30000
python3 profiling/selective_density.py mini-ref $R regions.bed mini_ref.fa
python3 profiling/selective_density.py select pass1.paf $Q ambiguous.fa
$S -p ambiguous.fa -s mini_ref.fa -k 25 -r 0.10 -t 0.4 -d 0.075 -o 0.3 -m Containment -@ 32 > pass2.paf
python3 profiling/selective_density.py merge pass1.paf pass2.paf selective.paf
$S -p $Q -s $R -k 25 -r 0.10 -t 0.4 -d 0.075 -o 0.3 -m Containment -@ 32 > global_dense.paf
python3 simulate/score_lifted.py selective.paf mat=lift_mat.tsv pat=lift_pat.tsv
```

`score_lifted.py` takes **one** PAF; pass several and the extras are parsed as report
specs and it exits. Score each separately.
