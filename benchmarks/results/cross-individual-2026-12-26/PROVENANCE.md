# Cross-individual truth: HG002 reads mapped against CHM13

Measured 2026-12-26 on `galaxy` (aarch64). Working directory
`/data/mybook/scratch/xind-truth`. Scripts: [`../../../simulate/lift_truth.py`](../../../simulate/lift_truth.py)
and [`../../../simulate/score_lifted.py`](../../../simulate/score_lifted.py).

## Why

Every accuracy figure in `RESULTS.md` rests on **B02**, whose reads are simulated
from CHM13 and mapped against CHM13. Such a dataset carries no structural
variation, no heterozygosity and no sequence absent from the reference, so it
cannot measure how much of the reported accuracy is an artefact of that
circularity. This experiment removes it: reads come from a **different
individual**.

## Inputs

| | |
|---|---|
| source | HG002 Q100 haplotypes, `~/certa-truth/hap/mat_Y_EBV_MT.fa` and `pat_X_EBV_MT.fa` |
| target | CHM13, `~/bench-refs/REF-HS1.oneline.fa` |
| alignment | `minimap2 2.27 -x asm5 -c --secondary=no -t 32`, target first |
| alignment cost | 3399.8 s wall, 30.7 GB peak RSS, 23,324 records, 1,436,881 aligned blocks |
| simulation | `simulate_reads.py --n 62500 --len 24000 --sub 0.005 --ins 0 --del 0`, seeds 20261226 / 20261227 |
| shmap | built at `2cf9577`, `-k 25 -r 0.01 -t 0.4 -d 0.075 -o 0.3 -@ 32` |
| Winnowmap2 | 2.03, `-W REF-HS1.repetitive.k15.txt -t 32 -x map-pb` (B02's preset) |

Read count and error profile match B02 deliberately. Both mappers indexed from
scratch, so the timings are whole-run and comparable.

## Liftover

Rules follow `bench/truth_lift.py` from the CERTA project (Panchev et al.),
reimplemented for single-end long reads on CHM13: both ends in one alignment
record, projected span within 50 bases of the read's, an end inside an insertion
snapped inward at most 10 bases. A read failing any of these has **no linear
truth**.

| report | reads | truth | no_linear_truth | no_alignment |
|---|---:|---:|---:|---:|
| maternal | 62,020 | 53,665 (86.53%) | 8,350 (13.46%) | 5 |
| paternal | 62,334 | 53,841 (86.38%) | 8,490 (13.62%) | 3 |
| **total** | **124,354** | **107,506 (86.46%)** | **16,840 (13.54%)** | 8 |

The two independent haplotypes agree within 0.15 pp. Failures concentrate on
chr9, chr1, chr2, chr6, chr7 — heterochromatin, segmental duplications, MHC —
which is where cross-individual divergence lives, not uniformly.

## Results

See [`scores.tsv`](scores.tsv). Over the 107,506 labelled reads:

| mapper | correct | accuracy | wrong_q60 | wall | peak RSS |
|---|---:|---:|---:|---:|---:|
| shmap Containment | 106,591 | **99.149%** | 70 | 402 s | **2.62 GB** |
| shmap Jaccard | 106,539 | 99.101% | 137 | 397 s | 2.51 GB |
| Winnowmap2 | 106,713 | **99.262%** | 452 | 530 s | 8.86 GB |
| minimap2 | 106,717 | **99.266%** | **0** | **114 s** | 8.15 GB |

`wrong_q60` counts reads placed **wrongly while claiming mapq 60** — a confident
falsehood no downstream filter can recover from, as opposed to a reported
ambiguity at mapq 0.

Against B02 at the same operating point and under the same scoring rule (mapeval
overlap: shmap 123,984/125,000 = 99.187%, Winnowmap2 124,559/125,000 = 99.647%, gap
575 reads = 0.46 pp), the cross-individual gap is **0.113 pp** — a **~4x narrowing**.
shmap loses 0.038 pp moving off same-reference truth; Winnowmap2 loses 0.385 pp, ten
times more. A substantial part of Winnowmap2's B02 advantage was an artefact of
simulating against the reference being mapped. shmap makes 6.5x fewer confident
errors than Winnowmap2.

**Scoring rule, and the two B02 figures.** `validate_paf.py --truth` reports two
criteria: *endpoint* (within one read length; the repo's original rule) and *mapeval
overlap* (intersection/union > 0.1). On the same retained B02 PAF they give 124,008
= 99.2064% and 123,984 = 99.1872%. Winnowmap2 with one primary record per read is
124,559 = 99.6472% under both. RESULTS.md's headroom table uses endpoint (hence its
0.44 pp / 551-read gap); its density and −M tables use mapeval. This experiment uses
**mapeval**, matching `concordance.py` and the rule `validate_paf.py` says to quote
against published numbers. Verified 2026-12-26.

**minimap2 does not favour us.** It is the fastest of the four (3.5x faster than
shmap), marginally the most accurate, and makes **no** confident misplacements —
more conservative with mapq (102,680 reads at 60 vs Winnowmap2's 106,752). **No
speed or accuracy claim against minimap2 is supported here.** shmap's distinctive
property is **memory**: 2.62 GB against 8.15 and 8.86 GB, roughly threefold.

minimap2 2.27, `-x map-pb -t 32`, same reads and reference, indexing from scratch
like the others.

## Limits, stated

- **13.54% of reads are unplaceable by any mapper.** Never quote 99.15% alone.
  Counting the unlabelled reads as failures gives 85.7%. The honest form is
  "99.15% of reads with a 1:1 correspondence; 13.54% have none".
- **Not a paired comparison.** B02 uses 125,000 reads simulated from CHM13; this
  uses 107,506 from HG002. The difference is indicative, not a controlled
  before/after on one read set.
- **The liftover is an alignment.** Assembly-to-assembly, which is far more
  reliable than read-to-reference and is the standard GIAB approach, but not
  alignment-free truth. Reads ambiguous in the assembly alignment are unlabelled,
  not guessed.
- **One error profile.** 0.5% substitutions, no indels, 24 kb. Higher error or an
  ONT profile may behave differently; §9's threshold cliff is not probed here.
- **One target reference, one source individual.** No second individual, so
  individual-to-individual variation in the unlabelled fraction is unmeasured.

## Reproducing

```
minimap2 -x asm5 -c --secondary=no -t 32 CHM13.fa hap_mat.fa hap_pat.fa > aln.paf
simulate_reads.py --ref hap_mat.fa --n 62500 --len 24000 --sub 0.005 --seed 20261226 -o sim_mat.fa
simulate_reads.py --ref hap_pat.fa --n 62500 --len 24000 --sub 0.005 --seed 20261227 -o sim_pat.fa
samtools faidx CHM13.fa
lift_truth.py sim_mat.fa aln.paf CHM13.fa.fai -o lifted_mat.fa --report lift_mat.tsv
lift_truth.py sim_pat.fa aln.paf CHM13.fa.fai -o lifted_pat.fa --report lift_pat.tsv
# combine with mat_/pat_ header prefixes, then map, then:
score_lifted.py map.paf mat=lift_mat.tsv pat=lift_pat.tsv
```

**Two traps found while building this, both of which produced plausible but wrong
numbers before being caught:**

1. shmap emits the **whole header token** as the PAF query name, because the
   paftools truth header contains no whitespace. Strip at the first `!`.
2. Each haplotype FASTA also carries contigs named for the **other** haplotype
   (1,307 maternal-file reads and 2,925 paternal-file reads land on
   opposite-named contigs). Deriving the haplotype from the contig name mislabels
   those reads and collides truth keys, silently dropping 3,470 of 107,506 rows.
   Take the haplotype from the **source file**, and assert the loaded truth count
   equals the summed truth rows before trusting any score.
