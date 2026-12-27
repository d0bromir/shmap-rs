# FINDINGS — exploratory studies and their conclusions

What was tried, what it showed, what was concluded — including work whose code was
reverted, so a negative is not lost with its implementation. Measurements live in
[`../RESULTS.md`](../RESULTS.md); every number here was measured on the hosts named.

**Read this table, then only the section you need.** Each row is a study; the
sections below carry its evidence.

| § | study | verdict |
|---|---|---|
| 1 | Discriminative sketching — force copy-discriminating k-mers into a sparse sketch | **Rejected.** Works on an isolated array (72.05% → 96.70%), captures ~50% of a real genome (1.54 B k-mers, 107 GB) |
| 2 | Why rarity weighting loses | **Explained.** Sequencing error manufactures false PSVs; rare k-mers in an array are enriched for noise |
| 3 | Centre-complement hash collision | **Real but narrow.** Exactly `1/(3k)` at odd k, 0 at even k; belongs to XOR, not ntHash. Upstream report, not a paper |
| 4 | Cross-individual truth + density replication | **The strongest results.** Winnowmap2's advantage narrows ~4x; the density effect replicates on published mappers below ~4% density |
| 5 | What is publishable | Software paper now; selective density needs re-measurement; two claims are anticipated by prior art |
| 6 | Provenance lessons | Seven traps that cost real time |
| 7 | Attribution | Ivanov cannot be an author; credit Medvedev with him |

**One sentence, if you read nothing else:** repeat accuracy is bounded by retained
information, not by scoring; the bound can only be escaped by varying sampling
density in space; and the competitor's apparent advantage was partly an artefact of
simulating reads from the reference they are mapped against.

---

## 1. Discriminative sketching — worked on a fixture, failed at genome scale

**Idea.** [`../RESULTS.md`](../RESULTS.md) §8 established that three *scoring*-side
interventions fail because at `r=0.01` a read retains none of the paralog-specific
variants (PSVs) that would pick the right copy: "the limit is information, not
arithmetic". This acted on the *sampling* side instead — force-retain
copy-discriminating k-mers into an otherwise sparse sketch, derived from the
reference alone with no annotation and no truth.

**Implementation.** An opt-in `--discriminative-sketch` on `FracMinHash`, applied
to reference and reads alike (containment is a ratio over both sketches). The
derivation counted every canonical k-mer, then forced globally-unique k-mers
lying within `k-1` of a k-mer occurring ≥ `--disc-min-neighbors` times. Default
output stayed byte-identical; the full suite passed.

**Fixture result.** 20 near-identical 5 kb copies in tandem, 10 PSVs each at
independent positions, 2000 reads of 3 kb wholly inside one copy, 0.5%
substitutions, `k=25 t=0.4`. Correct-copy placement:

| arm | correct copy |
|---|---|
| uniform `r=0.01` | 72.05% |
| uniform `r=0.10` | 97.85% |
| **discriminative `r=0.01`** | **96.70%** |

95.5% of the dense-sampling gain at half the per-read sketch (152 vs 295 k-mers)
and half the index hits. It survived hardening — PSVs correlated through a
duplication tree, indels in the reads, and a matched-total-divergence control —
and under indels it *beat* global densification (97.40% vs 96.75%; correlated
97.30% vs 96.90%). At matched divergence (22 PSVs/copy, both with indels),
correlation cost ~7.9 pp at the sparse rate (86.45% → 78.55%) and the method still
recovered.

**Genome-scale result — rejected.** Measured with a derive-only cost probe,
`k=25`, `min-neighbors 2`:

| reference | wall | peak RSS | forced k-mers | effective density |
|---|---|---|---|---|
| chrY, 62 Mbp | 12 s | 1.42 GB | 8 630 000 | ~14% |
| HS1, 3.1 Gbp (galaxy, aarch64) | 1963.92 s | 107 198 156 kB | **1 544 644 203** | **~50%** |
| HS1, 3.1 Gbp (a2, x86_64) | 4308.42 s | 107 200 096 kB | **1 544 644 203** | **~50%** |

The forced count is **bit-identical across architectures**; peak RSS agrees within
0.002%. Each forced hash is globally unique and matches exactly one reference
window, so the sketch goes from ~31 M sampled at `r=0.01` to ~1.57 B — a **50×
density overshoot**. The retained forced set alone is ~18 GiB.

**Cause.** Real genomes have *interspersed* repeats (Alu, LINE, satellites, SDs),
so most unique k-mers sit within 24 bp of a repetitive one and the criterion
captures half the genome. The fixture's 10 kb unique flanks isolated the array and
hid this.

**The transferable lesson.** Every hardening applied to that fixture was about
repeat *biology* — correlation, indels, divergence — and none about genomic
*context*, which is what broke. **A fixture can validate a mechanism perfectly and
still conceal its scaling failure.** Run the genome-scale cost probe before
investing in real-read validation; here it cost about an hour of compute and killed
the direction before weeks of accuracy work.

**Status.** Mapper change and its two probes reverted. The negative is also
recorded in [`../RESULTS.md`](../RESULTS.md) §11. A stricter criterion
(high-multiplicity neighbourhood, restricted to high-identity arrays) is untested
and would need the same kill-test first. **Selective density (§8) is unaffected** —
it densifies only MAPQ-uncertain regions with the stock binary, so its cost is
bounded by construction rather than by a criterion that can degenerate.

---

## 2. Sequencing errors manufacture false PSVs

Found while hardening the fixture above, and worth keeping independently: it
explains a negative that [`../RESULTS.md`](../RESULTS.md) §8 had recorded without a
mechanism.

A substitution can recreate *another* copy's PSV k-mer exactly. Reads carrying at
least one discriminating k-mer owned by a **wrong** copy:

| copies | uniform | dense | discriminative |
|---|---|---|---|
| 4 | 0.85% | 4.95% | 29.05% |
| 20 | 4.05% | 28.35% | 85.25% |
| 100 | 20.65% | 81.20% | **100%** |

At `error=0` it is **0% everywhere**. More copies means more opportunities. The
count still wins — roughly 117 true evidence k-mers against 1–2 false — so an
argmax over evidence survives, but *uniqueness* does not.

**Consequence.** §8 records that rare-k-mer support was *anti*-correlated with the
correct repeat copy across every exponent 0.05–2.0, without explanation. Here it
is: inside an array, rare k-mers are enriched for error-created false PSVs, so a
tie-break that prefers rare support is preferring noise.

**Status.** The probe that measured this was reverted with §1. The numbers are
kept here because the mechanism explains an existing published negative.

---

## 3. A structural blind spot in XOR canonical hashing

**Result.** `canonical` is `h_fw ^ h_rc`. Position `i` of a window rotates by
`k-1-i` forward and `i` reverse, so for **odd `k`** the centre satisfies
`i == k-1-i` and a complement-pair substitution (A↔T, C↔G) there cancels exactly:
`(fw^d) ^ (rc^d) == fw^rc`. The mechanism is **seed-independent**, since for a
complement pair `comp(old)=new` and `comp(new)=old`.

Exhaustive census over every single substitution of every window
([`../profiling/centre_collision_probe.rs`](../profiling/centre_collision_probe.rs)):

| k | trials | hash unchanged | centre complement | off-centre complement | non-complement |
|---|---|---|---|---|---|
| 25 | 1 498 200 | **1.3333%** | **100.00%** | 0.0000% | 0.0000% |
| 24 | 1 438 344 | **0.0000%** | — | 0.0000% | 0.0000% |

Exactly `1/(3k)`, and the centre case is the whole effect — no background.

**It belongs to XOR, not to ntHash.** Three-way census in
[`../tests/nthash_equivalence.rs`](../tests/nthash_equivalence.rs):

| canonical form | unchanged at k=25 | centre complement |
|---|---|---|
| **XOR** (shmap) | **1.3333%** | **100%** |
| `min` (`nthash` crate) | 0.0000% | 0% |
| `sum` (ntHash2, `seq-hash`) | 0.0000% | 0% |

**Scope correction worth recording:** `simd-minimizers`' documentation says it
"computes the xor of the hash of the forward and reverse complement k-mer", which
briefly suggested the blind spot was not shmap-only. Reading the source reverses
that — it delegates to `rust-seq/seq-hash`, whose `NtHasher` forms the canonical
hash by **wrapping sum** (`fw_out.wrapping_add(rc_out)`). The documentation is
stale. Among every implementation checked, **XOR canonicalisation is
shmap-specific**, inherited from the C++ original. *Verify canonical-form claims
against source, never documentation.*

**Consequences.** Hash survival exceeds exact-sequence survival by **+0.15 pp** at
`k=25, e=0.5%` (measured 0.1499 pp against 0.1473 pp predicted by
`e(1-e)^(k-1)/3`), rising to **+0.64 pp** at `e=5%`. The mapper matches by hash, so
`(1-e)^k > t` slightly understates its survival at odd `k`; and a PSV that is a
complement swap at a window centre is undetectable in principle.

**A hypothesis this falsified.** It was proposed as the explanation for §9's
"88.28% measured vs 88.2% predicted" survival gap. It is not:
`simulate/measure_error_rate.py` tests exact string membership, not hashes, so the
collision cannot affect that number; and the quoted prediction was an arithmetic
slip — `(1-0.00498)^25 = 88.2664%`, while 88.2% is the `e=0.005` value. Against the
correct prediction the gap is **+0.0136 pp**, i.e. no anomaly. §9 was corrected at
source.

**Publication assessment.** Exact, structural, and previously unremarked — the
known collision analysis (curiouscoding.nl/posts/nthash2-collisions/) covers
*multi-position* rotation gadgets needing 3+ equalities and explicitly involves
characters that are **not** reverse complements. But it is one tool's
canonicalisation choice with a ~1.3% / ≤0.7 pp effect, so it reads as an upstream
bug report rather than a standalone paper.

---

## 4. Cross-individual truth — the circularity objection, measured

Every accuracy figure in [`../RESULTS.md`](../RESULTS.md) rested on **B02**, whose
reads are simulated from CHM13 and mapped against CHM13. Such a dataset carries no
structural variation, no heterozygosity and no sequence absent from the reference,
so it cannot say how much of the reported accuracy is an artefact of that
circularity. This closes it: reads come from a **different individual**.

Full provenance, inputs and reproduction:
[`../benchmarks/results/cross-individual-2026-12-26/`](../benchmarks/results/cross-individual-2026-12-26/PROVENANCE.md).

**Method.** Simulate 24 kb reads at B02's error profile from both HG002 Q100
haplotypes; align the haplotypes to CHM13 (`minimap2 -x asm5 -c`); project each
read's origin through that alignment; map against CHM13; score with the same
overlap criterion as `concordance.py`. Projection rules follow the CERTA project's
`truth_lift.py`, reimplemented for single-end long reads on CHM13.

**13.54% of HG002 reads have no 1:1 CHM13 counterpart** — an SV, sequence missing
from CHM13, or an alignment break. The two haplotypes agree within 0.15 pp
(maternal 13.46%, paternal 13.62%), and failures concentrate on chr9, chr1, chr2,
chr6, chr7: heterochromatin, segmental duplications, MHC. Not uniform, which is
what a coordinate bug would look like.

**Results over the 107,506 labelled reads:**

| mapper | accuracy | wrong_q60 | wall | peak RSS |
|---|---:|---:|---:|---:|
| shmap Containment | **99.149%** | 70 | 402 s | **2.62 GB** |
| shmap Jaccard | 99.101% | 137 | 397 s | 2.51 GB |
| Winnowmap2 | **99.262%** | 452 | 530 s | 8.86 GB |
| minimap2 | **99.266%** | **0** | **114 s** | 8.15 GB |

**The finding is about the competitor, not about us.** Against B02 at the same
operating point and under the same scoring rule (mapeval overlap: shmap
123,984/125,000 = 99.187%, Winnowmap2 124,559/125,000 = 99.647%, gap 575 reads =
**0.46 pp**), the cross-individual gap is **0.113 pp** — a **~4x narrowing**. shmap
loses 0.038 pp moving off same-reference truth; Winnowmap2 loses **0.385 pp**, ten
times more. So a substantial part of Winnowmap2's apparent B02 advantage was an
artefact of simulating against the reference being mapped. shmap makes **6.5x fewer
confident errors than Winnowmap2** (70 vs 452).

**The two B02 figures in RESULTS.md are two criteria, not two measurements.**
`validate_paf.py --truth` reports *endpoint* (an endpoint within one read length —
the repo's original rule) and *mapeval overlap* (intersection/union > 0.1) side by
side. On the same retained PAF: endpoint 124,008 = 99.2064%, mapeval 123,984 =
99.1872%. Winnowmap2 with one primary per read is 124,559 = 99.6472% under **both**.
So the headroom section's 0.44 pp / 551-read gap is the endpoint rule applied
consistently, and the tables' 99.187% is mapeval. Verified 2026-12-26; documented at
source in RESULTS.md. **Quote mapeval against published numbers** — it is the rule
`concordance.py` and this experiment use.

**minimap2 does not favour us and must be stated plainly.** It is the fastest of
the four (**3.5x faster than shmap**), marginally the most accurate, and makes
**no** confident misplacements — it is more conservative with mapq (102,680 reads
at 60 against Winnowmap2's 106,752). **No speed or accuracy claim against minimap2
is supported by this experiment.** shmap's distinctive property here is **memory**:
2.62 GB against 8.15 and 8.86 GB, roughly threefold, which is what the read-sized
accumulator buys. All timings include indexing from scratch.

**Never quote 99.15% alone.** Counting the unplaceable 13.54% as failures gives
85.7%. The honest form is *"99.15% of reads with a 1:1 correspondence; 13.54% have
none"*.

**Limits.** Not a paired comparison — B02 uses 125,000 reads from CHM13, this
107,506 from HG002, so the difference is indicative rather than a controlled
before/after. The liftover is an alignment: assembly-to-assembly, far more reliable
than read-to-reference and the standard GIAB approach, but not alignment-free
truth. One error profile (0.5% substitutions, no indels, 24 kb), one target
reference, one source individual.

**Two traps that produced plausible but wrong numbers before being caught.** shmap
emits the whole header token as the PAF query name, so truth keys must strip at the
first `!`. And each haplotype FASTA carries contigs named for the *other* haplotype,
so deriving the haplotype from the contig name mislabels reads and collides keys —
it silently dropped 3,470 of 107,506 truth rows. Take the haplotype from the source
file, and assert the loaded count equals the summed truth rows.

### Replication on published mappers (2026-12-27)

The density effect is not shmap-specific. Sweeping the minimizer window on minimap2
and Winnowmap2 over a 50,000-read B02 subset, one primary record per read, mapeval:

| w | density | minimap2 | Winnowmap2 | wm wrong_q60 |
|---:|---:|---:|---:|---:|
| 5 | 33.3% | 99.538% | 99.618% | 0 |
| 10 | 18.2% | 99.538% | 99.624% | 0 |
| 20 | 9.5% | 99.550% | 99.616% | 0 |
| 50 | 3.9% | 99.540% | 99.596% | 0 |
| 100 | 2.0% | 99.476% | 99.558% | 2 |
| 200 | 1.0% | **99.308%** | **99.478%** | **15** |

**A window and a rate are different axes.** Minimizer density is ~`2/(w+1)`, so `w=50`
is still ~4% — four times denser than shmap `r=0.01`. Matching `r=0.01` needs `w≈200`.
The first sweep (5–50) was flat and therefore **inconclusive, not contradictory**: it
never entered the sparse regime. Points 100 and 200 settled it.

**The effect replicates below ~4% density.** Above it both mappers plateau (0.012 and
0.028 pp spread) while wall time falls 4x and 15x. Below it minimap2 loses 0.232 pp and
Winnowmap2 0.118 pp from `w=50` to `w=200`. Densifying past the plateau buys nothing
and costs an order of magnitude.

Two unexpected findings: **weighted sampling is more robust to sparsity**, as designed
(Winnowmap2 loses half what minimap2 loses); and **confident errors appear only when
sparse** — Winnowmap2's wrong-at-mapq-60 is 0 down to `w=50`, then 2 and 15. Sparsity
does not merely lose placements, it produces confident wrong ones. minimap2 makes none
at any window.

Full provenance: [`../benchmarks/results/density-sweep-2026-12-27/`](../benchmarks/results/density-sweep-2026-12-27/PROVENANCE.md).


### Selective density on lifted truth (2026-12-27)

The B02 selective-density figures were the last accuracy claim resting only on
same-reference simulation. Re-run on the lifted reads, same driver, no annotation:
655 intervals, **108.2 Mbp**, **3,207 of 107,506 reads (2.98%)** re-mapped.

| | accuracy | wrong at mapq 60 | wall | peak RSS |
|---|---:|---:|---:|---:|
| pass 1 `r=0.01` | 99.149% | **70** | 402 s | 2.62 GB |
| **selective** | **99.258%** | **209** | +5.4 s | +1.43 GB |
| global dense `r=0.10` | 99.281% | **69** | 509.8 s | 17.63 GB |

**Captures 82.4% of the global-density gain** (117 of 142 reads) for **+1.3% wall** and
no memory blowup; global densification buys the remaining 25 reads for 1.27x wall and
6.7x memory. The B02 finding (78–90%) holds on cross-individual truth.

**The catch, with a mechanism.** Confident errors triple, 70 → 209, while global
densification does not (69). Pass 2 maps against a 108 Mbp mini-reference, so a read
whose paralogues lie outside the selected regions faces no competition there and is
reported at mapq 60; a full-reference dense pass sees them and stays uncertain. The
merge substitutes that inflated confidence genome-wide. **Pass-2 mapq is not on the
same scale as a full-reference mapq.** The fix — recompute or cap it — is untested; the
accuracy gain stands independently.

Smaller headroom than B02 (108 Mbp / 2.98% vs 181–241 Mbp / 4.8–6.6%) because the lifted
set already excludes the reads with no counterpart, i.e. the hardest cases. A property
of the read set, not a weakening of the method.

Provenance: [`../benchmarks/results/selective-density-lifted-2026-12-27/`](../benchmarks/results/selective-density-lifted-2026-12-27/PROVENANCE.md).


---

## 5. What is publishable, and what is not

Assessed against the literature, not against enthusiasm.

| contribution | verdict |
|---|---|
| The port + reproducibility apparatus | **Publishable now.** Software paper (JOSS). Engineering, not science. |
| Selective sketch density (§8, §4) | **Novel scheme, but not a demonstrated improvement — do not recommend.** Measured on lifted truth: +0.109 pp overall yet mapq-60 precision *falls* 99.933% → 99.801%, because pass-2 mapq is computed against a truncated reference. Global densification is better on every quality axis and worse only on cost. Its value is diagnostic: 82% of the achievable gain sits in 3.5% of the genome, and the confidence artifact threatens any two-pass scheme. |
| Cross-individual truth (§4) | **Measured, and the strongest new result.** Not a method but a validation that changes the competitive claim: Winnowmap2's B02 advantage narrows 4x, and shmap makes 6.5x fewer confident errors. Belongs in the paper. |
| Discriminative sketching (§1 above) | **Rejected at genome scale.** Works on isolated arrays; that is not a mapper contribution. |
| Centre-complement collision (§3) | Real and exact, but shmap-specific and small. Upstream report, not a paper. |
| False-PSV mechanism (§2) | A section, not a paper. Explains an existing negative. |
| "Density beats scoring in repeats" | **Anticipated** — Li 2021 (minimap2 v2.22 retains more minimizers for repeats), Winnowmap 2020 (weighted sampling), Ndiaye 2024 survey. |
| "Errors concentrate in satellite" | **Anticipated** — mapquik reports 94.4% of its unmapped-at-Q60 reads there. |
| Error-distribution cliff (§9) | Partly anticipated — Badread, CycSim (GigaScience 2026) already model heterogeneity. The quantified cliff and envelope are the contribution. |

**Standing limits on accuracy claims.** The circularity objection is now measured
(§4): moving to cross-individual truth cost shmap 0.038 pp and narrowed
Winnowmap2's apparent advantage 4x. What remains unmeasured is **real-read
accuracy** — concordance with Winnowmap2 is agreement with another mapper's
estimate, not truth — and behaviour at higher error rates or an ONT profile, where
§9's threshold cliff is not probed by the 0.5%-substitution profile used here.

---

## 6. Provenance lessons

These cost real time and are recorded so they are not paid for twice.

1. **A promoted result set can describe an unmerged branch.** `current` had been
   measured at `18d0f83627b5` on `fix/bounded-output-pipeline`, 7 commits not
   reachable from `main`. Every headline figure described a different program from
   the released one. Check the manifest commit before quoting numbers for a
   release.
2. **Benchmark the release commit before tagging it.** Tagging a version whose
   performance was never measured recreates that mismatch.
3. **The version bump itself stales `\shmVersion`.** Regenerate macros and rebuild
   the PDFs *after* editing `Cargo.toml`, not only during promotion.
4. **A host's own `compare.py` can read a stale baseline** if its checkout is
   behind. a2 reported BLOCK against the old set while the correct local
   comparison returned ACCEPT.
5. **The runner writes loose `raw/*.json` but no `raw-profiles.tar.gz`.** Promotion
   copies only summary artifacts, so a previous set's stale tar survives and trips
   the provenance guard. Rebuild the tar from the run's own profiles; do not bypass
   the guard.
6. **arm64 B04 PAFs are ~1.07 GB each**, not the ~600 MB the runner's comment cites
   (that was x86_64). Trimming is per (benchmark, metric) group, so one B04 group
   needs ~22.5 GB against a 10 GiB guard. Set `SHMAP_BENCH_RESULTS` to a large
   volume rather than trying to free the home disk.
7. **`report.py --check --arch aarch64` fails by design.** Promotion leaves
   `RESULTS.md`/`README.md` alone for non-`DOC_ARCH`; CI checks x86_64 only.

---

## 7. Attribution

Pesho Ivanov confirmed by email (2026-12-24) that he cannot be an author: he joined
a startup in September whose IP policy he has not negotiated this paper under, and
asked to be left off. He asked that the text credit **Paul Medvedev** alongside
him, and that the repository be cited as sufficient to reproduce his
implementation. Both are done throughout the papers, `.zenodo.json` and
`CITATION.cff`; Ivanov and Medvedev are contributors (acknowledged), not creators.
