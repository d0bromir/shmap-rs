# shmap-rs

A Rust port of [`shmap`](https://github.com/pesho-ivanov/shmap) — a sketch-based long-read mapper
that locates a read by k-mer set overlap rather than by alignment. The mapping algorithm is
Ivanov and Medvedev's; this port adds threading, a read-sized accumulator and compact indexes.

**Version 2.1.5** ([release](https://github.com/d0bromir/shmap-rs/releases/tag/2.1.5),
[archive](https://doi.org/10.5281/zenodo.21883973)). One supported mode: the original mapper.
The experimental adaptive placement path was retired after failing accuracy qualification.

<!-- BEGIN GENERATED: readme-pitch -->
Against the C++ original on real whole-genome data: **2.2–2.9x faster single-threaded, up to 17.4x
with threads**, with identical mapping counts. Memory is ~7.1x lower single-threaded (2.66 GB against 18.85 GB) — but it grows with thread count, reaching 7.64 GB at the highest, so size for the run you intend.
<!-- END GENERATED: readme-pitch -->

## Where to find things

| you want | go to |
|---|---|
| to run it | [Install](#install), [Usage](#usage) |
| the numbers | [RESULTS.md](RESULTS.md) §1 — every figure generated and CI-checked |
| what was tried and concluded, including rejections | [docs/FINDINGS.md](docs/FINDINGS.md) |
| whether further optimization is possible | [docs/OPTIMIZATION_ANALYSIS.md](docs/OPTIMIZATION_ANALYSIS.md) |
| why it is faster than the C++ | [PORT_CHANGES.md](PORT_CHANGES.md) |
| the algorithm | [docs/algorithm/](docs/algorithm/) |
| the papers | [paper/](paper/README.md), [review notes](paper/shmap-rs-REVIEW_NOTES.md) |
| to contribute | [CONTRIBUTING.md](CONTRIBUTING.md), [docs/VERSIONING.md](docs/VERSIONING.md) |
| to reproduce a benchmark | [benchmarks/](benchmarks/README.md) |
| everything else | [docs/README.md](docs/README.md) |

## Results at a glance

Real HG002 reads against whole T2T-CHM13 (3.117 Gbp), 64-core host. The C++ is single-threaded by
design, so `-@1` is the like-for-like column.

<!-- BEGIN GENERATED: readme-summary -->
| dataset | shmap-rs `-@1` | shmap-rs `-@4` | C++ `shmap` | speedup | memory |
|---|---:|---:|---:|---:|---:|
| HiFi, 23.2 kb, 149 438 reads | **39.7 s** | **14.7 s** | 104.5 s | **2.63x** / 7.14x | 2.61 GB vs 18.85 GB |
| ONT, 23.8 kb, 92 220 reads | **19.9 s** | **8.4 s** | 55.4 s | **2.78x** / 6.60x | 2.57 GB vs 18.85 GB |

Across all 5 benchmarks and three metrics: **2.18–2.85x** single-threaded, **6.60–7.65x** at `-@4`. Every figure here is generated from the current result set and checked in CI — see [RESULTS.md](RESULTS.md).

- **Scales to many threads** — up to **17.43x** whole-run at `-@ 32`; the C++ cannot use more than one core. Output is byte-identical at every thread count.
<!-- END GENERATED: readme-summary -->

Two properties worth separating from the speedups:

- **Memory is flat in coverage** — 2.13 GB at 1x, 2.16 GB at 100x. The accumulator is sized by the
  read, not the reference, so depth does not inflate it. The C++ sits at 18.85 GB regardless.
- **Output is invariant to thread count**, verified on 15 of 15 benchmark-by-metric combinations.
  Against the C++, 97.8–99.8% of reads agree; the residue is adjacent-bucket ties, which a stable
  sort resolves deterministically here and `std::sort` resolves arbitrarily there.

## Accuracy: what is measured, and what is not

Against 125 000 simulated reads with known origins (B02), scoring by the mapeval overlap rule
(`intersection / union > 0.1`) — the rule comparable to published numbers:

| | correct | wall |
|---|---:|---:|
| shmap-rs `-r 0.01` (default) | 99.187% | **7.6 s** |
| shmap-rs `-r 0.10` | **99.626%** | 68.6 s |
| Winnowmap2 | 99.647% | 1 008 s |

**Repeat accuracy is a sampling choice.** 81% of the default setting's errors fall in
satellite/rDNA — 10.4% error there against 0.16% elsewhere. Three attempts to fix that by changing
the *scoring* all made it monotonically worse, because at `-r 0.01` most reads retain none of the
rare variants that distinguish one repeat copy from another. There is no signal to score.

**This replicates on published mappers.** Sweeping minimizer window on minimap2 and Winnowmap2,
accuracy is flat above ~4% density and falls below it: minimap2 loses 0.232 pp and Winnowmap2
0.118 pp from `w=50` to `w=200`. Confident errors appear only in the sparse regime. See
[the sweep](benchmarks/results/density-sweep-2026-12-27/PROVENANCE.md).

**Truth from a different individual changes the competitive picture.** Simulating from HG002 and
lifting truth to CHM13 leaves 13.54% of reads with no 1:1 counterpart — unplaceable by any mapper.
Over the rest, shmap scores 99.149% and Winnowmap2 99.262%: the gap narrows from 0.46 pp to
0.113 pp, so part of Winnowmap2's apparent advantage was an artefact of simulating against the
reference being mapped. See [the result](benchmarks/results/cross-individual-2026-12-26/PROVENANCE.md).

**What is not claimed.** minimap2 is faster than shmap-rs on that workload (114 s vs 402 s) and
makes no confident misplacements, so no speed or accuracy claim against it is supported. The
distinctive property measured here is **memory**: 2.62 GB against 8.15 and 8.86 GB. And `-r 0.10`
is not a free upgrade — it costs 6.6x wall and 7x peak memory, giving up the advantage above.
Real-read accuracy is unmeasured; concordance is agreement with another mapper's estimate.

## Install

```sh
cargo build --release      # target/release/shmap
```

Requires a recent stable Rust (edition 2024). No system dependencies.

## Usage

```sh
shmap -s reference.fa -p reads.fa -k 25 -r 0.01 -t 0.4 -m Containment -@ 8 > out.paf
```

[PAF](https://github.com/lh3/miniasm/blob/master/PAF.md) on stdout, with `k:i:`, `J:f:`, `sh:f:`
and similar tags carrying scores and diagnostics.

| flag | meaning |
|---|---|
| `-s`, `-p` | reference and reads, FASTA (gzip/bzip2/xz/zstd accepted) |
| `-k` | k-mer length (paper runs use 25) |
| `-r` | FracMinHash ratio — fraction of k-mers sketched (0.01) |
| `-t` | homology threshold in [0,1] (0.4) |
| `-m` | `Containment`, `Jaccard`, `bucket_SH`, `bucket_LCS` |
| `-@` | mapping threads (default 1) |
| `-x` | write a JSON profiling report (`--profile-log`) |
| `--compact-index`, `--index-cache PATH` | compact storage; checksummed persistent index |
| `--verify-index-reference` | verify cached reference content, not just size/mtime |
| `--read-batch-size N`, `--reader-threads N` | batched dispatch; extra FASTA parsers |

`--adaptive` and `--adaptive-dense` still parse but **fail explicitly**: that path is retired.

**Choosing `-m`.** `Containment` (`intersection / m`) is the default and right almost always.
`Jaccard` is stricter, ~24% slower, and **collapses on high-error reads** — 6.5% mapped on ONT
against Containment's 42.9% — because its denominator grows as errors shrink the intersection.
`bucket_SH` skips refinement: ~16% faster, but loses the scoring that separates confident
placements from ambiguous ones.

## How it works

1. **Sketch** reference and reads with FracMinHash, keeping hashes below `r · u64::MAX`.
2. **Seed** — look up each read k-mer in the index, rarest first.
3. **Accumulate** hits into overlapping buckets two half-read-lengths wide, in a dense array sized
   by the read's own half-length.
4. **Prune** by a seed-heuristic upper bound.
5. **Refine** survivors with a sliding window maximising set overlap; report the best.

Set overlap, not alignment: no dynamic programming, no edit distance. Reported coordinates are
window boundaries. Full treatment in [docs/algorithm/](docs/algorithm/).

## Correctness

`cargo test` runs **84 tests** plus three ignored manual benchmarks. Run it in **both** profiles —
debug activates the `debug_assert`s guarding the parallel index build and reader.

Beyond tests, changes are gated on byte-identical PAF against the previous build across thread
counts, and on `profiling/validate_paf.py`, which checks structural, score and ground-truth
invariants. That tool reports **two** truth criteria side by side: *endpoint* (within one read
length — this repo's original rule, 99.21%) and *mapeval overlap* (99.187%). **Quote mapeval**
against published numbers; the endpoint figure is a gate, not a comparable accuracy. See
[RESULTS.md §7](RESULTS.md#7-correctness).

The ground-truth check earns its keep: it found a bug that byte-identical diffing structurally
could not, because both implementations shared it.

## Status

- **Supported:** the original mapper, compact/persistent indexes, batched dispatch, parallel FASTA
  parsing.
- **Retired:** fixed-window adaptive placement. Evidence kept in
  [benchmarks/results/](benchmarks/results/README.md); reasoning in
  [docs/ROADMAP.md](docs/ROADMAP.md).
- **Rejected after measurement:** discriminative sketching — worked on an isolated synthetic array,
  captured ~50% of a real genome. Recorded in [docs/FINDINGS.md](docs/FINDINGS.md).
- **Open:** selective-density figures are from an older binary and one simulated dataset;
  real-read accuracy is unmeasured. [docs/FINDINGS.md](docs/FINDINGS.md) lists what would settle
  each.

## Repository map

```
README.md          this file
RESULTS.md         every benchmark number (generated tables + prose)
PORT_CHANGES.md    what changed vs the C++, and why it is faster
CONTRIBUTING.md    how a PR is checked
SECURITY.md        benchmark-host security model
src/               the mapper (lib + shmap binary)
tests/             golden-PAF, integration and parity tests
docs/              algorithm book, findings, roadmap, Q&A log, versioning  -> docs/README.md
benchmarks/        suite definition, runner, merge gate, result sets       -> benchmarks/README.md
profiling/         how to profile, standalone probes, PAF validators       -> profiling/README.md
simulate/          read simulators, error sweeps, truth liftover, scorers  -> simulate/README.md
paper/             generated tables/figures, manuscripts, review notes     -> paper/README.md
```

Charts: [x86_64](benchmarks/results/suite-1.0/x86_64/current/chart-index.html),
[aarch64](benchmarks/results/suite-1.0/aarch64/current/chart-index.html),
[side by side](paper/generated/cross-arch/charts.html).

## Relationship to upstream

A faithful port with a documented policy of fixing real bugs rather than reproducing them; each
divergence is commented at the site with what upstream does and why this differs. Output is
**invariant to thread count** here, and agrees with the C++ on 97.8–99.8% of reads — not
bit-identical, because tied buckets resolve deterministically under a stable sort and arbitrarily
under `std::sort`.
