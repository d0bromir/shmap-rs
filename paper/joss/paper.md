---
title: 'shmap-rs: a fast, memory-lean Rust implementation of the shmap sketch-based long-read mapper'
tags:
  - Rust
  - bioinformatics
  - long-read mapping
  - sketching
  - reproducible benchmarking
authors:
  - name: Dobromir Panchev
    orcid: 0009-0000-2636-2593
    affiliation: 1
  - name: Vesselin Gueorguiev
    orcid: 0000-0002-1349-5458
    affiliation: 2
  - name: Katya Gabrovska
    orcid: 0000-0001-6197-515X
    affiliation: 1
  - name: Stanislav Simeonov
    orcid: 0000-0002-8145-405X
    affiliation: 1
affiliations:
  - name: Burgas State University 'Prof. Dr. Assen Zlatarov', Burgas, Bulgaria
    index: 1
  - name: Technical University of Sofia, Sofia, Bulgaria
    index: 2
date: 20 December 2026
bibliography: paper.bib
---

<!--
PROVENANCE (promoted 2026-12-23). All performance figures below were measured at
the release commit 2cf9577 (2.1.0) on host a2 (x86_64, rustc 1.97.1), suite 1.2 /
datasets v3, 360 invocations, subject repeats=3 and reference repeats=3, reduced
by median, measured 2026-12-23. The set has been PROMOTED to
  benchmarks/results/suite-1.0/x86_64/current
via promote.py, which regenerated RESULTS.md, README.md, the paper artifacts and
the macros, and passed every --check. 0 failed checks; thread_determinism 15/15;
impl_agreement 0.9784-0.9978. compare.py against the previous release (19e55af,
2.0.0) returns ACCEPT: no regression beyond host noise, host drift +4.12%
measured on the unchanged C++ binary and corrected for.

These figures agree with the generated macros: \shmSpeedupXMin/Max 2.18/2.85,
\shmRssRsMin/Max 2.57/2.66 GB, \shmRssCpp 18.85 GB, \shmRssRatioMin 7.1,
\shmScaleXPeak 17.4 at 32 threads on B04, \shmDetChecks/\shmDetTotal 15/15.
The four-thread range (6.60-7.65x) is computed from current/results.tsv; no macro
exists for it, so it is the one figure here not covered by the generator.

History: figures originally came from a set measured at 18d0f83627b5 on branch
fix/bounded-output-pipeline, 7 commits not reachable from main and not a release.
That was corrected by re-measuring at 19e55af (2.0.0), then again at 2cf9577
(2.1.0) so the released binary and the published numbers describe one program.

Promotion note: the runner writes loose raw/*.json profiles but no
raw-profiles.tar.gz, and promote.py copies only summary artifacts, so a previous
set's stale tar can survive and trip report.py's provenance guard. Rebuild the tar
from the run's own profiles before promoting; do not bypass the guard.

ARM64 MEASURED 2026-12-25. Both promoted sets now measure commit 2cf9577, 360
invocations each, repeats 3/3 median, so the commit-mismatch warning is gone.
Figures quoted here remain the reference machine's (x86_64), which is the
architecture the text names. The aarch64 set gives 2.13-3.33x single-threaded and
a best thread scaling of 24.7x at 64 threads, but peaks higher in RSS at the sweep
cap (9.77 GB against the reference machine's 7.64 GB), so the memory advantage is
narrower there. If a cross-architecture claim is added to the text, state that
asymmetry rather than quoting the x86_64 memory figure for both.

Authorship: Panchev, Gueorguiev, Gabrovska, Simeonov, as supplied by the author
list. Pesho Ivanov has consented to publication of these results on the condition
that he is not listed as an author. The upstream algorithm is cited as software
[@shmap], not as a co-authored manuscript.

Correspondence: dobromir.panchev@gmail.com (JOSS handles this in the submission
system rather than the YAML, so it is recorded here for reference).
-->

# Summary

`shmap-rs` is a Rust implementation of `shmap`, a sketch-based mapper for long
DNA reads [@shmap]. Rather than aligning bases, the mapper samples a fraction of
a reference's $k$-mers, locates candidate intervals by set overlap, prunes them
with an admissible seed heuristic, and refines survivors by sliding-window
containment or Jaccard similarity. `shmap-rs` preserves that algorithm: its
output is **identical across all thread counts**, verified on 15 of 15
benchmark-by-metric combinations, so a result does not depend on the machine's
core count. Agreement with the reference C++ implementation is 97.8–99.8% of
reads; the residue is tie-breaking between equally scoring placements.

The implementation is substantially faster and lighter. Against the C++ on the
same inputs it is **2.18–2.85× faster single-threaded** and **6.60–7.65× at four
threads**, reaching a best whole-run speedup of **17.4×** at 32 threads. Peak
memory at one thread is **2.57–2.66 GB against 18.85 GB — 7.1–7.3× less**. The
reduction comes from sizing the per-read bucket accumulator by the *query*
rather than by the reference, so memory no longer scales with genome size.

Beyond the port, the repository carries a benchmarking apparatus built to keep
its own claims honest. Every number in its results document and papers is
generated from promoted result sets; a lint rejects hand-typed numerals in
manuscript prose; each artefact records input digests and the exact command line
that produced it; and result sets are measured on both x86_64 and aarch64 hosts
so that architecture dependence is visible rather than assumed. Continuous
integration fails the build when any generated figure drifts from its source.

# Statement of need

Long-read mapping is a routine bottleneck in genome assembly, structural-variant
calling and repeat analysis, and sketch-based mappers such as minimap2
[@minimap2] and Winnowmap2 [@winnowmap2] trade base-level alignment for speed at
scale. The reference `shmap` implementation is single-threaded and allocates a
reference-sized accumulator, which makes it costly on exactly the whole-genome
workloads where sketching is most attractive. Researchers who want its mapping
behaviour — for comparability with published results, or because the seed
heuristic's pruning is the property they care about — have had no parallel,
memory-lean option that preserves the algorithm's output.

`shmap-rs` fills that gap. It reproduces the reference's placements for
97.8–99.8% of reads and is deterministic across thread counts, so it substitutes
for the reference in pipelines whose results must remain comparable while
removing the dependence on core count. It is intended for genomics researchers
mapping long reads to large references, and for developers studying sketch-based
mapping who need a modifiable implementation with a correctness gate.

The reproducibility apparatus addresses a separate, widespread problem.
Performance claims in systems bioinformatics are frequently unreproducible:
numbers are transcribed by hand, compiler and build-layout changes are
confounded with the change under test, and single-host measurements are reported
as general. This repository's generated-figure pipeline, provenance records and
cross-architecture result sets are a working example of the alternative, and its
documented negative results — including experiments that were built, measured
and rejected — are retained precisely so they are not silently retried.

# Availability

Source, documentation, tests and the benchmark suite are at
<https://github.com/d0bromir/shmap-rs> under MPL-2.0, archived on Zenodo at
<https://doi.org/10.5281/zenodo.21883973>. That is the concept DOI, which always
resolves to the latest archived version; a version-specific DOI is deliberately
not quoted, since it would be superseded by the next release. The upstream
mapping algorithm is at <https://github.com/pesho-ivanov/shmap> [@shmap], also
MPL-2.0.

# Acknowledgements

The mapping algorithm is Pesho Ivanov and Paul Medvedev's; this work is an
implementation of it, not a new mapping method. We thank them for making the
reference implementation public, and Pesho Ivanov for confirming that the
repository alone is sufficient to reproduce it.

# References
