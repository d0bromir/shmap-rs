#!/usr/bin/env python3
"""Score a PAF against lifted cross-individual truth.

  score_lifted.py map.paf mat=lift_mat.tsv pat=lift_pat.tsv [--label NAME]

Why not validate_paf.py
-----------------------
That tool reads truth from headers matching `S\\d+_\\d+!...`. Reads simulated from
two haplotypes need distinguishable names, so they carry a `mat_`/`pat_` prefix
and do not match. This parses the prefix, and reports per haplotype as well as
overall -- which is the point of a diploid cross-individual test.

Truth comes from the lift reports rather than the headers, so a read is scored
against the CHM13 interval the projection produced, and reads the projection
could not label are excluded explicitly rather than counted as failures.

Criterion
---------
`intersection / (span of both intervals' extremes) > 0.1`, identical to
`benchmarks/scripts/concordance.py` and `profiling/validate_paf.py`, so the three
never disagree about what "same place" means.

Reported per mapper and per haplotype:
  labelled        reads with a lifted truth
  mapped          of those, how many the mapper placed at all
  correct         placed within the overlap criterion
  correct_q60     placed correctly AND claiming mapq 60
  wrong_q60       placed wrongly while claiming mapq 60 -- a confident falsehood,
                  which no downstream filter can recover from
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import defaultdict

MIN_OVERLAP = 0.1
HDR = re.compile(r"^(?:(mat|pat)_)?S\d+_\d+!(?P<chr>[^!]+)!(?P<s>\d+)!(?P<e>\d+)!(?P<st>[+-])$")


def load_truth(specs):
    """read name -> (haplotype, contig, start, end) for labelled reads only.

    `specs` are `hap=path` pairs. The haplotype comes from the SPEC, not from the
    contig name: the two source FASTAs each carry some contigs named for the
    other haplotype (the Q100 pair was assembled with Y appended to one file and
    X to the other), so inferring it from the name both mislabels reads and
    collides keys between the two files.
    """
    truth = {}
    for spec in specs:
        hap, _, p = spec.partition("=")
        if not p:
            raise SystemExit(f"report must be given as hap=path, got {spec!r}")
        with open(p) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            ix = {k: i for i, k in enumerate(head)}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[ix["class"]] != "truth":
                    continue
                name = f[ix["read"]]
                truth[f"{hap}_{name}"] = (hap, f[ix["tgt_contig"]],
                                          int(f[ix["tgt_start"]]), int(f[ix["tgt_end"]]))
    return truth


def overlaps(a0, a1, b0, b1):
    inter = min(a1, b1) - max(a0, b0)
    span = max(a1, b1) - min(a0, b0)
    return span > 0 and inter / span > MIN_OVERLAP


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paf")
    ap.add_argument("reports", nargs="+")
    ap.add_argument("--label", default="")
    a = ap.parse_args()

    truth = load_truth(a.reports)
    sys.stderr.write(f"[score] {len(truth)} labelled reads\n")

    st = defaultdict(lambda: defaultdict(int))
    seen = set()
    with open(a.paf) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            name = f[0].split("!")[0]
            # shmap emits the whole header token as the query name, because the
            # paftools truth header contains no whitespace. Strip the truth
            # fields back off to get the read's identifier.
            if name not in truth:
                continue
            # one primary record per read: the first, as the mappers emit it
            if name in seen:
                continue
            seen.add(name)
            hap, tc, ts, te = truth[name]
            rc, r0, r1, mq = f[5], int(f[7]), int(f[8]), int(f[11])
            for key in (hap, "all"):
                s = st[key]
                s["labelled"] += 1
                s["mapped"] += 1
                ok = (rc == tc) and overlaps(r0, r1, ts, te)
                if ok:
                    s["correct"] += 1
                    if mq >= 60:
                        s["correct_q60"] += 1
                else:
                    s["wrong"] += 1
                    if mq >= 60:
                        s["wrong_q60"] += 1
                if mq >= 60:
                    s["q60"] += 1

    # reads with truth the mapper never placed
    for name, (hap, _, _, _) in truth.items():
        if name not in seen:
            for key in (hap, "all"):
                st[key]["labelled"] += 1
                st[key]["unmapped"] += 1

    label = a.label or a.paf
    print(f"mapper\tgroup\tlabelled\tmapped\tunmapped\tcorrect\tcorrect_pct\t"
          f"correct_of_mapped_pct\tq60\tcorrect_q60\twrong_q60")
    for key in ("all", "mat", "pat"):
        s = st.get(key)
        if not s:
            continue
        lab = s["labelled"]
        mp = s["mapped"]
        print(f"{label}\t{key}\t{lab}\t{mp}\t{s['unmapped']}\t{s['correct']}\t"
              f"{100.0*s['correct']/lab:.3f}\t"
              f"{100.0*s['correct']/mp if mp else 0:.3f}\t"
              f"{s['q60']}\t{s['correct_q60']}\t{s['wrong_q60']}")


if __name__ == "__main__":
    main()
