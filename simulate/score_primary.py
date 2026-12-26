#!/usr/bin/env python3
"""Score a mapper's PAF against paftools-format truth, one primary record per read.

  score_primary.py map.paf [map.paf ...]

Both minimap2 and Winnowmap2 emit secondary alignments (tp:A:S). Scoring every
record dilutes accuracy with alternate placements that are deliberately elsewhere:
on B02, minimap2 emits 163,496 records for 125,000 reads and scoring all of them
reports 77.47%, which is not an accuracy figure anyone should quote. RESULTS.md
warns about exactly this for Winnowmap2.

So: take the FIRST record per read, which is the primary the mappers emit first,
and score it under the mapeval overlap criterion (intersection / union > 0.1),
identical to concordance.py and validate_paf.py's second column.

Prints one row per file: reads, correct, accuracy, and wrong-at-mapq-60.
"""
import re
import sys

TRUTH = re.compile(r"^S\d+_\d+!([^!]+)!(\d+)!(\d+)!([+-])")
MIN_OVERLAP = 0.1

print("file\treads\tcorrect\taccuracy_pct\twrong\twrong_q60\trecords")
for path in sys.argv[1:]:
    seen = set()
    tot = ok = wrong = wq60 = nrec = 0
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            nrec += 1
            if f[0] in seen:
                continue
            seen.add(f[0])
            m = TRUTH.match(f[0])
            if not m:
                continue
            tot += 1
            gc, gs, ge = m.group(1), int(m.group(2)), int(m.group(3))
            mq = int(f[11])
            good = False
            if f[5] == gc:
                ts, te = int(f[7]), int(f[8])
                inter = min(te, ge) - max(ts, gs)
                union = max(te, ge) - min(ts, gs)
                good = inter > 0 and union > 0 and inter / union > MIN_OVERLAP
            if good:
                ok += 1
            else:
                wrong += 1
                if mq >= 60:
                    wq60 += 1
    name = path.rsplit("/", 1)[-1].replace(".paf", "")
    print(f"{name}\t{tot}\t{ok}\t{100.0*ok/tot if tot else 0:.3f}\t{wrong}\t{wq60}\t{nrec}")
