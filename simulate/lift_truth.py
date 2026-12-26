#!/usr/bin/env python3
"""Lift simulated-read truth from a source assembly onto a different reference.

  lift_truth.py reads.fa hap_to_ref.paf ref.fa.fai -o lifted.fa --report lift.tsv

Why this exists
---------------
`simulate_reads.py` simulates from a reference and records truth on that same
reference, so a dataset built from CHM13 carries no cross-individual divergence:
no structural variation, no heterozygosity, no sequence absent from the
reference. Every accuracy claim resting on it is therefore optimistic in a way
that cannot be measured from inside it.

Simulating from the HG002 Q100 haplotypes and mapping against CHM13 removes that
circularity. This script projects each read's origin onto CHM13 through an
assembly-to-assembly alignment, and says plainly which reads have no counterpart.

Method
------
The projection rules follow `bench/truth_lift.py` from the CERTA project
(Panchev et al.), which established them for HG002 -> GRCh38 with GIAB dipcall
alignments. Reused here with thanks; the implementation is independent because
that one is pair-oriented, GRCh38-specific and carries GIAB strata:

  * both ends of the read must fall in ONE alignment record;
  * a query stretch covered by two records is ambiguous, so the read is not
    labelled from it;
  * the projected span must be within SPAN_SLACK bases of the read's own span;
  * an end inside an insertion (source bases absent from the target) moves to
    the nearest aligned base inward, at most SNAP bases.

A read failing any of these has **no linear truth**: a structural variant,
sequence missing from the target, or a break in the alignment. That class is a
result in its own right -- it measures how much of the source individual has no
1:1 counterpart in the target reference -- and is reported, not silently dropped.

Limitation, stated rather than hidden
-------------------------------------
The liftover is itself an alignment, so truth is not independent of alignment.
It is assembly-to-assembly rather than read-to-reference, which is far more
reliable and is the standard GIAB approach, but it is not alignment-free truth.
Reads whose origin is ambiguous in the assembly alignment are unlabelled, not
guessed.

Output
------
`-o` receives the reads whose truth lifted, with headers rewritten in the same
paftools format `simulate_reads.py` emits, so `profiling/validate_paf.py --truth`
and `benchmarks/scripts/concordance.py` read them unchanged:

    >S<n>_1!<chr>!<start>!<end>!<strand>

`--unlabelled` receives the rest, headers untouched, for separate accounting.
`--report` receives one row per read with both coordinate systems and the class.
"""

from __future__ import annotations

import argparse
import bisect
import re
import sys
from collections import Counter

SNAP = 10        # an end inside an insertion moves at most this far inward
SPAN_SLACK = 50  # projected span against the read's own span

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
TRUTH = re.compile(r"^(?P<name>[^!]+)!(?P<chr>[^!]+)!(?P<s>\d+)!(?P<e>\d+)!(?P<strand>[+-])$")

CLS_TRUTH = "truth"
CLS_NOLIN = "no_linear_truth"
CLS_NOALIGN = "no_alignment"


def read_fai(path):
    """contig -> length, in file order (the index the mappers use)."""
    order, lengths = [], {}
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) >= 2:
                order.append(f[0])
                lengths[f[0]] = int(f[1])
    return order, lengths


def load_blocks(paf_path, min_mapq=0):
    """Per source contig: aligned blocks and the records they came from.

    A block is (q0, q1, t0, t1, rev, rec_id): query half-open on the FORWARD
    strand of the source contig, target half-open, and whether the alignment is
    reverse-complemented. Blocks are sorted by q0 for bisect.
    """
    per_contig = {}
    n_rec = 0
    with open(paf_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            qname, qlen, qs, qe, strand, tname, tlen, ts, te = (
                f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]),
                int(f[7]), int(f[8]))
            mapq = int(f[11])
            if mapq < min_mapq:
                continue
            cg = None
            for tag in f[12:]:
                if tag.startswith("cg:Z:"):
                    cg = tag[5:]
                    break
            if cg is None:
                continue  # no CIGAR: cannot project base-precisely
            rev = strand == "-"
            # minimap2 reports query coordinates on the forward strand; the
            # CIGAR walks the query in alignment orientation.
            qp = qs if not rev else qe
            tp = ts
            blocks = []
            for n, op in CIGAR.findall(cg):
                n = int(n)
                if op in "M=X":
                    if rev:
                        blocks.append((qp - n, qp, tp, tp + n, True, n_rec))
                        qp -= n
                    else:
                        blocks.append((qp, qp + n, tp, tp + n, False, n_rec))
                        qp += n
                    tp += n
                elif op in "IS":
                    qp += -n if rev else n
                elif op in "DN":
                    tp += n
                # H/P consume neither
            if not blocks:
                continue
            d = per_contig.setdefault(qname, {"blocks": [], "qlen": qlen})
            d["blocks"].extend(blocks)
            d["targets"] = d.get("targets", {})
            d["targets"][n_rec] = (tname, ts, te, rev)
            n_rec += 1
    for d in per_contig.values():
        d["blocks"].sort(key=lambda b: b[0])
        d["starts"] = [b[0] for b in d["blocks"]]
    return per_contig


def project(pos, d, side):
    """Map a forward-strand source position to the target.

    `side` is 'l' or 'r': which way to snap when the position falls in an
    insertion. Returns (target_pos, record_id) or None.
    """
    blocks, starts = d["blocks"], d["starts"]
    i = bisect.bisect_right(starts, pos) - 1
    if i >= 0:
        q0, q1, t0, t1, rev, rec = blocks[i]
        if q0 <= pos < q1:
            off = pos - q0
            return (t1 - 1 - off if rev else t0 + off), rec
        # inside an insertion after block i: snap to its edge
        if pos == q1 and pos - q1 <= SNAP:
            return (t1 - 1 if rev else t1 - 1), rec
    # inside an insertion before block i+1, or beyond the last block
    j = i + 1
    if j < len(blocks):
        q0, q1, t0, t1, rev, rec = blocks[j]
        if q0 - pos <= SNAP:
            return (t1 - 1 if rev else t0), rec
    if i >= 0:
        q0, q1, t0, t1, rev, rec = blocks[i]
        if pos - q1 <= SNAP:
            return (t0 if rev else t1 - 1), rec
    return None


def lift_one(chrom, s, e, per_contig, ref_lengths):
    """Returns (contig, start, end, strand, cls)."""
    d = per_contig.get(chrom)
    if d is None:
        return None, None, None, None, CLS_NOALIGN
    L = project(s, d, "l")
    R = project(e - 1, d, "r")
    if L is None or R is None:
        return None, None, None, None, CLS_NOLIN
    (lp, lrec), (rp, rrec) = L, R
    if lrec != rrec:
        return None, None, None, None, CLS_NOLIN  # ends in different records
    tname, ts, te, rev = d["targets"][lrec]
    a, b = (lp, rp) if lp <= rp else (rp, lp)
    if abs((b - a + 1) - (e - s)) > SPAN_SLACK:
        return None, None, None, None, CLS_NOLIN
    if tname not in ref_lengths:
        return None, None, None, None, CLS_NOLIN
    a = max(0, min(a, ref_lengths[tname] - 1))
    b = max(0, min(b, ref_lengths[tname] - 1))
    # The read's own strand is relative to the source contig; a reverse
    # alignment flips it.
    return tname, a, b + 1, rev, CLS_TRUTH


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("reads", help="FASTA with paftools truth headers")
    ap.add_argument("paf", help="source-assembly -> target-reference PAF, with cg tags")
    ap.add_argument("fai", help="target reference .fai")
    ap.add_argument("-o", "--out", required=True, help="reads whose truth lifted")
    ap.add_argument("--unlabelled", help="reads with no linear truth (headers untouched)")
    ap.add_argument("--report", help="per-read TSV of both coordinate systems and class")
    ap.add_argument("--min-mapq", type=int, default=0)
    a = ap.parse_args()

    order, lengths = read_fai(a.fai)
    sys.stderr.write(f"[lift] target: {len(order)} contigs from {a.fai}\n")
    per_contig = load_blocks(a.paf, a.min_mapq)
    nb = sum(len(d["blocks"]) for d in per_contig.values())
    sys.stderr.write(f"[lift] {nb} aligned blocks over {len(per_contig)} source contigs\n")

    counts = Counter()
    rep = open(a.report, "w") if a.report else None
    if rep:
        rep.write("read\tsrc_contig\tsrc_start\tsrc_end\tsrc_strand\t"
                  "tgt_contig\ttgt_start\ttgt_end\ttgt_strand\tclass\n")
    out = open(a.out, "w")
    unl = open(a.unlabelled, "w") if a.unlabelled else None

    def emit(fh, header, seq):
        fh.write(header + "\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i + 60] + "\n")

    header, seq = None, []
    n = 0

    def flush():
        nonlocal header, seq, n
        if header is None:
            return
        s = "".join(seq)
        m = TRUTH.match(header[1:])
        if not m:
            counts["bad_header"] += 1
            if unl:
                emit(unl, header, s)
            header, seq = None, []
            return
        n += 1
        chrom, ss, ee = m["chr"], int(m["s"]), int(m["e"])
        tc, ts, te, rev, cls = lift_one(chrom, ss, ee, per_contig, lengths)
        counts[cls] += 1
        if rep:
            rep.write(f"{m['name']}\t{chrom}\t{ss}\t{ee}\t{m['strand']}\t"
                      f"{tc or '.'}\t{ts if ts is not None else '.'}\t"
                      f"{te if te is not None else '.'}\t"
                      f"{'-' if rev else '+'}\t{cls}\n")
        if cls == CLS_TRUTH:
            strand = m["strand"]
            if rev:
                strand = "-" if strand == "+" else "+"
            emit(out, f">{m['name']}!{tc}!{ts}!{te}!{strand}", s)
        elif unl:
            emit(unl, header, s)
        header, seq = None, []

    with open(a.reads) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                header = line
            else:
                seq.append(line)
    flush()
    out.close()
    if unl:
        unl.close()
    if rep:
        rep.close()

    sys.stderr.write(f"[lift] {n} reads\n")
    for k in (CLS_TRUTH, CLS_NOLIN, CLS_NOALIGN, "bad_header"):
        if counts[k]:
            sys.stderr.write(f"[lift]   {k}: {counts[k]} ({100.0*counts[k]/max(n,1):.2f}%)\n")


if __name__ == "__main__":
    main()
