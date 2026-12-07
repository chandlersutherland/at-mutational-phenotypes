#!/usr/bin/env python
"""Reference B for the uni-1D/+ remap: TAIR10 with the Chr1 Ws introgression block replaced by
the syntenic segment of the Ws-4 assembly (GCA_036941295.1, Chr1 = CP138126.1), with the 5
uni-1D changes (Sanger-confirmed in all 3 duplex plants) written into Ws-4 UNI.

Block ends are placed in the middle of long identical TAIR10/Ws-4 stretches near the requested
ends, so the splice joins identical sequence. Writes:
  TAIR10_uniWs4.fa      reference B (contig names as TAIR10)
  TAIR10_uniWs4.chain   UCSC chain, t = TAIR10 (A), q = B; ungapped blocks from the minimap2
                        alignment of the TAIR10 block to Ws-4 (mismatches inside blocks)
  TAIR10_uniWs4.splice.tsv  splice coordinates
Input PAF: minimap2 -c --cs=long -x asm20 ws4_chr1.fa tair_block.fa (rule uni_ws_block_paf) (query = TAIR10
Chr1:19,500,001-23,000,000, target = Ws-4 Chr1).
"""
import re
import sys

import pysam

# e20 port: paths and constants come from the snakemake rule (uni_ws_build_ref, config uni_ws_build);
# the values used for the paper are the config defaults (QOFF 19,500,000; block ends 19,700,000 / 22,750,000;
# MIN_RUN 300; Ws-4 Chr1 = CP138126.1; the 5 uni-1D bases below).
sm = snakemake  # noqa: F821
TAIR, WS4, PAF = sm.input.tair, sm.input.ws4, sm.input.paf
OUT = sm.output.fa[:-len(".fa")]
P = sm.params.build
QOFF = int(P["block_query_start0"])     # 0-based TAIR10 start of the aligned query block
WS_CHR = P["ws4_chrom"]
LEFT, RIGHT = int(P["left0"]), int(P["right0"])   # requested block ends (TAIR10, 0-based)
MIN_RUN = int(P["min_run"])
# uni-1D changes, Ws-4 1-based position: (Ws-4 base, uni-1D base)
UNI1D = {int(k): tuple(v) for k, v in P["uni1d_bases"].items()}


def aligned_blocks():
    """Forward-strand ungapped blocks (t0, w0, size) in TAIR10/Ws-4 coords, and identical runs."""
    blocks, runs = [], []
    for line in open(PAF):
        f = line.rstrip("\n").split("\t")
        if f[4] != "+":
            continue
        q, t = QOFF + int(f[2]), int(f[7])
        cs = next(x for x in f[12:] if x.startswith("cs:Z:"))[5:]
        cur = None  # open ungapped block [q0, t0, size]
        for op, s in re.findall(r"([=*+\-])([A-Za-z]+)", cs):
            if op in "=*":
                n = len(s) if op == "=" else 1
                if cur is None:
                    cur = [q, t, 0]
                if op == "=":
                    runs.append((q, t, n))
                cur[2] += n
                q += n
                t += n
            else:
                if cur:
                    blocks.append(tuple(cur))
                    cur = None
                if op == "+":      # bases in query (TAIR10) only
                    q += len(s)
                else:              # bases in target (Ws-4) only
                    t += len(s)
        if cur:
            blocks.append(tuple(cur))
    # keep a chain that increases in both coordinates (drops small overlapping/out-of-order pieces)
    blocks.sort()
    mono, lt, lw = [], -1, -1
    for b in blocks:
        if b[0] >= lt and b[1] >= lw:
            mono.append(b)
            lt, lw = b[0] + b[2], b[1] + b[2]
    return mono, runs


def anchor(runs, pos, after=True):
    cand = [r for r in runs if r[2] >= MIN_RUN and ((r[0] >= pos) if after else (r[0] + r[2] <= pos))]
    r = min(cand, key=lambda r: abs(r[0] - pos))
    mid = r[2] // 2
    return r[0] + mid, r[1] + mid, r


def main():
    blocks, runs = aligned_blocks()
    tl, wl, rl = anchor(runs, LEFT, after=True)
    tr, wr, rr = anchor(runs, RIGHT, after=False)
    tair, ws4 = pysam.FastaFile(TAIR), pysam.FastaFile(WS4)
    assert tair.fetch("Chr1", tl, tl + 50).upper() == ws4.fetch(WS_CHR, wl, wl + 50).upper()
    assert tair.fetch("Chr1", tr - 50, tr).upper() == ws4.fetch(WS_CHR, wr - 50, wr).upper()

    seg = list(ws4.fetch(WS_CHR, wl, wr).upper())
    for p1, (wsb, unib) in UNI1D.items():
        i = p1 - 1 - wl
        if seg[i] != wsb:
            sys.exit(f"Ws-4 base at {p1} is {seg[i]}, expected {wsb}")
        seg[i] = unib
    seg = "".join(seg)
    chr1 = tair.fetch("Chr1")
    new_chr1 = chr1[:tl] + seg + chr1[tr:]
    shift = len(new_chr1) - len(chr1)

    with open(OUT + ".fa", "w") as fh:
        for c in tair.references:
            s = new_chr1 if c == "Chr1" else tair.fetch(c)
            fh.write(f">{c}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")

    # chain for Chr1: identity before tl, alignment blocks inside [tl, tr), identity after tr
    inside = []
    for t0, w0, n in blocks:
        a, b = max(t0, tl), min(t0 + n, tr)
        if a >= b:
            continue
        w_a = w0 + (a - t0)
        if w_a < wl or w_a + (b - a) > wr:
            continue
        inside.append((a, tl + (w_a - wl), b - a))   # (A pos, B pos, size)
    # merge the flanking identities with the first/last inside blocks
    segs = [(0, 0, tl)] + inside + [(tr, tr + shift, len(chr1) - tr)]
    segs.sort()
    merged = []
    for t0, q0, n in segs:
        if merged:
            pt, pq, pn = merged[-1]
            if t0 == pt + pn and q0 == pq + pn:
                merged[-1] = (pt, pq, pn + n)
                continue
            if t0 < pt + pn or q0 < pq + pn:
                continue
        merged.append((t0, q0, n))
    with open(OUT + ".chain", "w") as fh:
        fh.write(f"chain 1 Chr1 {len(chr1)} + 0 {len(chr1)} Chr1 {len(new_chr1)} + 0 {len(new_chr1)} 1\n")
        for i, (t0, q0, n) in enumerate(merged):
            if i + 1 < len(merged):
                nt, nq, _ = merged[i + 1]
                fh.write(f"{n}\t{nt - (t0 + n)}\t{nq - (q0 + n)}\n")
            else:
                fh.write(f"{n}\n")
        fh.write("\n")
    aligned = sum(n for _, _, n in inside)
    with open(OUT + ".splice.tsv", "w") as fh:
        fh.write("field\tvalue\n")
        for k, v in [("tair10_block_start0", tl), ("tair10_block_end0", tr), ("ws4_chrom", WS_CHR),
                     ("ws4_start0", wl), ("ws4_end0", wr), ("tair10_block_len", tr - tl),
                     ("ws4_segment_len", wr - wl), ("chr1_len_shift", shift),
                     ("block_bases_in_chain", aligned), ("uni1d_bases_written", len(UNI1D))]:
            fh.write(f"{k}\t{v}\n")
    print(open(OUT + ".splice.tsv").read())


main()
