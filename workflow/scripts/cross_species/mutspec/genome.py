"""Reference-genome access and genome-derived denominators.

Three things only:
  * Genome: pyfaidx wrapper that resolves chromosome-name aliases ('Chr1' / '1' / 'chr1',
    'NC_001133' / 'NC_001133.9'), so study coordinates map onto whichever FASTA is used.
  * trinuc_counts(): 32 pyrimidine-centred trinucleotide counts, genome-wide or inside a
    per-base callable mask -> SBS96 opportunity.
  * id83_context_counts(): homopolymer-run and tandem-tract counts per ID83 channel, used
    only for the optional composition-adjusted indel comparison (see HANDOFF.md).

Everything streams in CHUNK-sized windows so no array is ever chromosome-sized.
"""
import re

import numpy as np
from pyfaidx import Fasta

from .channels import canonical_trinuc

CHUNK = 10_000_000
OVERLAP = 1_000

_CODE = np.full(256, -1, dtype=np.int8)
for _i, _b in enumerate(b"ACGT"):
    _CODE[_b] = _i
_BASES = np.array(list("ACGT"))


def _aliases(name):
    out = {name}
    base = name.split()[0]
    out.add(base)
    out.add(re.sub(r"\.\d+$", "", base))          # NC_001133.9 -> NC_001133
    stripped = re.sub(r"^(chr|Chr|CHR)", "", base)
    out.add(stripped)
    out.add("chr" + stripped)
    out.add("Chr" + stripped)
    if stripped in ("M", "MT", "Mt", "mitochondrion"):
        out.update({"MT", "M", "Mt", "chrM"})
    return out


class Genome:
    def __init__(self, fasta_path, include=None, min_length=0, exclude=(), extra_alias=None):
        """include: explicit list of sequence names (aliases OK) used for genome-wide
        denominators; otherwise every sequence >= min_length not in `exclude`.
        extra_alias: study-specific names, e.g. {"23": "X"} for Zou 2021's chrX."""
        self.fa = Fasta(str(fasta_path), sequence_always_upper=True, as_raw=True)
        self.alias = {}
        for name in self.fa.keys():
            for a in _aliases(name):
                self.alias.setdefault(a, name)
        for a, target in (extra_alias or {}).items():
            native = self.alias.get(target)
            if native is None:
                raise ValueError(f"alias {a} -> {target}: {target} not in {fasta_path}")
            self.alias[a] = native
        if include:
            self.chroms = [self.resolve(c) for c in include]
            missing = [c for c, r in zip(include, self.chroms) if r is None]
            if missing:
                raise ValueError(f"{fasta_path}: include list names not found: {missing}")
        else:
            excl = {self.resolve(c) for c in exclude}
            self.chroms = [n for n in self.fa.keys()
                           if len(self.fa[n]) >= min_length and n not in excl]

    def resolve(self, chrom):
        return self.alias.get(str(chrom))

    def length(self, chrom):
        return len(self.fa[chrom])

    def seq(self, chrom, start0, end0):
        """0-based half-open slice; clipped to the sequence; native name required."""
        n = len(self.fa[chrom])
        return self.fa[chrom][max(0, start0):min(n, end0)]

    def windows(self, chrom, overlap=OVERLAP):
        """Yield (codes, core_start, core_end) where codes covers [ws, we) and the window's
        own (non-overlap) territory is codes[core_start:core_end]. Windows extend `overlap`
        bases each side so context/run detection never sees an artificial boundary."""
        n = len(self.fa[chrom])
        for s in range(0, n, CHUNK):
            e = min(s + CHUNK, n)
            ws, we = max(0, s - overlap), min(n, e + overlap)
            raw = self.fa[chrom][ws:we].encode("ascii")
            codes = _CODE[np.frombuffer(raw, dtype=np.uint8)]
            yield codes, s - ws, e - ws, ws


# --- SBS96 opportunity --------------------------------------------------------------
def trinuc_counts(genome, chroms=None, weights=None):
    """Counts of the 32 pyrimidine-centred trinucleotides. weights: optional dict native
    chrom -> per-base array (bool callable mask, or duplex depth); each centre base then
    contributes its weight, so with NanoSeq depth the result is duplex-base opportunity.
    Returns (dict tri -> count, total) where total = summed weight over counted ACGT
    centre positions (callable bp, or duplex bases)."""
    chroms = chroms or genome.chroms
    counts = np.zeros(64, dtype=np.float64)
    for chrom in chroms:
        if weights is not None and chrom not in weights:
            continue
        for codes, cs, ce, ws in genome.windows(chrom, overlap=1):
            mid = np.arange(max(cs, 1), min(ce, len(codes) - 1))
            if len(mid) == 0:
                continue
            l, m, r = codes[mid - 1], codes[mid], codes[mid + 1]
            ok = (l >= 0) & (m >= 0) & (r >= 0)
            w = None
            if weights is not None:
                w = weights[chrom][ws + mid].astype(np.float64)
                ok &= w > 0
                w = w[ok]
            idx = (l[ok].astype(np.int64) * 16 + m[ok] * 4 + r[ok])
            counts += np.bincount(idx, weights=w, minlength=64)
    out = {}
    for code in range(64):
        tri = "".join(_BASES[[code // 16, (code // 4) % 4, code % 4]])
        key = canonical_trinuc(tri)
        out[key] = out.get(key, 0) + int(round(counts[code]))
    return out, int(round(counts.sum()))


def sbs96_opportunity(tri_counts):
    """Each trinucleotide site is at risk for all three alt bases."""
    out = {}
    for tri, n in tri_counts.items():
        for alt in "ACGT":
            if alt != tri[1]:
                out[f"{tri[0]}[{tri[1]}>{alt}]{tri[2]}"] = n
    return out


def duplex_depth_from_bed(bed_path, genome, snv_col=4, indel_col=5):
    """Per-base duplex depth from DupCaller's {sample}_coverage.bed.gz (one row per base:
    chrom, start, end, SNV-effective depth, indel-effective depth; columns are 1-based
    here). This is the denominator the e20 pipeline itself uses for burden (summed
    column 4 for SNVs, column 5 for indels). Only chromosomes in genome.chroms are kept.
    Returns (snv_depth, indel_depth): dicts native chrom -> uint16 array."""
    import pandas as pd
    snv, indel = {}, {}
    for piece in pd.read_csv(bed_path, sep="\t", header=None, comment="#",
                             usecols=[0, 1, 2, snv_col - 1, indel_col - 1],
                             names=["chrom", "start", "end", "d_snv", "d_indel"],
                             dtype={"chrom": str, "start": np.int64, "end": np.int64,
                                    "d_snv": np.int64, "d_indel": np.int64},
                             chunksize=2_000_000):
        for chrom, sub in piece.groupby("chrom", sort=False):
            native = genome.resolve(chrom)
            if native is None or native not in genome.chroms:
                continue
            if native not in snv:
                n = genome.length(native)
                snv[native] = np.zeros(n, dtype=np.uint16)
                indel[native] = np.zeros(n, dtype=np.uint16)
            s, e = sub["start"].to_numpy(), sub["end"].to_numpy()
            ds = np.minimum(sub["d_snv"].to_numpy(), 65535).astype(np.uint16)
            di = np.minimum(sub["d_indel"].to_numpy(), 65535).astype(np.uint16)
            if np.all(e - s == 1):
                snv[native][s] = ds
                indel[native][s] = di
            else:
                for a, b, x, y in zip(s, e, ds, di):
                    snv[native][a:b] = x
                    indel[native][a:b] = y
    return snv, indel


# --- ID83 context densities (composition adjustment only) ---------------------------
def _runs(match):
    """Start indices and lengths of runs of True in a bool array."""
    padded = np.concatenate(([False], match, [False]))
    d = np.diff(padded.astype(np.int8))
    starts = np.nonzero(d == 1)[0]
    ends = np.nonzero(d == -1)[0]
    return starts, ends - starts


def id83_context_counts(genome, chroms=None, max_period=5):
    """Number of genomic 'targets' for each ID83 channel whose opportunity is a repeat
    structure. Returns (dict channel -> count, total ACGT bp). Channels absent from the
    dict (1bp ins at 0/1 copies, >1bp ins at 0/1 copies, >1bp del at 0 copies, all MH)
    have no defined repeat target and are left unadjusted downstream.

    * 1bp del <X>:r  : maximal runs of base X (or its complement) of length r+1 (r=5: 6+)
    * 1bp ins <X>:r  : maximal runs of length r, r>=1 (r=5: 5+)
    * L:Del:R:r      : tandem tracts of period L (L=5 stands for 5+, counted at period 5)
                       with c = r+1 copies (r=5: 6+), c>=2; units that are themselves
                       lower-period repeats are excluded
    * L:Ins:R:r      : the same tracts with c = r copies (r=5: 5+), r>=2
    Approximation, documented in HANDOFF.md: ID83 measures repeats of the full indel
    sequence, these counts measure minimal-period tracts."""
    chroms = chroms or genome.chroms
    out = {}
    total_bp = 0

    def add(key, n):
        if n:
            out[key] = out.get(key, 0) + int(n)

    for chrom in chroms:
        for codes, cs, ce, _ in genome.windows(chrom):
            core = codes[cs:ce]
            total_bp += int((core >= 0).sum())
            # homopolymers: run-length encode the whole window, keep runs starting in core
            valid = codes >= 0
            change = np.ones(len(codes), dtype=bool)
            change[1:] = codes[1:] != codes[:-1]
            starts = np.nonzero(change)[0]
            lengths = np.diff(np.append(starts, len(codes)))
            keep = (starts >= cs) & (starts < ce) & valid[starts]
            starts, lengths = starts[keep], lengths[keep]
            base = codes[starts]
            pyr = np.where((base == 1) | (base == 2), "C", "T")   # C/G -> C, A/T -> T
            for X in ("C", "T"):
                L = lengths[pyr == X]
                for r in range(6):
                    sel = (L == r + 1) if r < 5 else (L >= 6)
                    add(f"1:Del:{X}:{r}", sel.sum())
                for r in range(1, 6):
                    sel = (L == r) if r < 5 else (L >= 5)
                    add(f"1:Ins:{X}:{r}", sel.sum())
            # tandem tracts, period k
            for k in range(2, max_period + 1):
                n = len(codes)
                match = (codes[:-k] == codes[k:]) & valid[:-k] & valid[k:]
                st, m = _runs(match)
                ok = (m >= k) & (st >= cs) & (st < ce)
                st, m = st[ok], m[ok]
                # drop units that repeat with a smaller period p | k
                for p in range(1, k):
                    if k % p:
                        continue
                    lower = np.ones(len(st), dtype=bool)
                    for i in range(k - p):
                        idx = np.minimum(st + i, n - 1)
                        idx2 = np.minimum(st + i + p, n - 1)
                        lower &= codes[idx] == codes[idx2]
                    st, m = st[~lower], m[~lower]
                copies = m // k + 1
                for r in range(1, 6):
                    c_needed = r + 1
                    sel = (copies == c_needed) if r < 5 else (copies >= 6)
                    add(f"{k}:Del:R:{r}", sel.sum())
                for r in range(2, 6):
                    sel = (copies == r) if r < 5 else (copies >= 5)
                    add(f"{k}:Ins:R:{r}", sel.sum())
    return out, total_bp
