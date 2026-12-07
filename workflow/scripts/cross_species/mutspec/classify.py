"""Turn one study-reported variant into an SBS96 or ID83 channel.

Input conventions handled (set per study in config/studies.toml, `variant_style`):
  vcf     : VCF anchor style, pos = 1-based position of REF[0]; indels share a leading
            anchor base (ref='CTT' alt='C' deletes 'TT'; ref='A' alt='AT' inserts 'T').
  isomut  : IsoMut tables (Nemeth 2020, Poti 2019): ref '-' = insertion, alt '-' =
            deletion, no anchor base. `isomut_offset` (config) gives where the event sits
            relative to `pos`; it was fixed empirically (see scripts/validate_id83.py).

Every indel is converted to (chrom, start0, kind, seq) - for a deletion the deleted
bases are ref[start0:start0+len(seq)], for an insertion seq goes immediately before
ref[start0] - then left-aligned and classified with SigProfiler ID83 rules.
"""
from .channels import sbs96_channel, COMPLEMENT


class Skip(Exception):
    """Variant cannot be classified; message says why (logged, never silent)."""


def sbs(genome, chrom, pos1, ref, alt):
    native = genome.resolve(chrom)
    if native is None:
        raise Skip(f"chrom {chrom} not in reference")
    if pos1 < 2 or pos1 > genome.length(native) - 1:
        raise Skip("edge position")
    tri = genome.seq(native, pos1 - 2, pos1 + 1)
    if tri[1] != ref:
        raise Skip(f"ref mismatch (reference has {tri[1]}, study says {ref})")
    if "N" in tri:
        raise Skip("N in context")
    return sbs96_channel(tri, alt)


def to_event(style, pos1, ref, alt, isomut_offset=0):
    """Return (start0, kind, seq) or raise Skip."""
    ref, alt = str(ref).upper(), str(alt).upper()
    if style == "vcf":
        if len(ref) > len(alt) and ref.startswith(alt):
            return pos1 - 1 + len(alt), "del", ref[len(alt):]
        if len(alt) > len(ref) and alt.startswith(ref):
            return pos1 - 1 + len(ref), "ins", alt[len(ref):]
        raise Skip(f"complex indel {ref}>{alt}")
    if style == "isomut":
        if ref == "-":
            return pos1 - 1 + isomut_offset, "ins", alt
        if alt == "-":
            return pos1 - 1 + isomut_offset, "del", ref
        raise Skip(f"complex indel {ref}>{alt}")
    raise ValueError(style)


def _left_align(genome, native, start0, seq):
    """Shift an indel left while the preceding reference base equals its last base."""
    while start0 > 0:
        prev = genome.seq(native, start0 - 1, start0)
        if prev != seq[-1]:
            break
        seq = seq[-1] + seq[:-1]
        start0 -= 1
    return start0, seq


def _copies_right(genome, native, pos0, unit, cap=6):
    k = 0
    L = len(unit)
    while k < cap and genome.seq(native, pos0 + k * L, pos0 + (k + 1) * L) == unit:
        k += 1
    return k


def id83(genome, chrom, start0, kind, seq):
    native = genome.resolve(chrom)
    if native is None:
        raise Skip(f"chrom {chrom} not in reference")
    if not seq or set(seq) - set("ACGT"):
        raise Skip(f"bad indel sequence {seq!r}")
    L = len(seq)
    if kind == "del":
        if genome.seq(native, start0, start0 + L) != seq:
            raise Skip(f"deleted sequence {seq} not found in reference at {chrom}:{start0 + 1}")
        start0, seq = _left_align(genome, native, start0, seq)
        k = _copies_right(genome, native, start0 + L, seq)
        if L == 1:
            b = seq if seq in "CT" else seq.translate(COMPLEMENT)
            return f"1:Del:{b}:{min(k, 5)}"
        Lb = min(L, 5)
        if k > 0:
            return f"{Lb}:Del:R:{min(k, 5)}"
        right = genome.seq(native, start0 + L, start0 + 2 * L)
        mh = 0
        for m in range(L - 1, 0, -1):
            if seq[:m] == right[:m]:
                mh = m
                break
        if mh:
            return f"{Lb}:Del:M:{min(mh, 5)}"
        return f"{Lb}:Del:R:0"
    if kind == "ins":
        start0, seq = _left_align(genome, native, start0, seq)
        k = _copies_right(genome, native, start0, seq)
        if L == 1:
            b = seq if seq in "CT" else seq.translate(COMPLEMENT)
            return f"1:Ins:{b}:{min(k, 5)}"
        return f"{min(L, 5)}:Ins:R:{min(k, 5)}"
    raise ValueError(kind)
