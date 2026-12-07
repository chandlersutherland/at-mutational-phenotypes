#!/usr/bin/env python
"""Lift a TAIR10 VCF to uni-1D/+ reference B as a DupCaller -g mask.

Usage: liftvcf_to_b.py --vcf in.vcf.gz --chain TAIR10_to_B.chain --ref-b B.fa --src label --out out.vcf.gz
"""
import argparse
import collections

import pysam


# ---------------------------------------------------------------- chain
class Chain:
    """Ungapped blocks of a bcftools consensus chain (t = A/TAIR10, q = B). Chromosomes
    without a chain are identical in A and B."""

    def __init__(self, path):
        self.blocks = {}  # chrom -> list of (t_start, q_start, size)
        cur = None
        with open(path) as fh:
            for line in fh:
                f = line.split()
                if not f:
                    continue
                if f[0] == "chain":
                    chrom = f[2]
                    t, q = int(f[5]), int(f[10])
                    cur = self.blocks.setdefault(chrom, [])
                    continue
                size = int(f[0])
                cur.append((t, q, size))
                if len(f) == 3:
                    t += size + int(f[1])
                    q += size + int(f[2])
        self.t_starts = {c: [b[0] for b in bl] for c, bl in self.blocks.items()}
        self.q_starts = {c: [b[1] for b in bl] for c, bl in self.blocks.items()}

    def _lift(self, chrom, pos, starts, key_from, key_to):
        import bisect
        if chrom not in self.blocks:
            return pos
        bl = self.blocks[chrom]
        i = bisect.bisect_right(starts[chrom], pos) - 1
        if i < 0:
            return None
        b = bl[i]
        off = pos - b[key_from]
        if off >= b[2]:
            return None  # inside an indel gap
        return b[key_to] + off

    def a2b(self, chrom, pos):
        return self._lift(chrom, pos, self.t_starts, 0, 1)

    def b2a(self, chrom, pos):
        return self._lift(chrom, pos, self.q_starts, 1, 0)


def cmd_liftvcf(a):
    """Lift a TAIR10 (A) VCF to reference B for use as a DupCaller -g mask. DupCaller masks by
    position (SNV vs indel, AF >= -gaf), not by allele, so each record keeps its position and
    variant type: REF is rewritten to the B sequence over the lifted span and ALT keeps the
    original length (a single-base ALT that equals the new REF is replaced by the old REF).
    Records whose span is not contiguous in B are dropped and counted. Genotypes are dropped;
    INFO/AF is kept (AC/AN recomputed downstream are not needed for the mask)."""
    chain = Chain(a.chain)
    bfa = pysam.FastaFile(a.ref_b)
    vin = pysam.VariantFile(a.vcf)
    hdr = pysam.VariantHeader()
    for c in bfa.references:
        hdr.contigs.add(c, length=bfa.get_reference_length(c))
    hdr.add_meta("INFO", items=[("ID", "AF"), ("Number", "A"), ("Type", "Float"), ("Description", "Allele frequency (from source VCF)")])
    hdr.add_meta("INFO", items=[("ID", "SRC"), ("Number", "1"), ("Type", "String"), ("Description", "source of the mask record")])
    hdr.add_meta("INFO", items=[("ID", "APOS"), ("Number", "1"), ("Type", "Integer"), ("Description", "1-based TAIR10 position")])
    vout = pysam.VariantFile(a.out, "wz", header=hdr)
    tally = collections.Counter()
    for rec in vin:
        if rec.alts is None:
            continue
        p0 = chain.a2b(rec.chrom, rec.pos - 1)
        p1 = chain.a2b(rec.chrom, rec.pos - 1 + len(rec.ref) - 1)
        if p0 is None or p1 is None or p1 - p0 != len(rec.ref) - 1:
            tally["unliftable"] += 1
            continue
        new_ref = bfa.fetch(rec.chrom, p0, p0 + len(rec.ref)).upper()
        alts = []
        for alt in rec.alts:
            if alt == "*" or alt.startswith("<"):
                continue
            if len(alt) == len(rec.ref) == 1:
                alts.append(alt if alt.upper() != new_ref else rec.ref.upper())
            elif len(alt) == len(new_ref):
                alts.append(alt if alt.upper() != new_ref else rec.ref.upper())
            else:  # indel: keep the length, anchor on the new REF base
                alts.append(new_ref[0] + alt[1:] if len(alt) > 1 else new_ref[0])
        alts = [x for x in dict.fromkeys(alts) if x.upper() != new_ref]
        if not alts:
            tally["no_alt_left"] += 1
            continue
        o = vout.new_record(contig=rec.chrom, start=p0, alleles=(new_ref, *alts))
        try:
            af = list(rec.info["AF"])
        except KeyError:
            af = [1.0]
        o.info["AF"] = [max(af)] * len(alts)
        o.info["SRC"] = a.src
        o.info["APOS"] = rec.pos
        vout.write(o)
        tally["lifted" if new_ref == rec.ref.upper() else "lifted_ref_changed"] += 1
    vout.close()
    pysam.tabix_index(a.out, preset="vcf", force=True)
    for k, v in sorted(tally.items()):
        print(f"{a.src}\t{k}\t{v}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--vcf", required=True)
    p.add_argument("--chain", required=True)
    p.add_argument("--ref-b", required=True)
    p.add_argument("--src", required=True)
    p.add_argument("--out", required=True)
    cmd_liftvcf(p.parse_args())
