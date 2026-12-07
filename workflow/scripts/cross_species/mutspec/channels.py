"""Channel definitions: SBS96 (COSMIC order), SBS6, ID83 (SigProfiler order), and the
7 top-level ID83 groups used for the ID7 indel delta."""

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
SUBS = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
BASES = "ACGT"


def revcomp(s):
    return s.translate(COMPLEMENT)[::-1]


# --- SBS ---------------------------------------------------------------------------
SBS96 = [f"{a}[{s}]{b}" for s in SUBS for a in BASES for b in BASES]
SBS6 = SUBS


def sbs96_channel(tri, alt):
    """Pyrimidine-referenced SBS96 label from a reference trinucleotide (5'-ref-3' on the
    + strand) and the + strand alt base, e.g. ('ACG', 'T') -> 'A[C>T]G'."""
    ref = tri[1]
    if ref in "CT":
        return f"{tri[0]}[{ref}>{alt}]{tri[2]}"
    rc = revcomp(tri)
    return f"{rc[0]}[{rc[1]}>{alt.translate(COMPLEMENT)}]{rc[2]}"


def sbs96_to_sbs6(channel):
    return channel[2:5]


def canonical_trinuc(tri):
    return tri if tri[1] in "CT" else revcomp(tri)


# --- ID83 ---------------------------------------------------------------------------
def _id83_labels():
    out = []
    for kind in ("Del", "Ins"):
        for base in ("C", "T"):
            out += [f"1:{kind}:{base}:{r}" for r in range(6)]
    for kind in ("Del", "Ins"):
        for length in (2, 3, 4, 5):
            out += [f"{length}:{kind}:R:{r}" for r in range(6)]
    for length, max_mh in ((2, 1), (3, 2), (4, 3), (5, 5)):
        out += [f"{length}:Del:M:{m}" for m in range(1, max_mh + 1)]
    return out


ID83 = _id83_labels()
assert len(ID83) == 83

# 7 summary groups (the standard top-level ID83 grouping). ">1bp at repeats" includes the
# R:0 channels (deleted/inserted unit present once, i.e. no adjacent copy) exactly as the
# ID83 plot groups them; MH deletions are the M channels only.
ID7 = ["1bp C del", "1bp T del", "1bp C ins", "1bp T ins",
       ">1bp del (repeat)", ">1bp ins (repeat)", "MH del"]


def id83_to_id7(label):
    length, kind, cls, _ = label.split(":")
    if length == "1":
        return f"1bp {cls} {'del' if kind == 'Del' else 'ins'}"
    if cls == "M":
        return "MH del"
    return ">1bp del (repeat)" if kind == "Del" else ">1bp ins (repeat)"


def pcawg_to_id83(name):
    """Convert PCAWG-style names used in Poti et al. 2019 Table S12 (e.g. 'DEL_C_1_5+',
    'INS_repeats_5+_0', 'DEL_MH_4_2') to SigProfiler ID83 labels."""
    parts = name.split("_")
    kind = "Del" if parts[0] == "DEL" else "Ins"
    strip = lambda s: s.rstrip("+")
    if parts[1] in ("C", "T"):
        return f"1:{kind}:{parts[1]}:{strip(parts[3])}"
    if parts[1] == "repeats":
        return f"{strip(parts[2])}:{kind}:R:{strip(parts[3])}"
    if parts[1] == "MH":
        return f"{strip(parts[2])}:Del:M:{strip(parts[3])}"
    raise ValueError(name)
