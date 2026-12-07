"""One parser per published dataset. Each returns a StudyData with:

  samples : list of dict(sample_id, genotype in {'ko','wt'}, time)
  snvs    : list of (sample_id, chrom, pos1, ref, alt)           - classified downstream
  indels  : list of (sample_id, chrom, pos1, ref, alt)           - classified downstream
  sbs_counts / sbs_opportunity : precomputed per-sample SBS96 tables, when the source
            provides counts instead of variants (Meier 2021, NanoSeq tables)
  exposure_bp : per-sample callable bp for indel rates (NanoSeq only; WGS uses the genome)

Sample rosters always come from the study's own sample list, never from "samples that
have at least one call", so a sample with zero indels still contributes its exposure.
"""
import csv
from dataclasses import dataclass, field
from pathlib import Path

import openpyxl

from .channels import SBS96


@dataclass
class StudyData:
    samples: list = field(default_factory=list)
    snvs: list = field(default_factory=list)
    indels: list = field(default_factory=list)
    sbs_counts: dict = None          # sample -> {channel: count}
    sbs_opportunity: dict = None     # sample -> {channel: opportunity}
    exposure_bp: dict = None         # sample -> callable bp
    sbs6_counts: dict = None         # sample -> {C>A..T>G: count} (SBS6-only sources)
    notes: list = field(default_factory=list)


def _xlsx_rows(path, sheet):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    return list(wb[sheet].iter_rows(values_only=True))


def _after_header(rows, first_cell):
    for i, r in enumerate(rows):
        if r and isinstance(r[0], str) and r[0].strip() == first_cell:
            return [x for x in rows[i + 1:] if x and x[0] is not None]
    raise ValueError(f"header starting {first_cell!r} not found")


def _split_snv_indel(sample, chrom, pos, ref, alt, data):
    ref, alt = str(ref).strip(), str(alt).strip()
    if len(ref) == 1 and len(alt) == 1 and ref != "-" and alt != "-":
        data.snvs.append((sample, str(chrom), int(pos), ref, alt))
    elif len(ref) != len(alt) or "-" in (ref, alt):
        data.indels.append((sample, str(chrom), int(pos), ref, alt))
    else:
        data.notes.append(f"{sample} {chrom}:{pos} {ref}>{alt}: multi-base substitution skipped")


# --- Liu & Zhang 2021 (yeast msh2-delta MA, 2023-corrected Supplementary Data 1) -----------
def liu_zhang_2021(c, raw):
    path = raw / "liu_zhang_2021_corr2023/suppdata1_corrected.xlsx"
    d = StudyData()
    for sheet, geno, t in (("first-round MA", "ko", c["ko_time"]),
                           ("second-round MA", "wt", c["wt_time"])):
        seen = []
        for r in _after_header(_xlsx_rows(path, sheet), "Sample"):
            sample, poscell, ref, alt = str(r[0]), r[1], r[2], r[3]
            if ref is None or alt is None:
                continue
            chrom, pos = poscell.split(":")
            chrom = chrom.replace("ref|", "").replace("|", "")
            if sample not in seen:
                seen.append(sample)
            _split_snv_indel(sample, chrom, pos, ref, alt, d)
        d.samples += [dict(sample_id=s, genotype=geno, time=t) for s in seen]
        d.notes.append(f"{sheet}: {len(seen)} lines (roster = lines with >=1 call; MA lines "
                       f"of this length all carry calls)")
    return d


# --- Zou et al. 2021 (human iPSC CRISPR KO subclones; COMSIG_KO repo call lists) --------
def zou_2021(c, raw):
    base = raw / "zou_2021"
    d = StudyData()
    keep = {}
    with open(base / "allsamples43genes.txt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["Ko_gene"] == c["ko"]:
                keep[r["Sample"]] = ("ko", float(r["Doublings"]), r["Clonality"])
            elif r["Ko_gene"] == c["wt"]:
                keep[r["Sample"]] = ("wt", float(r["Doublings"]), r["Clonality"])
    for s, (g, t, clon) in keep.items():
        d.samples.append(dict(sample_id=s, genotype=g, time=t, clonality=clon))
    for fname, bucket in (("total_subs_43genes.txt", "snv"), ("total_indels_43genes.txt", "indel")):
        with open(base / fname) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["Sample"] in keep:
                    _split_snv_indel(r["Sample"], r["Chrom"], r["Pos"], r["Ref"], r["Alt"], d)
    return d


# --- IsoMut tables (Nemeth 2020, Poti 2019; chicken DT40) ------------------------------
def _isomut(d, rows, sample_to_geno):
    for r in rows:
        sample = str(r[0]).strip()
        if sample not in sample_to_geno:
            continue
        _split_snv_indel(sample, r[1], r[2], r[5], r[6], d)


def nemeth_2020(c, raw):
    path = raw / "nemeth_2020/mmc1.xlsx"
    d = StudyData()
    # Roster from Table S4 (per-clone mutation summary). Table S1 lists only the MSH2-/-
    # clones; the 3 WT clones were sequenced earlier (Zamborszky 2016) and appear in S2-S4.
    s4_rows = _after_header(_xlsx_rows(path, "Table S4"), "Sample")
    roster = {}
    for r in s4_rows:
        sample, geno = str(r[0]).strip(), r[2]
        if geno in ("MSH2", "WT") and not sample.endswith("_start"):
            roster[sample] = "ko" if geno == "MSH2" else "wt"
    d.samples = [dict(sample_id=s, genotype=g, time=None) for s, g in roster.items()]
    _isomut(d, _after_header(_xlsx_rows(path, "Table S2"), "Sample"), roster)
    _isomut(d, _after_header(_xlsx_rows(path, "Table S3"), "Sample"), roster)
    d.notes.append("roster = Table S4 MSH2 and WT clones (starting clones excluded)")
    s4 = {str(r[0]).strip(): (r[3], r[4], r[5]) for r in s4_rows}
    for s in roster:
        snv = sum(1 for x in d.snvs if x[0] == s)
        ins = sum(1 for x in d.indels if x[0] == s and str(x[3]) == "-")
        dele = sum(1 for x in d.indels if x[0] == s and str(x[4]) == "-")
        if (snv, ins, dele) != tuple(int(v) for v in s4[s]):
            raise ValueError(f"Nemeth 2020 {s}: Tables S2/S3 give SNV/ins/del {snv}/{ins}/{dele} "
                             f"but Table S4 says {s4[s]}")
    d.notes.append("per-sample SNV/insertion/deletion counts match Table S4 for every sample used")
    return d


def poti_2019(c, raw):
    path = raw / "poti_2019/additional_file_1.xlsx"
    d = StudyData()
    roster = {}
    for r in _after_header(_xlsx_rows(path, "Table S1"), "sample"):
        sample, geno, treat = str(r[0]).strip(), r[1], r[2]
        if treat == "mock" and geno in (c["ko"], c["wt"]):
            roster[sample] = "ko" if geno == c["ko"] else "wt"
    d.samples = [dict(sample_id=s, genotype=g, time=None) for s, g in roster.items()]
    # Genotype comes from Table S1 by sample ID. Table S3's own 'genotype' column is
    # internally inconsistent (e.g. HR10 rows labelled both BRCA2 and RAD51C) - ignore it.
    _isomut(d, _after_header(_xlsx_rows(path, "Table S2"), "sample"), roster)
    _isomut(d, _after_header(_xlsx_rows(path, "Table S3"), "sample"), roster)
    d.notes.append("roster = Table S1 'mock' descendent clones; ancestral clones excluded; "
                   "genotype taken from Table S1 (Table S3 genotype column is inconsistent)")
    # Table S3's insertion/deletion blocks are mislabelled for several HR genotypes (e.g.
    # HR10: 12 insertion rows vs 5 insertions in Table S4). Check every sample we use
    # against the per-sample totals in Table S4 and fail loudly on any mismatch.
    s4 = {str(r[0]).strip(): (r[3], r[4], r[5])
          for r in _after_header(_xlsx_rows(path, "Table S4"), "Sample_name")}
    for s in roster:
        snv = sum(1 for x in d.snvs if x[0] == s)
        ins = sum(1 for x in d.indels if x[0] == s and str(x[3]) == "-")
        dele = sum(1 for x in d.indels if x[0] == s and str(x[4]) == "-")
        if (snv, ins, dele) != tuple(int(v) for v in s4[s]):
            raise ValueError(f"Poti 2019 {s}: Tables S2/S3 give SNV/ins/del {snv}/{ins}/{dele} "
                             f"but Table S4 says {s4[s]}")
    d.notes.append("per-sample SNV/insertion/deletion counts match Table S4 for every sample used")
    return d


# --- Meier et al. 2021 (C. elegans MA lines; per-sample SBS96 counts only) -------------
def meier_2021(c, raw):
    base = raw / "meier_2021"
    d = StudyData(sbs_counts={})
    rows = _after_header(_xlsx_rows(base / "S1_Table.xlsx", "Sample_description"), "Sample")
    roster = {}
    for r in rows:
        sample, geno, gen, typ = str(r[0]), r[2], r[3], r[6]
        if typ != "mut.acc." or gen != c["generation"]:
            continue
        if geno == c["ko"]:
            roster[sample] = "ko"
        elif geno == c["wt"]:
            roster[sample] = "wt"
    with open(base / "MA_mutation_counts.csv") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        # 'A.C.A.G' = 5' base . ref . alt . 3' base  ->  'A[C>A]G'
        col = {i: f"{h[0]}[{h[2]}>{h[4]}]{h[6]}" for i, h in enumerate(header)
               if len(h) == 7 and h.count(".") == 3}
        assert sorted(col.values()) == sorted(SBS96), "unexpected SBS96 header"
        for r in reader:
            if r[0] in roster:
                d.sbs_counts[r[0]] = {ch: int(float(r[i])) for i, ch in col.items()}
    missing = [s for s in roster if s not in d.sbs_counts]
    if missing:
        d.notes.append(f"in S1 Table but absent from MA_mutation_counts.csv, dropped: {missing}")
    d.samples = [dict(sample_id=s, genotype=g, time=c["generation"])
                 for s, g in roster.items() if s in d.sbs_counts]
    return d


# --- NanoSeq tables (written by scripts/02_nanoseq_tables.py) ---------------------------
def nanoseq_tables(c, raw):
    base = Path(c["tables"])
    d = StudyData(sbs_counts={}, sbs_opportunity={}, exposure_bp={})
    keep = {}
    with open(base / "samples.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["genotype"] == c["ko"]:
                keep[r["sample_id"]] = "ko"
            elif r["genotype"] == c["wt"]:
                keep[r["sample_id"]] = "wt"
            else:
                continue
            d.exposure_bp[r["sample_id"]] = int(r["callable_bp"])
    d.samples = [dict(sample_id=s, genotype=g, time=None) for s, g in keep.items()]
    with open(base / "sbs96.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s = r["sample_id"]
            if s in keep:
                d.sbs_counts.setdefault(s, {})[r["channel"]] = int(r["count"])
                d.sbs_opportunity.setdefault(s, {})[r["channel"]] = int(r["opportunity"])
    with open(base / "indels.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["sample_id"] in keep:
                d.indels.append((r["sample_id"], r["chrom"], int(r["pos"]), r["ref"], r["alt"]))
    return d


# --- Foster et al. 2018 (E. coli mutS MA; SBS6 totals only) ---------------------------
# Table S3 of FosterS2_Tables.pdf (Genetics 2018 supplement, doi:10.1534/genetics.118.301237):
# lines, total line-generations, then BPS counts per class. LB / 37C, single mutS deletions.
FOSTER_TABLE_S3 = {
    # sample: (genotype, line-generations, {A:T>G:C, G:C>A:T, A:T>T:A, G:C>T:A, A:T>C:G, G:C>C:G})
    "WT_combined": ("wt", 2015066, (388, 664, 162, 302, 307, 110)),
    "PFM342": ("ko", 17041, (1915, 442, 20, 9, 18, 6)),
    "PFM343": ("ko", 21922, (2128, 593, 30, 14, 20, 12)),
    "PFM555_556": ("ko", 24148, (2122, 591, 19, 5, 17, 10)),
}
_FOSTER_CLASSES = ("T>C", "C>T", "T>A", "C>A", "T>G", "C>G")   # same order, pyrimidine form


def foster_2018(c, raw):
    d = StudyData(sbs6_counts={})
    for s, (geno, gens, vals) in FOSTER_TABLE_S3.items():
        d.samples.append(dict(sample_id=s, genotype=geno, time=gens))
        d.sbs6_counts[s] = dict(zip(_FOSTER_CLASSES, vals))
    d.notes.append("hard-coded from Foster 2018 Table S3 (PDF); SBS6 resolution, no indels")
    return d


PARSERS = dict(foster_2018=foster_2018, liu_zhang_2021=liu_zhang_2021, zou_2021=zou_2021, nemeth_2020=nemeth_2020,
               poti_2019=poti_2019, meier_2021=meier_2021, nanoseq_tables=nanoseq_tables)
