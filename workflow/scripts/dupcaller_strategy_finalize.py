"""Finalize one named DupCaller strategy (workflow/rules/calling.smk, rule strategy_finalize_<name>):
DupCaller call + estimate output -> the production per-library layout the figure scripts read,
results/dupcaller/{seq_id}/<strategy>/<compartment, default nuclear>/{sid}/:

  {sid}_snv.vcf / {sid}_indel.vcf        rows on the strategy's contigs (default Chr1-5) of the DupCaller VCFs; PASS rows may be relabelled
                                        recurrent / plant_dup / unliftable (FILTER)
  {sid}_snv_pass.vcf / _indel_pass.vcf  PASS only, one row per site
  {sid}_sbs_burden.txt / _indel_burden.txt   production keys (uncorrected burden, 95% CI, mutation number) +
                                        'Duplex coverage' (= denominator)
  trinuc_mut_counts.csv                 96 rows: mut_counts = kept SNV sites per pyrimidine context/substitution;
                                        count_sub = per-substitution duplex opportunity (DupCaller
                                        SBS/_trinuc_by_duplex_group.txt, folded, scaled so sum/3 = SNV denominator)

Options (params):
  recurrence  'posthoc': allele (chrom, pos, ref, alt) PASS in >= 2 plants of this strategy's calls (libraries of one
              plant count once) -> position mask, numerator AND denominator: SNV mask = recurrent SNV positions;
              indel mask = recurrent SNV positions + REF spans of recurrent indels; PASS calls at masked positions
              -> FILTER recurrent; SNV denominator minus the library's SNV duplex coverage at SNV-mask positions,
              indel denominator scaled by the share of indel coverage left (coverage cache). Writes the allele list,
              mask BEDs and denominator table.
              anything else: no post-hoc recurrence (a 'recall' strategy already masked them at call time).
  unique      'library': numerator = unique PASS sites per library; 'plant': as library, and a site in several
              libraries of ONE plant counts once (kept in the library with most molecules, tie: larger SNV
              denominator, then sample_id; the others -> FILTER plant_dup); '' / None: DupCaller's molecule counts.
  uni-1D/+ libraries called on reference B (lift: true): Chr1 rows lifted B -> TAIR10 with the chain; PASS rows in
  B-only sequence -> FILTER unliftable. The denominator stays DupCaller's (includes B-only coverage, a small share).

Local test: python dupcaller_strategy_finalize.py <params.json>  (keys = the snakemake params below)
"""
import csv
import json
import os
import sys
from collections import defaultdict

import numpy as np
from scipy.stats import chi2

if 'snakemake' in globals():
    P = dict(snakemake.params.items())
    sys.stderr = open(snakemake.log[0], 'w')
else:
    P = json.load(open(sys.argv[1]))

STRAT = P['strategy']
LIBS = P['libraries']          # list of {sample_id, seq_id, plant, src_dir, covcache, lift}
RECMASK = P.get('recurrence') == 'posthoc'
UNIQUE = P.get('unique') in ('library', 'plant')
UNIQPLANT = P.get('unique') == 'plant'
OUT_ROOT = P['out_root']       # results/dupcaller
RECUR_PREFIX = P['recur_prefix']   # e.g. results/strategy_tables/recurrent_ -> <prefix>alleles_<strat>.tsv etc.
# contigs kept (strategy key contigs; default nuclear Chr1-5) and the strat subdirectory (strategy key compartment)
NUCLEAR = set(P.get('contigs') or [f'Chr{i}' for i in range(1, 6)])
COMPARTMENT = P.get('compartment') or 'nuclear'
COMP = str.maketrans('ACGT', 'TGCA')
TAIR10_CHR1_LEN = P.get('tair10_chr1_length', 30427671)
LIFT = {r['sample_id'] for r in LIBS if r.get('lift')}

# chain TAIR10 -> reference B (Chr1); blocks (t0, q0, size)
_blk = []
if LIFT:
    _t = _q = 0
    for _l in open(P['chain']).read().split('\n')[1:]:
        _f = _l.split()
        if not _f:
            continue
        _s = int(_f[0])
        _blk.append((_t, _q, _s))
        if len(_f) == 3:
            _t += _s + int(_f[1]); _q += _s + int(_f[2])


def lift_row(sid, chrom, pos):
    """1-based position as string; reference-B Chr1 positions of lifted libraries -> TAIR10, None if unliftable"""
    if sid not in LIFT or chrom != 'Chr1':
        return pos
    p0 = int(pos) - 1
    for t0, q0, sz in _blk:
        if q0 <= p0 < q0 + sz:
            return str(t0 + p0 - q0 + 1)
    return None


def read_kv(path):
    return dict(l.rstrip('\n').split('\t') for l in open(path))


# ---- load PASS calls + DupCaller burden -----------------------------------------------------------------------------
CALLS, burden = [], {}
for lib in LIBS:
    sid, d = lib['sample_id'], lib['src_dir']
    for t, vcf, bf in (('snv', f'SBS/{sid}_sbs.vcf', f'SBS/{sid}_sbs_burden.txt'),
                       ('indel', f'INDEL/{sid}_indel.vcf', f'INDEL/{sid}_indel_burden.txt')):
        v = read_kv(f'{d}/{bf}')
        burden[(sid, t)] = {'denom': v['Duplex coverage'], 'burden': v['Uncorrected burden'],
                            'lower95': v['Uncorrected burden 95% lower'],
                            'upper95': v['Uncorrected burden 95% upper'],
                            'molecules': v['Uncorrected mutation number']}
        mol = defaultdict(int)
        for l in open(f'{d}/{vcf}'):
            if l[0] == '#':
                continue
            x = l.split('\t', 8)
            if x[6] != 'PASS' or x[0] not in NUCLEAR:
                continue
            p = lift_row(sid, x[0], x[1])
            if p is not None:
                mol[(x[0], p, x[3], x[4])] += 1
        for (c, p, ref, alt), n in mol.items():
            CALLS.append({'sample_id': sid, 'type': t, 'chrom': c, 'pos': p, 'ref': ref, 'alt': alt,
                          'plant': lib['plant'], 'molecules': n})

# ---- recurrence (post hoc, position mask) --------------------------------------------------------------------------
recurrent = set()
rec_snv, rec_ind = defaultdict(set), defaultdict(set)
if RECMASK:
    plants, libs = defaultdict(set), defaultdict(set)
    for r in CALLS:
        k = (r['chrom'], r['pos'], r['ref'], r['alt'])
        plants[k].add(r['plant'])
        libs[k].add(r['sample_id'])
    recurrent = {k for k, v in plants.items() if len(v) >= 2}
    with open(f'{RECUR_PREFIX}alleles_{STRAT}.tsv', 'w') as fh:
        fh.write('chrom\tpos\tref\talt\tn_plants\tplants\tlibraries\n')
        for k in sorted(recurrent, key=lambda k: (k[0], int(k[1]))):
            fh.write('\t'.join(k) + f'\t{len(plants[k])}\t{",".join(sorted(plants[k]))}\t{",".join(sorted(libs[k]))}\n')
    print(len(recurrent), 'recurrent alleles', file=sys.stderr)
    for c, p, ref, alt in recurrent:
        p0 = int(p) - 1
        if len(ref) == 1 and len(alt) == 1:
            rec_snv[c].add(p0)
            rec_ind[c].add(p0)
        else:
            rec_ind[c].update(range(p0, p0 + len(ref)))
    for t, d in (('snv', rec_snv), ('indel', rec_ind)):
        with open(f'{RECUR_PREFIX}mask_{STRAT}_{t}.bed', 'w') as fh:
            for c in sorted(d):
                for p0 in sorted(d[c]):
                    fh.write(f'{c}\t{p0}\t{p0 + 1}\n')
    print(sum(map(len, rec_snv.values())), 'SNV-mask bp,', sum(map(len, rec_ind.values())), 'indel-mask bp',
          file=sys.stderr)


def rec_masked(c, pos, ref, alt):
    if not RECMASK:
        return False
    if (c, pos, ref, alt) in recurrent:
        return True
    p0 = int(pos) - 1
    if len(ref) == 1 and len(alt) == 1:
        return p0 in rec_snv[c]
    return any(q in rec_ind[c] for q in range(p0, p0 + len(ref)))


# ---- per-plant unique: owner library per (plant, type, allele) -----------------------------------------------------
plant_dup = defaultdict(set)
if UNIQPLANT:
    owners = defaultdict(list)
    for r in CALLS:
        k = (r['chrom'], r['pos'], r['ref'], r['alt'])
        if not rec_masked(*k):
            owners[(r['plant'], r['type'], k)].append(
                (r['molecules'], float(burden[(r['sample_id'], 'snv')]['denom']), r['sample_id']))
    n_dup = 0
    for (pl, t, k), v in owners.items():
        if len(v) > 1:
            keep = max(v, key=lambda x: (x[0], x[1], x[2]))[2]
            for x in v:
                if x[2] != keep:
                    plant_dup[x[2]].add(k)
                    n_dup += 1
    print(n_dup, 'library copies of within-plant shared sites -> plant_dup', file=sys.stderr)

gfreq = {r['']: r for r in csv.DictReader(open(P['trinuc_freq']))}
gcol = [c for c in next(iter(gfreq.values())) if c][0]


def pyr(ctx, alt):
    """pyrimidine-centred (context, substitution) for a ref trinucleotide + alt base"""
    if ctx[1] in 'AG':
        ctx, alt = ctx.translate(COMP)[::-1], alt.translate(COMP)
    return ctx, f'{ctx[1]}>{alt}'


def write_vcfs(src, dst, sid):
    """full (relabelled FILTERs) + PASS-collapsed VCFs; returns kept PASS sites and the burden numerator"""
    head, rows = [], []
    for line in open(src):
        if line[0] == '#':
            if sid in LIFT and line.startswith('##contig=<ID=Chr1,'):  # rows are lifted to TAIR10
                line = f'##contig=<ID=Chr1,length={TAIR10_CHR1_LEN}>\n'
            if line.startswith('#CHROM'):
                if RECMASK:
                    head.append('##FILTER=<ID=recurrent,Description="allele kept in >= 2 plants (position mask)">\n')
                if sid in LIFT:
                    head.append('##FILTER=<ID=unliftable,Description="reference-B position with no TAIR10 counterpart">\n')
                if UNIQPLANT:
                    head.append('##FILTER=<ID=plant_dup,Description="site counted in another library of this plant">\n')
            head.append(line)
            continue
        x = line.split('\t')
        if x[0] not in NUCLEAR:
            continue
        p = lift_row(sid, x[0], x[1])
        if p is None:
            if x[6] == 'PASS':
                x[6] = 'unliftable'
        else:
            x[1] = p
        if x[6] == 'PASS' and rec_masked(x[0], x[1], x[3], x[4]):
            x[6] = 'recurrent'
        if x[6] == 'PASS' and (x[0], x[1], x[3], x[4]) in plant_dup[sid]:
            x[6] = 'plant_dup'
        rows.append(x)
    with open(dst + '.vcf', 'w') as fh:
        fh.writelines(head + ['\t'.join(x) for x in rows])
    seen, pas = set(), []
    for x in rows:
        k = (x[0], x[1], x[3], x[4])
        if x[6] == 'PASS' and k not in seen:
            seen.add(k)
            pas.append(x)
    with open(dst + '_pass.vcf', 'w') as fh:
        fh.writelines(head + ['\t'.join(x) for x in pas])
    return pas, len(pas) if UNIQUE else sum(x[6] == 'PASS' for x in rows)


def write_burden(path, r, keys, n_pass, d):
    r = dict(r, denom=f'{d:.6g}')
    if RECMASK or UNIQUE:  # recount numerator after the recurrence filter / as unique sites
        d = float(r['denom'])
        lo = chi2.ppf(0.025, 2 * n_pass) / 2 / d if n_pass > 0 else 0.0
        r = dict(r, molecules=n_pass, burden=f'{n_pass / d:.6g}', lower95=f'{lo:.6g}',
                 upper95=f'{chi2.ppf(0.975, 2 * (n_pass + 1)) / 2 / d:.6g}')
    with open(path, 'w') as fh:
        for k, col in zip(keys, ('burden', 'lower95', 'upper95', 'molecules')):
            fh.write(f'{k}\t{r[col]}\n')
        fh.write(f'Duplex coverage\t{r["denom"]}\n')


removed, summary = [], []
for lib in sorted(LIBS, key=lambda r: r['sample_id']):
    sid, src = lib['sample_id'], lib['src_dir']
    out = f'{OUT_ROOT}/{lib["seq_id"]}/{STRAT}/{COMPARTMENT}/{sid}'
    os.makedirs(out, exist_ok=True)
    snv, n_snv = write_vcfs(f'{src}/SBS/{sid}_sbs.vcf', f'{out}/{sid}_snv', sid)
    _, n_indel = write_vcfs(f'{src}/INDEL/{sid}_indel.vcf', f'{out}/{sid}_indel', sid)
    d_snv, d_ind = float(burden[(sid, 'snv')]['denom']), float(burden[(sid, 'indel')]['denom'])
    if RECMASK:  # remove duplex coverage at recurrence-mask positions
        z = np.load(lib['covcache'])
        s_rm = sum(float(z['snv_' + c][sorted(rec_snv[c])].sum(dtype=np.float64)) for c in rec_snv)
        i_rm = sum(float(z['indel_' + c][sorted(rec_ind[c])].sum(dtype=np.float64)) for c in rec_ind)
        i_tot = sum(float(z['indel_' + c].sum(dtype=np.float64)) for c in NUCLEAR)
        removed.append((sid, s_rm, s_rm / d_snv, d_ind * i_rm / i_tot, i_rm / i_tot))
        d_snv, d_ind = d_snv - s_rm, d_ind * (1 - i_rm / i_tot)
    write_burden(f'{out}/{sid}_sbs_burden.txt', burden[(sid, 'snv')],
                 ('Uncorrected burden', 'Uncorrected burden 95% lower', 'Uncorrected burden 95% upper',
                  'Uncorrected mutation number'), n_snv, d_snv)
    write_burden(f'{out}/{sid}_indel_burden.txt', burden[(sid, 'indel')],
                 ('Indel burden', 'Indel burden 95% lower', 'Indel burden 95% upper', 'Indel number'), n_indel, d_ind)

    # per-substitution opportunity, folded to pyrimidine centre, scaled to the SNV denominator
    opp = defaultdict(float)
    tri = list(csv.reader(open(f'{src}/SBS/{sid}_trinuc_by_duplex_group.txt'), delimiter='\t'))
    for x in tri[1:]:
        ctx, alt = x[0].split('>')
        opp[pyr(ctx, alt)] += sum(map(float, x[1:]))
    scale = d_snv / (sum(opp.values()) / 3)
    muts = defaultdict(int)
    for x in snv:
        tn = dict(kv.split('=', 1) for kv in x[7].split(';') if '=' in kv).get('TN', '')
        if len(tn) == 3:
            muts[pyr(tn, x[4])] += 1
    by_ctx = defaultdict(list)
    for (c, s), v in opp.items():
        by_ctx[c].append(v * scale)
    ctx_count = {c: sum(v) / len(v) for c, v in by_ctx.items()}
    tot = sum(ctx_count.values())
    with open(f'{out}/trinuc_mut_counts.csv', 'w') as fh:
        w = csv.writer(fh)
        w.writerow(['pyrcontext', 'pyrsub', 'mut_counts', 'count', 'count_sub', 'genome_freq', 'sample_freq',
                    'ratio2genome', 'sample'])
        for (c, s) in sorted(opp):
            gf = float(gfreq[c][gcol])
            sf = ctx_count[c] / tot
            w.writerow([c, s, muts.get((c, s), 0), f'{ctx_count[c]:.6g}', f'{opp[(c, s)] * scale:.6g}',
                        gf, sf, sf / gf, sid])
    summary.append((sid, lib['seq_id'], lib['plant'], n_snv, f'{d_snv:.6g}', n_indel, f'{d_ind:.6g}'))
    print(sid, len(snv), 'SNV sites', file=sys.stderr, flush=True)

if RECMASK:
    with open(f'{RECUR_PREFIX}mask_{STRAT}_denominator_removed.tsv', 'w') as fh:
        fh.write('sample_id\tsnv_bases_removed\tsnv_frac\tindel_denom_removed\tindel_frac\n')
        for r in removed:
            fh.write('%s\t%.6g\t%.3g\t%.6g\t%.3g\n' % r)
with open(P['summary'], 'w') as fh:
    fh.write('sample_id\tseq_id\tplant\tsnv_n\tsnv_denom\tindel_n\tindel_denom\n')
    for r in summary:
        fh.write('\t'.join(map(str, r)) + '\n')
print(f'{len(summary)} libraries -> {OUT_ROOT}/*/{STRAT}/{COMPARTMENT}/', file=sys.stderr)
