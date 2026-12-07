# Named DupCaller calling strategies (config: dupcaller_strategies). A strategy = one set of DupCaller v5 call
# settings (masks, -maf, --rescue, error profile, regions) + post-call options (recurrence filter, unique-site
# counting), finalized into the production per-library layout results/dupcaller/{seq_id}/{strategy}/nuclear/{sid}/
# that the figure scripts read (strat = strategy name). Adding a strategy = adding a config entry.
#
# Strategy keys (defaults from dupcaller_strategies.defaults, then the built-in ones below):
#   caller         DupCaller version = a key of config dupcaller_callers (env, indexed reference dir, default
#                  flags; workflow/rules/reference.smk builds the reference copies); default v5
#   calls_dir      where DupCaller output lives, relative to OUTDIR (default dupcaller_strategies/<name>); point it
#                  at an existing run to adopt it: {calls_dir}/{seq_id}/{sid}/{SBS,INDEL}/..., {calls_dir}/covcache/
#   calls_from     reuse another strategy's calls (only the post-call options differ); no call keys needed
#   snv_mask / indel_mask   -m / -id BED templates with {plant} (sample sheet individual, spaces -> _); null = none.
#                  uni-1D/+ samples (dupcaller_v5.uni_ws, called on reference B) use uni_snv_mask / uni_indel_mask,
#                  default = the same path with 'uniWs4/' before the file name
#   maxaf, rescue, regions, threads, call_mem_mb   DupCaller call settings (-maf, --rescue, -r)
#   contigs / compartment   rows kept by finalize (default Chr1-5) and the strat subdirectory (default nuclear);
#                  organelle strategies: regions ChrC + contigs [ChrC] + compartment chloroplast (or ChrM)
#   flags          extra call flags; default = the caller's flags
#   error_profile  'learn' (learn in-call) or a strategy name (same caller): reuse its .../ERROR/{sid} via -E
#   samples / exclude   'all' (= dupcaller_v5 samples) or a list of sample_ids, which may include
#                  dupcaller_v5.call_only_seq_ids libraries (pilot; never in 'all'); exclude = sample_ids to drop
#   recurrence     false; 'posthoc' = alleles PASS in >= 2 plants of this strategy's calls masked by position,
#                  numerator and denominator (finalize); 'recall' = the same positions (from recurrence_from's calls)
#                  added to -m / -id and DupCaller re-run
#   recurrence_from  (recall) strategy whose calls define the recurrent alleles
#   unique         false; 'library' = unique PASS sites per library; 'plant' = and a site in several libraries of one
#                  plant counts once (FILTER plant_dup in the others)
#   coverage_samples  libraries that get a 2-column coverage BED in the strat dir (Fig 1: KVKCS002A)
#   helpers        region_burden regions / region_oe sample sets / gene_class: per-strategy tables for the figures
#
# Targets: dupcaller_strategy_<name> (calls + finalize + coverage BEDs), dupcaller_strategy_helpers_<name>,
# dupcaller_strategies_all. Needs dupcaller_callers (reference.smk) and the dupcaller_v5 block (samples, uni_ws,
# PoN masks): include after both.

import re

from snakemake.utils import validate


validate(config, '../schemas/dupcaller_strategies.schema.yaml')

_SCFG = config['dupcaller_strategies']

_SDEF = _SCFG.get('defaults') or {}

_STRAT_BUILTIN = dict(caller='v5', calls_dir=None, calls_from=None, snv_mask=None, indel_mask=None, uni_snv_mask=None,
                      uni_indel_mask=None, maxaf=0.35, rescue=False, regions='Chr{1..5}',
                      flags=None, threads=16, call_mem_mb=64000,
                      error_profile='learn', samples='all', exclude=[], recurrence=False, recurrence_from=None,
                      unique=False, coverage_samples=[], helpers={}, shared_tissue=None, rate_dispersion='shared',
                      contigs=None, compartment='nuclear')



def _strategy_resolve():
    out = {}
    for name, spec in (_SCFG.get('strategies') or {}).items():
        s = {**_STRAT_BUILTIN, **_SDEF, **(spec or {}), 'name': name}
        if s['caller'] not in DUPCALLER_CALLERS:
            raise ValueError(f"dupcaller_strategies.{name}.caller: {s['caller']} is not in dupcaller_callers")
        if s['flags'] is None:  # the caller version's default flags (e.g. v5: --mate-merge ...; stock: none)
            s['flags'] = DUPCALLER_CALLERS[s['caller']].get('flags') or ''
        if s['samples'] == 'all':
            sel = V5_SAMPLES
        else:
            unknown = sorted(set(s['samples']) - set(V5_CALLABLE))
            if unknown:
                raise ValueError(f'dupcaller_strategies.{name}.samples not callable (dupcaller_v5 samples / '
                                 f'call_only_seq_ids): {unknown}')
            sel = {k: V5_CALLABLE[k] for k in s['samples']}
        s['sample_map'] = {k: v for k, v in sel.items() if k not in (s['exclude'] or [])}
        if s['compartment'] != 'nuclear' and not s['contigs']:
            raise ValueError(f'dupcaller_strategies.{name}: compartment {s["compartment"]} needs contigs')
        s['contigs'] = s['contigs'] or [f'Chr{i}' for i in range(1, 6)]
        out[name] = s
    for name, s in out.items():
        if s['calls_from']:
            src = out[s['calls_from']]
            s['calls_dir'] = src['calls_dir'] or f'dupcaller_strategies/{src["name"]}'
            s['call_owner'] = src['name']
            s['caller'] = src['caller']
        else:
            s['calls_dir'] = s['calls_dir'] or f'dupcaller_strategies/{name}'
            s['call_owner'] = name
        if s['recurrence'] == 'recall' and not s['recurrence_from']:
            raise ValueError(f'dupcaller_strategies.{name}: recurrence: recall needs recurrence_from')
        for k in ('calls_from', 'recurrence_from') + (('error_profile',) if s['error_profile'] != 'learn' else ()):
            if s[k] and s[k] not in out:
                raise ValueError(f'dupcaller_strategies.{name}.{k}: unknown strategy {s[k]}')
    for name, s in out.items():
        ep = s['error_profile']
        if ep != 'learn' and not s['calls_from'] and out[ep]['caller'] != s['caller']:
            raise ValueError(f'dupcaller_strategies.{name}: error_profile {ep} was learned by caller '
                             f"{out[ep]['caller']}, not {s['caller']}")
    return out



STRATEGIES = _strategy_resolve()

# strategies rendered by workflow/rules/figures.smk get the figure helper tables (config figure_helpers, merged under
# their own helpers), the Fig 1 coverage BED (KVKCS002A) and, with --rescue, a shared-across-tissue set (shared_tissue)
_FIG_NAMES = set(config.get('figure_strategies') or []) | ({config['final_strategy']} if config.get('final_strategy') else set())

for _n, _s in STRATEGIES.items():
    sh = _s.get('shared_tissue')
    if sh is None:
        sh = {} if _s['rescue'] else False
    _s['shared_tissue'] = dict(sh, enabled=True) if sh is not False else False
    if _n in _FIG_NAMES:
        _s['helpers'] = {**(config.get('figure_helpers') or {}), **(_s['helpers'] or {})}
        _s['coverage_samples'] = sorted(set(_s['coverage_samples']) | {'KVKCS002A'})

# calls_dir -> owning strategy, for the strategies that run DupCaller themselves
STRATEGY_CALLERS = {s['calls_dir']: n for n, s in STRATEGIES.items() if not s['calls_from']}

if len(STRATEGY_CALLERS) != sum(not s['calls_from'] for s in STRATEGIES.values()):
    raise ValueError('dupcaller_strategies: two calling strategies share a calls_dir')

_STRAT_ALT = lambda keys: '|'.join(re.escape(k) for k in sorted(keys, key=len, reverse=True))

STRAT_FASTA_FAI = config['reference']['fasta'] + '.fai'

STRAT_TRINUC = OUTDIR + '/annotation/genome_trinuc_freq.csv'   # rule genome_trinuc_freq

STRAT_RECUR_PREFIX = STRAT_TABLES + '/recurrent_'  # post-hoc recurrence alleles / mask BEDs, read by the region helpers



def _strat_of_dir(calls_dir):
    return STRATEGIES[STRATEGY_CALLERS[calls_dir]]



def _strat_plant(sid):
    return V5_META[sid]['plant']



def _strat_mask(s, sid, kind):
    """-m (kind snv) / -id (kind indel) BED for one library of strategy s, or None"""
    plant = _strat_plant(sid)
    if s['recurrence'] == 'recall':
        uni = 'uniWs4/' if sid in V5_UNI_SAMPLES else ''
        return f"{OUTDIR}/dupcaller_strategies/{s['name']}/recall_masks/{uni}{plant}_{kind}.bed.gz"
    tpl = s[f'{kind}_mask']
    if not tpl:
        return None
    if sid in V5_UNI_SAMPLES:
        tpl = s[f'uni_{kind}_mask'] or os.path.join(os.path.dirname(tpl), 'uniWs4', os.path.basename(tpl))
    return tpl.format(plant=plant)



def _strat_error_prefix(s, sid):
    if s['error_profile'] == 'learn':
        return None
    ep = STRATEGIES[s['error_profile']]
    return f"{OUTDIR}/{ep['calls_dir']}/{V5_CALLABLE[sid]}/{sid}/ERROR/{sid}"



def _v5_call_inputs(wildcards):
    sid, seq = wildcards.sample_id, wildcards.seq_id
    if sid in V5_UNI_SAMPLES:
        bam = f"{V5_UNI['bam_dir']}/{sid}.mkdp.dup.bam"
        g = V5_UNI['germline_vcf']
    else:
        bam = f'{OUTDIR}/dupcaller/{seq}/{sid}.mkdp.dup.bam'
        g = get_sample_germline_vcf(wildcards)
    return dict(bam=bam, bai=bam + '.bai', germline_vcf=g, germline_vcf_tbi=g + '.tbi')  # reference: per caller


def _strategy_call_inputs(wildcards):
    s = _strat_of_dir(wildcards.calls_dir)
    sid = wildcards.sample_id
    d = _v5_call_inputs(wildcards)  # bam/bai, germline VCF (reference B for uni_ws samples)
    d['ref'], d['h5'] = dupcaller_ref(s['caller'], sid in V5_UNI_SAMPLES)  # this caller version's indexed copy
    d = {k: ancient(v) for k, v in d.items()}  # upstream pipeline products never trigger a re-call
    for kind, key in (('snv', 'snv_mask'), ('indel', 'indel_mask')):
        m = _strat_mask(s, sid, kind)
        if m:
            d[key], d[key + '_tbi'] = m, m + '.tbi'
    e = _strat_error_prefix(s, sid)
    if e:
        d['error_profile'] = ancient(e + '.amp.tn.txt')
    return d



def _strat_call_param(key):
    return lambda wildcards: _strat_of_dir(wildcards.calls_dir)[key]



def _strategy_call_options(wildcards, input):
    s = _strat_of_dir(wildcards.calls_dir)
    o = []
    if 'snv_mask' in input.keys():
        o.append(f'-m {os.path.abspath(input.snv_mask)}')
    if 'indel_mask' in input.keys():
        o.append(f'-id {os.path.abspath(input.indel_mask)}')
    if s['rescue']:
        o.append('--rescue')
    e = _strat_error_prefix(s, wildcards.sample_id)
    if e:
        o.append(f'-E {os.path.abspath(e)}')
    return ' '.join(o)



def _strategy_caller_env(wildcards):
    # conda env of the DupCaller version this calls_dir's strategy uses (callable conda: snakemake >= 8)
    return '../envs/' + DUPCALLER_CALLERS[_strat_of_dir(wildcards.calls_dir)['caller']]['env']



wildcard_constraints:
    strategy=_STRAT_ALT(STRATEGIES) or 'NO_STRATEGY',



rule strategy_call:
    # DupCaller v5 call of one library for the strategy owning calls_dir; same command as the pon2r array
    # (results/dupcaller_v5_pon2r/call.sbatch) / rule dupcaller_v5_call, options from the strategy config
    input:
        unpack(_strategy_call_inputs),
    output:
        stats=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/{sample_id}_stats.txt',
        coverage=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/{sample_id}_coverage.bed.gz',
        coverage_tbi=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/{sample_id}_coverage.bed.gz.tbi',
        sbs=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/SBS/{sample_id}_sbs.vcf',
        trinuc=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/SBS/{sample_id}_trinuc_by_duplex_group.txt',
        indel=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/INDEL/{sample_id}_indel.vcf',
        # filtered rows (--rescue labels live here); read by fig_shared_strat
        sbs_fail=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/SBS/{sample_id}_sbs_fail.vcf',
        indel_fail=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/INDEL/{sample_id}_indel_fail.vcf',
    log:
        OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}_call.log',
    wildcard_constraints:
        calls_dir=_STRAT_ALT(STRATEGY_CALLERS) or 'NO_STRATEGY',
        seq_id='[^/]+',
        sample_id='[^/]+',
    threads: lambda wildcards: _strat_of_dir(wildcards.calls_dir)['threads']
    resources:
        mem_mb=lambda wildcards: _strat_of_dir(wildcards.calls_dir)['call_mem_mb'],
        runtime=lambda wildcards, attempt: 1440 * attempt,
    params:
        out_abs=lambda wildcards: os.path.abspath(f'{OUTDIR}/{wildcards.calls_dir}/{wildcards.seq_id}/{wildcards.sample_id}'),
        bam_abs=lambda wildcards, input: os.path.abspath(input.bam),
        ref_abs=lambda wildcards, input: os.path.abspath(input.ref),
        g_abs=lambda wildcards, input: os.path.abspath(input.germline_vcf),
        options=_strategy_call_options,
        regions=_strat_call_param('regions'),
        maxaf=_strat_call_param('maxaf'),
        flags=_strat_call_param('flags'),
    conda:
        _strategy_caller_env
    shell:
        """
        export PYTHONUNBUFFERED=1
        "$CONDA_PREFIX"/bin/DupCaller.py call -b {params.bam_abs} -f {params.ref_abs} -o {params.out_abs} \
          -p {threads} -r {params.regions} -maf {params.maxaf} -g {params.g_abs} {params.options} \
          --seed 1 {params.flags} > {log} 2>&1
        """



rule strategy_estimate:
    # call's _stats.txt is not an input: estimate appends to it
    input:
        ref=lambda wildcards: ancient(dupcaller_ref(_strat_of_dir(wildcards.calls_dir)['caller'],
                                                    wildcards.sample_id in V5_UNI_SAMPLES)[0]),
        coverage=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/{sample_id}_coverage.bed.gz',
        sbs=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/SBS/{sample_id}_sbs.vcf',
        indel=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/INDEL/{sample_id}_indel.vcf',
    output:
        sbs_burden=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/SBS/{sample_id}_sbs_burden.txt',
        sbs_96=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/SBS/{sample_id}_sbs_96_corrected.txt',
        indel_burden=OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}/INDEL/{sample_id}_indel_burden.txt',
    log:
        OUTDIR + '/{calls_dir}/{seq_id}/{sample_id}_estimate.log',
    wildcard_constraints:
        calls_dir=_STRAT_ALT(STRATEGY_CALLERS) or 'NO_STRATEGY',
        seq_id='[^/]+',
        sample_id='[^/]+',
    threads: 4
    resources:
        mem_mb=32000,
        runtime=240,
    params:
        out_abs=lambda wildcards: os.path.abspath(f'{OUTDIR}/{wildcards.calls_dir}/{wildcards.seq_id}/{wildcards.sample_id}'),
        ref_abs=lambda wildcards, input: os.path.abspath(input.ref),
        regions=_strat_call_param('regions'),
    conda:
        _strategy_caller_env
    shell:
        """
        export PYTHONUNBUFFERED=1
        "$CONDA_PREFIX"/bin/DupCaller.py estimate -i {params.out_abs} -f {params.ref_abs} -r {params.regions} > {log} 2>&1
        """



rule strategy_covcache:
    # per-base SNV ((A+T+C+G)/3) and indel (sum of 16 columns) duplex coverage, nuclear TAIR10 coordinates (uni
    # libraries lifted from reference B), for the recurrence denominator and the region helpers
    input:
        coverage=lambda wildcards: f'{OUTDIR}/{wildcards.calls_dir}/{V5_CALLABLE[wildcards.sample_id]}/'
                                   f'{wildcards.sample_id}/{wildcards.sample_id}_coverage.bed.gz',
        fai=ancient(STRAT_FASTA_FAI),
        chain=lambda wildcards: ancient(V5_UNI['chain']) if wildcards.sample_id in V5_UNI_SAMPLES else [],
    output:
        OUTDIR + '/{calls_dir}/covcache/{sample_id}.npz',
    log:
        OUTDIR + '/{calls_dir}/covcache/{sample_id}.log',
    wildcard_constraints:
        calls_dir=_STRAT_ALT(STRATEGY_CALLERS) or 'NO_STRATEGY',
        sample_id='[^/]+',
    threads: 1
    resources:
        mem_mb=16000,
        runtime=60,
    conda:
        '../envs/py_tables.yml'
    shell:
        'python workflow/scripts/dupcaller_strategy_covcache.py {input.coverage} {input.fai} {output} {input.chain} > {log} 2>&1'



def _strat_lib_dir(s, sid):
    return f"{OUTDIR}/{s['calls_dir']}/{V5_CALLABLE[sid]}/{sid}"



def _strat_out(s, sid, suffix):
    return f"{OUTDIR}/dupcaller/{V5_CALLABLE[sid]}/{s['name']}/{s['compartment']}/{sid}/{suffix}"



_STRAT_LIB_FILES = ['{sid}_snv.vcf', '{sid}_snv_pass.vcf', '{sid}_indel.vcf', '{sid}_indel_pass.vcf',
                    '{sid}_sbs_burden.txt', '{sid}_indel_burden.txt', 'trinuc_mut_counts.csv']



def _strat_finalize_outputs(s):
    return [_strat_out(s, sid, f.format(sid=sid)) for sid in s['sample_map'] for f in _STRAT_LIB_FILES]



for _name, _s in STRATEGIES.items():

    _recur_out = ([f'{STRAT_RECUR_PREFIX}alleles_{_name}.tsv', f'{STRAT_RECUR_PREFIX}mask_{_name}_snv.bed',
                   f'{STRAT_RECUR_PREFIX}mask_{_name}_indel.bed',
                   f'{STRAT_RECUR_PREFIX}mask_{_name}_denominator_removed.tsv']
                  if _s['recurrence'] == 'posthoc' else [])

    rule:
        # call + estimate output of every library -> results/dupcaller/{seq_id}/<strategy>/nuclear/{sid}/
        name: f'strategy_finalize_{_name}'
        input:
            sbs=[f'{_strat_lib_dir(_s, sid)}/SBS/{sid}_sbs.vcf' for sid in _s['sample_map']],
            sbs_burden=[f'{_strat_lib_dir(_s, sid)}/SBS/{sid}_sbs_burden.txt' for sid in _s['sample_map']],
            trinuc=[f'{_strat_lib_dir(_s, sid)}/SBS/{sid}_trinuc_by_duplex_group.txt' for sid in _s['sample_map']],
            indel=[f'{_strat_lib_dir(_s, sid)}/INDEL/{sid}_indel.vcf' for sid in _s['sample_map']],
            indel_burden=[f'{_strat_lib_dir(_s, sid)}/INDEL/{sid}_indel_burden.txt' for sid in _s['sample_map']],
            covcache=[f"{OUTDIR}/{_s['calls_dir']}/covcache/{sid}.npz" for sid in _s['sample_map']]
            if _s['recurrence'] == 'posthoc' else [],
            trinuc_freq=STRAT_TRINUC,
        output:
            libs=_strat_finalize_outputs(_s),
            recur=_recur_out,
            summary=f'{OUTDIR}/dupcaller_strategies/{_name}/finalize_summary.tsv',
        log:
            f'{OUTDIR}/dupcaller_strategies/{_name}/finalize.log',
        localrule: True
        threads: 1
        resources:
            mem_mb=16000,
            runtime=60,
        params:
            strategy=_name,
            libraries=[dict(sample_id=sid, seq_id=seq, plant=_strat_plant(sid), src_dir=_strat_lib_dir(_s, sid),
                            covcache=f"{OUTDIR}/{_s['calls_dir']}/covcache/{sid}.npz", lift=sid in V5_UNI_SAMPLES)
                       for sid, seq in _s['sample_map'].items()],
            recurrence=_s['recurrence'] or '',
            unique=_s['unique'] or '',
            contigs=_s['contigs'],
            compartment=_s['compartment'],
            out_root=f'{OUTDIR}/dupcaller',
            recur_prefix=STRAT_RECUR_PREFIX,
            chain=V5_UNI.get('chain', ''),
            trinuc_freq=STRAT_TRINUC,
            summary=f'{OUTDIR}/dupcaller_strategies/{_name}/finalize_summary.tsv',
        conda:
            '../envs/py_tables.yml'
        script:
            '../scripts/dupcaller_strategy_finalize.py'

    if _s['recurrence'] == 'recall':
        _base = STRATEGIES[_s['recurrence_from']]
        _plants = sorted({_strat_plant(sid) for sid in _s['sample_map']})
        _uni_plants = sorted({_strat_plant(sid) for sid in _s['sample_map'] if sid in V5_UNI_SAMPLES})
        _rdir = f'{OUTDIR}/dupcaller_strategies/{_name}/recall_masks'
        # base masks = this strategy's snv_mask / indel_mask templates (TAIR10 + uni)
        _base_masks = {}
        for sid in _s['sample_map']:
            for kind in ('snv', 'indel'):
                tpl = _s[f'{kind}_mask']
                if sid in V5_UNI_SAMPLES and tpl:
                    tpl = _s[f'uni_{kind}_mask'] or os.path.join(os.path.dirname(tpl), 'uniWs4', os.path.basename(tpl))
                if tpl:
                    _base_masks[(('uniWs4/' if sid in V5_UNI_SAMPLES else '') + _strat_plant(sid), kind)] = \
                        tpl.format(plant=_strat_plant(sid))

        rule:
            # recurrent alleles (PASS in >= 2 plants of recurrence_from's calls) added by position to each plant's
            # -m / -id BED (SNV: recurrent SNV positions; indel: + recurrent indel REF spans); uni plants get the
            # positions lifted TAIR10 -> reference B
            name: f'strategy_recall_masks_{_name}'
            input:
                sbs=[f'{_strat_lib_dir(_base, sid)}/SBS/{sid}_sbs.vcf' for sid in _base['sample_map']],
                indel=[f'{_strat_lib_dir(_base, sid)}/INDEL/{sid}_indel.vcf' for sid in _base['sample_map']],
                base_masks=sorted(set(_base_masks.values())),
            output:
                [f'{_rdir}/{p}_{k}.bed.gz{t}' for p in _plants for k in ('snv', 'indel') for t in ('', '.tbi')],
                [f'{_rdir}/uniWs4/{p}_{k}.bed.gz{t}' for p in _uni_plants for k in ('snv', 'indel') for t in ('', '.tbi')],
                alleles=f'{_rdir}/recurrent_alleles.tsv',
            log:
                f'{_rdir}/recall_masks.log',
            threads: 1
            resources:
                mem_mb=16000,
                runtime=60,
            params:
                libraries=[dict(sample_id=sid, plant=_strat_plant(sid), src_dir=_strat_lib_dir(_base, sid),
                                lift=sid in V5_UNI_SAMPLES) for sid in _base['sample_map']],
                base_masks={f'{k[0]}|{k[1]}': v for k, v in _base_masks.items()},
                out_dir=_rdir,
                chain=V5_UNI.get('chain', ''),
            conda:
                '../envs/dupcaller_newinstall.yml'
            script:
                '../scripts/dupcaller_strategy_recall_masks.py'



rule strategy_coverage_bed:
    # 2-column duplex coverage (SNV = (A+T+C+G)/3, indel = sum of the 16 indel columns) for coverage_samples
    # (Fig 1 coverage panel), in the strat dir
    input:
        lambda wildcards: f"{_strat_lib_dir(STRATEGIES[wildcards.strategy], wildcards.sample_id)}/"
                          f"{wildcards.sample_id}_coverage.bed.gz",
    output:
        bed=OUTDIR + '/dupcaller/{seq_id}/{strategy}/nuclear/{sample_id}/{sample_id}_coverage.bed.gz',
        tbi=OUTDIR + '/dupcaller/{seq_id}/{strategy}/nuclear/{sample_id}/{sample_id}_coverage.bed.gz.tbi',
    log:
        OUTDIR + '/dupcaller_strategies/{strategy}/coverage_bed_{seq_id}_{sample_id}.log',
    wildcard_constraints:
        seq_id='[^/]+',
        sample_id='[^/]+',
    threads: 1
    resources:
        mem_mb=4000,
        runtime=120,
    conda:
        '../envs/dupcaller_newinstall.yml'
    shell:
        r"""
        zcat {input} | awk -F'\t' 'BEGIN{{OFS="\t"}} {{s = ($4 + $5 + $6 + $7) / 3; d = 0;
                                     for (i = 8; i <= 23; i++) d += $i; printf "%s\t%s\t%s\t%.6g\t%.6g\n", $1, $2, $3, s, d}}' \
          | bgzip > {output.bed} 2> {log} && tabix -p bed {output.bed} 2>> {log}
        """



# ---- per-strategy helper tables for the figures (replace logs/*helpers*.sh) ------------------------------------------
def _strat_helpers(s):
    return s['helpers'] or {}



for _name, _s in STRATEGIES.items():
    _h = _strat_helpers(_s)
    _cov = {sid: f"{OUTDIR}/{_s['calls_dir']}/covcache/{sid}.npz" for sid in _s['sample_map']}
    _pass = {sid: _strat_out(_s, sid, f'{sid}_snv_pass.vcf') for sid in _s['sample_map']}
    _recur_bed = [f'{STRAT_RECUR_PREFIX}mask_{_name}_snv.bed'] if _s['recurrence'] == 'posthoc' else []

    if _h.get('region_burden'):
        _rb = _h['region_burden']
        _rb_sids = [x for x in (_s['sample_map'] if _rb.get('samples', 'all') == 'all' else _rb['samples'])
                    if x in _s['sample_map']]  # libraries the strategy does not call are skipped

        rule:
            # {sid}_sbs_burden_re_estimate_<region>.txt in the strat dir + unique-site counts per region
            name: f'strategy_region_burden_{_name}'
            input:
                passvcf=[_pass[s] for s in _rb_sids],
                snv=[_strat_out(_s, s, f'{s}_snv.vcf') for s in _rb_sids],
                cov=[_cov[s] for s in _rb_sids],
                beds=[f'{OUTDIR}/annotation/regions/{r}.bed.gz' for r in _rb['regions']],
                recur=_recur_bed,
            output:
                [_strat_out(_s, s, f'{s}_sbs_burden_re_estimate_{r}.txt') for s in _rb_sids for r in _rb['regions']],
                counts=f'{STRAT_TABLES}/unique_site_counts_{_name}.tsv',
            log:
                f'{OUTDIR}/dupcaller_strategies/{_name}/region_burden.log',
            threads: 1
            resources:
                mem_mb=16000,
                runtime=120,
            params:
                sids=' '.join(_rb_sids),
                regions=','.join(_rb['regions']),
                unique='1' if _s['unique'] else '0',
                covcache=f"{OUTDIR}/{_s['calls_dir']}/covcache",
                strategy=_name,
            conda:
                '../envs/py_tables.yml'
            shell:
                'COVCACHE={params.covcache} REGIONS={params.regions} UNIQUE={params.unique} '
                'REGION_DIR=' + OUTDIR + '/annotation/regions '
                'RECUR_BED="{input.recur}" COUNTS_OUT={output.counts} '
                'python workflow/scripts/strategy_region_burden.py {params.strategy} {params.sids} > {log} 2>&1'

    for _tag, _sids in (_h.get('region_oe') or {}).items():
        _sids = [x for x in _sids if x in _s['sample_map']]
        _suffix = '' if _tag in ('', 'default') else f'_{_tag}'

        rule:
            # observed / expected SNVs per genic / intergenic / TE region (trinucleotide-composition expected)
            name: f'strategy_region_oe_{_name}{_suffix}'
            input:
                passvcf=[_pass[s] for s in _sids],
                cov=[_cov[s] for s in _sids],
                recur=_recur_bed,
                beds=[f'{OUTDIR}/annotation/regions/{r}.bed.gz' for r in ('genic', 'intergenic', 'TE')],
            output:
                f'{STRAT_TABLES}/region_oe_{_name}{_suffix}.tsv',
            log:
                f'{OUTDIR}/dupcaller_strategies/{_name}/region_oe{_suffix}.log',
            threads: 1
            resources:
                mem_mb=16000,
                runtime=120,
            params:
                sids=' '.join(_sids),
                tag=_suffix[1:],
                covcache=f"{OUTDIR}/{_s['calls_dir']}/covcache",
                strategy=_name,
            conda:
                '../envs/py_tables.yml'
            shell:
                'COVCACHE={params.covcache} RECUR_BED="{input.recur}" OE_OUT={output} '
                'REGION_DIR=' + OUTDIR + '/annotation/regions '
                'python workflow/scripts/strategy_region_oe.py {params.strategy} {params.sids} > {log} 2>&1'


_CB = config.get('callable_bed') or {}
_CB_GENOTYPE, _CB_TISSUE = _CB.get('genotype', 'Col-0 26'), _CB.get('tissue', 'leaf')

for _name, _s in STRATEGIES.items():
    if _name not in _FIG_NAMES:
        continue
    _cb_sids = sorted(sid for sid in _s['sample_map']
                      if V5_META[sid]['genotype'] == _CB_GENOTYPE and V5_META[sid]['tissue'] == _CB_TISSUE)
    if not _cb_sids:
        continue
    _cb_recur = ([f'{STRAT_RECUR_PREFIX}mask_{_name}_snv.bed', f'{STRAT_RECUR_PREFIX}mask_{_name}_indel.bed']
                 if _s['recurrence'] == 'posthoc' else [])

    rule:
        # positions covered (duplex coverage > 0) in >= half of the plants (a plant = any of its libraries),
        # minus the strategy's post-hoc recurrence mask (workflow/scripts/strategy_callable_bed.py)
        name: f'strategy_callable_bed_{_name}'
        input:
            covcache=[f"{OUTDIR}/{_s['calls_dir']}/covcache/{sid}.npz" for sid in _cb_sids],
            recur=_cb_recur,
        output:
            snv=f'{OUTDIR}/callable/{_name}_snv_callable.bed',
            indel=f'{OUTDIR}/callable/{_name}_indel_callable.bed',
            summary=f'{OUTDIR}/callable/{_name}_callable_summary.tsv',
        log:
            f'{OUTDIR}/dupcaller_strategies/{_name}/callable_bed.log',
        localrule: True
        threads: 1
        resources:
            mem_mb=16000,
            runtime=60,
        params:
            libraries=[dict(sample_id=sid, plant=_strat_plant(sid),
                            covcache=f"{OUTDIR}/{_s['calls_dir']}/covcache/{sid}.npz") for sid in _cb_sids],
            contigs=_s['contigs'],
            recur_snv=_cb_recur[0] if _cb_recur else '',
            recur_indel=_cb_recur[1] if _cb_recur else '',
        conda:
            '../envs/py_tables.yml'
        script:
            '../scripts/strategy_callable_bed.py'
