# Reference indexes: bwa index of TAIR10 and the DupCaller index (h5 files) of each DupCaller version's reference copy.


# Indexed reference copies for every DupCaller version in config dupcaller_callers. Each version's `index` writes
# h5 files next to the fasta in its own schema, so each version indexes its own copy under OUTDIR/{ref_dir}/:
#   ref/<TAIR10 fasta>          the config reference
#   ref_uniWs4/<B fasta>        uni-1D/+ reference B (dupcaller_v5.uni_ws.fasta), only if some strategy needs it
# + repeats.tsv (PERF STR annotation, unit 2-10 bp, >= 2 copies, as in the DupCaller README) and 5 h5 files.
# Adding a DupCaller version = a workflow/envs/<env>.yml + a dupcaller_callers entry (env, ref_dir, default flags).
# Rules: dupcaller_ref_{copy,perf,index}_<caller>_<ref|ref_uniWs4>. Helper: dupcaller_ref(caller, uni) -> fasta, h5.

DUPCALLER_CALLERS = config['dupcaller_callers']

_ref_dirs = [c['ref_dir'] for c in DUPCALLER_CALLERS.values()]

if len(set(_ref_dirs)) != len(_ref_dirs):
    raise ValueError('dupcaller_callers: every caller needs its own ref_dir (index schemas differ between versions)')

_DCREF_SOURCES = {'ref': config['reference']['fasta']}

_uni_fasta = ((config.get('dupcaller_v5') or {}).get('uni_ws') or {}).get('fasta')

if _uni_fasta:
    _DCREF_SOURCES['ref_uniWs4'] = _uni_fasta

_DCREF_H5 = ['ref', 'tn', 'hp', 'str', 'dbs']



def dupcaller_ref(caller, uni=False):
    """(fasta, [h5 files]) of `caller`'s indexed reference copy; uni = reference B for uni-1D/+ libraries"""
    kind = 'ref_uniWs4' if uni else 'ref'
    if kind not in _DCREF_SOURCES:
        raise ValueError('reference B requested but dupcaller_v5.uni_ws.fasta is not set')
    fa = f"{OUTDIR}/{DUPCALLER_CALLERS[caller]['ref_dir']}/{kind}/{os.path.basename(_DCREF_SOURCES[kind])}"
    return fa, [f'{fa}.{s}.h5' for s in _DCREF_H5]



for _caller, _c in DUPCALLER_CALLERS.items():
    for _kind, _src in _DCREF_SOURCES.items():
        _fa, _h5 = dupcaller_ref(_caller, _kind != 'ref')
        _dir = os.path.dirname(_fa)
        _env = '../envs/' + _c['env']

        rule:
            name: f'dupcaller_ref_copy_{_caller}_{_kind}'
            input:
                fasta=ancient(_src),
            output:
                fasta=_fa,
                fai=_fa + '.fai',
            log:
                _dir + '/ref_copy.log',
            conda:
                _env
            shell:
                'cp {input.fasta} {output.fasta} && samtools faidx {output.fasta} > {log} 2>&1'

        rule:
            name: f'dupcaller_ref_perf_{_caller}_{_kind}'
            input:
                fasta=_fa,
            output:
                tsv=_dir + '/repeats.tsv',
            log:
                _dir + '/perf.log',
            resources:
                mem_mb=16000,
                runtime=120,
            conda:
                _env
            shell:
                'PERF -m 2 -M 10 -u 2 -i {input.fasta} -o {output.tsv} > {log} 2>&1'

        rule:
            name: f'dupcaller_ref_index_{_caller}_{_kind}'
            input:
                fasta=_fa,
                fai=_fa + '.fai',
                tsv=_dir + '/repeats.tsv',
            output:
                _h5,
            log:
                _dir + '/index.log',
            resources:
                mem_mb=32000,
                runtime=240,
            conda:
                _env
            shell:
                '"$CONDA_PREFIX"/bin/DupCaller.py index -f {input.fasta} -rt {input.tsv} > {log} 2>&1'


###############
### Mapping ###
###############

## Performs mapping step with bwa, removing unmappable and ambiguously mapped reads
## Removes PCR duplicates or marks PCR read bundles if neat or filt sample

rule bwa_index:
    # Creates index database for the reference genome.
    input:
        ref_genome = config['reference']['fasta']
    output:
        expand(config['reference']['fasta'] + ".{suffix}", suffix=['amb', 'ann', 'bwt', 'pac', 'sa'])
    conda:
        "../envs/mapping.yml"
    shell:
        """
        bwa index {input.ref_genome}
        """
