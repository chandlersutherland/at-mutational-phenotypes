# DupCaller shared inputs: the genome-wide panel-of-normals scans and their per-plant masks, the sample / panel
# selection and the uni-1D/+ reference-B settings (indexed reference copies per DupCaller version: reference.smk). Calling itself is done by named strategies in
# workflow/rules/calling.smk (config dupcaller_strategies), which take these masks as -m/-id.
#
# Config: dupcaller_v5 block (config/config.yaml):
#   samples / exclude / exclude_seq_ids   libraries that get masks (and the PoN panel, minus pon.exclude_individuals)
#   call_only_seq_ids                     runs (also in exclude_seq_ids) whose libraries get masks and can be called
#                                         by a strategy listing them in samples, but are not in any panel (pilot)
#   uni_ws                                uni-1D/+ reference-B BAMs / fasta / chain / germline VCF / exclude regions;
#                                         pon2_b_libraries = reference-B BAMs scanned for the B pon2 mask
#   pon                                   genome-wide PoN (pon_own run): duplicates skipped, per plant pooled
#   pon2                                  genome-wide platform-error PoN: duplicates + both mates, per library
#
# Layout (OUTDIR = results):
#   dupcaller_v5_pon_scan/{plants,merged.tsv.gz,masks_own|masks}/      pon (pon.include_own picks masks_own/)
#     .../uniWs4/{plants,merged.tsv.gz}, masks_own/uniWs4/{plant}_*   uni block scan (reference B) + lifted masks
#   dupcaller_v5_pon2_scan/{libraries,merged.tsv.gz,masks_own}/        pon2
#     .../uniWs4_gw/{libraries,merged.tsv.gz}, masks_own/uniWs4/{plant}_*   genome-wide reference-B pon2 + lifted masks
#   A mask = positions passed (>= scan_min_alt alt reads at >= scan_min_frac) by >= scan_min_plants panel members
#   (plants for pon, libraries for pon2), counting the plant's own (include_own) -> the same mask for every plant.
#
# Targets: dupcaller_v5_pon_scan_all, dupcaller_v5_pon2_all.

import os


V5 = config['dupcaller_v5']

V5_PON = V5['pon']



def _v5_sheet():
    """sample sheet minus dupcaller_v5.exclude_seq_ids (e.g. the shallow pilot run)"""
    return sample_table[~sample_table['seq_id'].isin(V5.get('exclude_seq_ids') or [])]



def _v5_samples():
    """sample_id -> seq_id for the samples to call ('all' or a list in config, minus exclude)."""
    sel = V5.get('samples', 'all')
    st = _v5_sheet()
    if sel != 'all':
        missing = set(sel) - set(st['sample_id'])
        if missing:
            raise ValueError(f'dupcaller_v5.samples not in the sample sheet: {sorted(missing)}')
        st = st[st['sample_id'].isin(sel)]
    st = st[~st['sample_id'].isin(V5.get('exclude', []) or [])]
    return dict(zip(st['sample_id'], st['seq_id']))



def _v5_pon_libraries():
    """panel libraries, sorted leaf first then sample_id, with a 'plant' column (sanitized individual). Plants come
    from the whole sample sheet, optionally restricted by pon.genotypes / pon.individuals / pon.exclude_individuals."""
    st = _v5_sheet()
    st = st.assign(plant=st['individual'].str.strip().map(sanitize_name))
    if V5_PON.get('genotypes'):
        st = st[st['genotype'].isin(V5_PON['genotypes'])]
    if V5_PON.get('individuals'):
        st = st[st['plant'].isin([sanitize_name(i) for i in V5_PON['individuals']])]
    st = st[~st['plant'].isin([sanitize_name(i) for i in V5_PON.get('exclude_individuals', []) or []])]
    return st.assign(not_leaf=st['tissue'] != 'leaf').sort_values(['plant', 'not_leaf', 'sample_id'])



def _v5_bam(r):
    return f'{OUTDIR}/dupcaller/{r.seq_id}/{r.sample_id}.mkdp.dup.bam'



def _v5_call_only():
    """sample_id -> seq_id of the dupcaller_v5.call_only_seq_ids libraries (e.g. the 2024 pilot): callable by a
    strategy that lists them in its samples, but never in samples: all, the PoN panels or the posthoc recurrence of the
    other strategies. They must also be in exclude_seq_ids, so that the panels (_v5_sheet) leave them out."""
    co = V5.get('call_only_seq_ids') or []
    not_excluded = set(co) - set(V5.get('exclude_seq_ids') or [])
    if not_excluded:
        raise ValueError(f'dupcaller_v5.call_only_seq_ids must also be in exclude_seq_ids: {sorted(not_excluded)}')
    st = sample_table[sample_table['seq_id'].isin(co) & ~sample_table['sample_id'].isin(V5.get('exclude', []) or [])]
    return dict(zip(st['sample_id'], st['seq_id']))



V5_SAMPLES = _v5_samples()

# every library a strategy may call: samples: all (V5_SAMPLES) + call-only libraries named explicitly by a strategy
V5_CALLABLE = {**V5_SAMPLES, **_v5_call_only()}

_V5_PON_LIBS = _v5_pon_libraries()

# post-hoc PoN (dupcaller_v5_pon_sites): plant -> (sample_id, BAM), one library per plant (leaf preferred)
V5_PON_PANEL = {r.plant: (r.sample_id, _v5_bam(r)) for r in _V5_PON_LIBS.groupby('plant', sort=True).head(1).itertuples()}

# pon2 scan: library (sample_id) -> (plant, BAM); every library is its own panel member, also within one plant
V5_PON_LIB_BAMS = {r.sample_id: (r.plant, _v5_bam(r)) for r in _V5_PON_LIBS.sort_values('sample_id').itertuples()}

if len(V5_PON_PANEL) <= V5_PON['min_plants']:
    raise ValueError(f"dupcaller_v5 PoN panel has {len(V5_PON_PANEL)} plants; leave-own-plant-out needs > min_plants")

# sample_id -> plant / tissue, with the same plant naming as the panel keys
V5_META = {r.sample_id: dict(seq_id=r.seq_id, plant=sanitize_name(r.individual.strip()), tissue=r.tissue,
                             genotype=r.genotype)
           for r in sample_table.itertuples() if r.sample_id in V5_CALLABLE}

# one genome-wide PoN mask per callable plant; call-only plants get a mask from the panel's votes without voting
# (with include_own the mask is the same for every plant)
V5_MASK_PLANTS = sorted({m['plant'] for m in V5_META.values()})


# uni-1D/+ on reference B (dupcaller_v5.uni_ws): these samples are called on their remap to B (TAIR10 with the Chr1
# UNI block replaced by Ws-4) with B's germline VCF, and their PoN masks lifted to B plus exclude_regions
V5_UNI = V5.get('uni_ws') or {}

V5_UNI_SAMPLES = set(V5_UNI.get('samples') or []) & set(V5_SAMPLES)

# B-block PoN scan: uni plant -> its B BAMs (same scan as dupcaller_v5_pon_scan, over uni_ws.block_region only)
V5_UNI_PLANT_BAMS = {}

for _sid in sorted(V5_UNI_SAMPLES):
    V5_UNI_PLANT_BAMS.setdefault(V5_META[_sid]['plant'], []).append(f"{V5_UNI['bam_dir']}/{_sid}.mkdp.dup.bam")



# ---- pon2: platform-error noise mask (config dupcaller_v5.pon2; target dupcaller_v5_pon2_all) ----------------------
# Same panel plants as dupcaller_v5_pon_scan, but counting every read: duplicate-flagged reads included (--ns without
# DUP) and both mates of an overlapping pair counted (-x), since sequencing errors are made per read. Sequencing errors
# are also made per library, so each library is scanned and votes on its own (a plant with several tissues / technical
# replicates gives several votes) rather than pooled per plant. Merge and mask reuse the pon scripts with the pon2
# thresholds. Output under OUTDIR/dupcaller_v5_pon2_scan:
#   libraries/{lib}.tsv.gz       every non-reference allele with >= 2 alt reads in that library (chrom, pos, ref, alt,
#                                alt reads, depth)
#   merged.tsv.gz                alleles passing pon2.scan_min_alt / scan_min_frac in >= 1 library; n_plants = distinct
#                                plants, plants = 'plant|library=alt/depth' per passing library
#   masks_own/{plant}_{snv,indel}.bed.gz   (masks/ with include_own: false) positions passed by >= scan_min_plants
#                                libraries (counting the plant's own libraries with include_own), every contig listed
# Not included: the uni-1D/+ reference-B block scan (dupcaller_v5_uniws_scan) and mask stats.
V5_PON2 = V5.get('pon2') or {}

V5_PON2_DIR = OUTDIR + '/dupcaller_v5_pon2_scan'

V5_PON2_INCLUDE_OWN = V5_PON2.get('include_own', True)

V5_PON2_MASK_DIR = V5_PON2_DIR + ('/masks_own' if V5_PON2_INCLUDE_OWN else '/masks')


if V5_PON2:

    # reference-B pon2 (uni-1D/+ called on B): the same per-library scan genome-wide on uni_ws.pon2_b_libraries
    # (reference-B BAMs: Col-0 002A + the uni libraries; catches reads that leave the Chr1 UNI block on B), merged,
    # and added to each uni plant's pon2 mask lifted TAIR10 -> B (+ exclude_regions)
    V5_PON2_B_LIBS = {r.sample_id: sanitize_name(r.individual.strip()) for r in sample_table.itertuples()
                      if r.sample_id in (V5_UNI.get('pon2_b_libraries') or [])}
    V5_PON2_B_DIR = V5_PON2_DIR + '/uniWs4_gw'
    V5_UNI_PLANTS = sorted({V5_META[s]['plant'] for s in V5_UNI_SAMPLES})

    rule dupcaller_v5_pon2_all:
        input:
            V5_PON2_DIR + '/merged.tsv.gz',
            [f'{V5_PON2_MASK_DIR}/{p}_{k}' for p in V5_MASK_PLANTS for k in ['snv.bed.gz', 'indel.bed.gz']],
            [f'{V5_PON2_MASK_DIR}/uniWs4/{p}_{k}' for p in (V5_UNI_PLANTS if V5_PON2_B_LIBS else [])
             for k in ['snv.bed.gz', 'indel.bed.gz']],

    def _v5_pon2_scan_runtime(wildcards, attempt):
        # minutes: 12 min per GB of the library's BAM (finished single-library pon2 scans ran at 6-9 min/GB, ~10x the
        # duplicate-skipping pon scan), at least 8 h; doubled on retry. A BAM not yet on disk counts 80 GB.
        b = V5_PON_LIB_BAMS[wildcards.lib][1]
        gb = os.path.getsize(b) / 1e9 if os.path.exists(b) else 80
        return int(max(480, 12 * gb)) * attempt

    rule dupcaller_v5_pon2_scan:
        # genome-wide, one panel library: every non-reference allele with >= 2 alt reads (all reads incl. duplicates,
        # both mates of overlapping pairs, BQ >= pon2.scan_min_bq, MAPQ >= pon2.min_mapq). BAQ off.
        input:
            bam=lambda wildcards: V5_PON_LIB_BAMS[wildcards.lib][1],
            bai=lambda wildcards: V5_PON_LIB_BAMS[wildcards.lib][1] + '.bai',
            ref=config['reference']['fasta'],
            fai=config['reference']['fasta'] + '.fai',
        output:
            V5_PON2_DIR + '/libraries/{lib}.tsv.gz',
        log:
            V5_PON2_DIR + '/libraries/{lib}.log',
        wildcard_constraints:
            lib='[^/]+',
        threads: 1
        resources:
            mem_mb=4000,
            runtime=_v5_pon2_scan_runtime,
        params:
            min_bq=V5_PON2.get('scan_min_bq', 18),
            regions=('-r ' + ','.join(V5_PON2['scan_regions'])) if V5_PON2.get('scan_regions') else '',
            min_mapq=V5_PON2.get('min_mapq', 40),
        conda:
            '../envs/dupcaller_newinstall.yml'
        shell:
            r"""
            bcftools mpileup {params.regions} -f {input.ref} -a AD -B -x -d 1000000 -L 10000 -q {params.min_mapq} -Q {params.min_bq} \
              --ns UNMAP,SECONDARY,QCFAIL {input.bam} 2> {log} \
              | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' \
              | awk -F'\t' 'BEGIN{{OFS="\t"}} {{delete a; n = 0;
                             for (j = 5; j <= NF; j++) {{m = split($j, x, ","); if (m > n) n = m;
                                                         for (i = 1; i <= m; i++) a[i] += (x[i] == "." ? 0 : x[i])}}
                             d = 0; for (i = 1; i <= n; i++) d += a[i];
                             split($4, al, ",");
                             for (i = 2; i <= n; i++) if (al[i-1] != "<*>" && a[i] >= 2) print $1, $2, $3, al[i-1], a[i], d}}' \
              | bgzip > {output}
            """

    rule dupcaller_v5_pon2_scan_merge:
        input:
            tables=[f'{V5_PON2_DIR}/libraries/{lib}.tsv.gz' for lib in V5_PON_LIB_BAMS],
        output:
            sites=V5_PON2_DIR + '/merged.tsv.gz',
        log:
            V5_PON2_DIR + '/merged.log',
        threads: 1
        resources:
            mem_mb=16000,
            runtime=120,
        params:
            plants=list(V5_PON_LIB_BAMS),  # one panel member per library
            member_plants=[p for p, _ in V5_PON_LIB_BAMS.values()],
            pon=V5_PON2,
        conda:
            '../envs/dupcaller_newinstall.yml'
        script:
            '../scripts/dupcaller_v5_pon_scan_merge.py'

    rule dupcaller_v5_pon2_mask:
        # one mask pair per plant, shared by all its libraries
        input:
            sites=V5_PON2_DIR + '/merged.tsv.gz',
            fai=config['reference']['fasta'] + '.fai',
        output:
            snv=V5_PON2_MASK_DIR + '/{plant}_snv.bed.gz',
            snv_tbi=V5_PON2_MASK_DIR + '/{plant}_snv.bed.gz.tbi',
            indel=V5_PON2_MASK_DIR + '/{plant}_indel.bed.gz',
            indel_tbi=V5_PON2_MASK_DIR + '/{plant}_indel.bed.gz.tbi',
        log:
            V5_PON2_MASK_DIR + '/{plant}.log',
        wildcard_constraints:
            plant='[^/]+',
        threads: 1
        resources:
            mem_mb=16000,
            runtime=120,
        params:
            pon=V5_PON2,
            include_own=V5_PON2_INCLUDE_OWN,
        conda:
            '../envs/dupcaller_newinstall.yml'
        script:
            '../scripts/dupcaller_v5_pon_mask.py'

    use rule dupcaller_v5_pon2_scan as dupcaller_v5_pon2_scan_b with:
        input:
            bam=lambda wildcards: f"{V5_UNI['bam_dir']}/{wildcards.lib}.mkdp.dup.bam",
            bai=lambda wildcards: f"{V5_UNI['bam_dir']}/{wildcards.lib}.mkdp.dup.bam.bai",
            ref=V5_UNI.get('fasta', []),
            fai=V5_UNI.get('fasta', 'B.fa') + '.fai',
        output:
            V5_PON2_B_DIR + '/libraries/{lib}.tsv.gz',
        log:
            V5_PON2_B_DIR + '/libraries/{lib}.log',

    use rule dupcaller_v5_pon2_scan_merge as dupcaller_v5_pon2_scan_merge_b with:
        input:
            tables=[f'{V5_PON2_B_DIR}/libraries/{lib}.tsv.gz' for lib in V5_PON2_B_LIBS],
        output:
            sites=V5_PON2_B_DIR + '/merged.tsv.gz',
        log:
            V5_PON2_B_DIR + '/merged.log',
        params:
            plants=list(V5_PON2_B_LIBS),
            member_plants=list(V5_PON2_B_LIBS.values()),
            pon=V5_PON2,

    rule dupcaller_v5_pon2_uniws_mask:
        # uni plants on reference B: the plant's pon2 masks lifted TAIR10 -> B, plus the B-block scan's alleles (same
        # min_plants / own-plant rule as the genome-wide masks), plus uni_ws.exclude_regions in both masks
        input:
            snv=V5_PON2_MASK_DIR + '/{plant}_snv.bed.gz',
            indel=V5_PON2_MASK_DIR + '/{plant}_indel.bed.gz',
            b_sites=V5_PON2_B_DIR + '/merged.tsv.gz',
            chain=V5_UNI.get('chain', []),
            fai=ancient(V5_UNI.get('fasta', 'B.fa') + '.fai'),
        output:
            snv=V5_PON2_MASK_DIR + '/uniWs4/{plant}_snv.bed.gz',
            snv_tbi=V5_PON2_MASK_DIR + '/uniWs4/{plant}_snv.bed.gz.tbi',
            indel=V5_PON2_MASK_DIR + '/uniWs4/{plant}_indel.bed.gz',
            indel_tbi=V5_PON2_MASK_DIR + '/uniWs4/{plant}_indel.bed.gz.tbi',
        log:
            V5_PON2_MASK_DIR + '/uniWs4/{plant}.log',
        params:
            exclude_regions=V5_UNI.get('exclude_regions') or [],
            pon=V5_PON2,
            include_own=V5_PON2_INCLUDE_OWN,
        wildcard_constraints:
            plant='[^/]+',
        threads: 1
        resources:
            mem_mb=16000,
            runtime=120,
        conda:
            '../envs/dupcaller_newinstall.yml'
        script:
            '../scripts/dupcaller_v5_uniws_mask.py'

    # organelle pon2 (pon2.organelle_regions): the same per-library scan / merge / per-plant masks
    # over ChrM + ChrC only, in their own directory so the nuclear pon2 masks and calls are untouched. Masks list
    # every contig (empty placeholders off the organelles), for the organelle strategies (regions ChrM / ChrC).
    V5_PON2_ORG = V5_PON2.get('organelle_regions') or []
    V5_PON2_ORG_DIR = OUTDIR + '/dupcaller_v5_pon2_scan_organelle'
    V5_PON2_ORG_MASK_DIR = V5_PON2_ORG_DIR + ('/masks_own' if V5_PON2_INCLUDE_OWN else '/masks')

    if V5_PON2_ORG:

        rule dupcaller_v5_pon2_organelle_all:
            input:
                V5_PON2_ORG_DIR + '/merged.tsv.gz',
                [f'{V5_PON2_ORG_MASK_DIR}/{p}_{k}' for p in V5_MASK_PLANTS for k in ['snv.bed.gz', 'indel.bed.gz']],
            localrule: True

        use rule dupcaller_v5_pon2_scan as dupcaller_v5_pon2_organelle_scan with:
            output:
                V5_PON2_ORG_DIR + '/libraries/{lib}.tsv.gz',
            log:
                V5_PON2_ORG_DIR + '/libraries/{lib}.log',
            params:
                min_bq=V5_PON2.get('scan_min_bq', 18),
                regions='-r ' + ','.join(V5_PON2_ORG),
                min_mapq=V5_PON2.get('min_mapq', 40),

        use rule dupcaller_v5_pon2_scan_merge as dupcaller_v5_pon2_organelle_scan_merge with:
            input:
                tables=[f'{V5_PON2_ORG_DIR}/libraries/{lib}.tsv.gz' for lib in V5_PON_LIB_BAMS],
            output:
                sites=V5_PON2_ORG_DIR + '/merged.tsv.gz',
            log:
                V5_PON2_ORG_DIR + '/merged.log',
            params:
                plants=list(V5_PON_LIB_BAMS),
                member_plants=[p for p, _ in V5_PON_LIB_BAMS.values()],
                pon=V5_PON2,

        use rule dupcaller_v5_pon2_mask as dupcaller_v5_pon2_organelle_mask with:
            input:
                sites=V5_PON2_ORG_DIR + '/merged.tsv.gz',
                fai=config['reference']['fasta'] + '.fai',
            output:
                snv=V5_PON2_ORG_MASK_DIR + '/{plant}_snv.bed.gz',
                snv_tbi=V5_PON2_ORG_MASK_DIR + '/{plant}_snv.bed.gz.tbi',
                indel=V5_PON2_ORG_MASK_DIR + '/{plant}_indel.bed.gz',
                indel_tbi=V5_PON2_ORG_MASK_DIR + '/{plant}_indel.bed.gz.tbi',
            log:
                V5_PON2_ORG_MASK_DIR + '/{plant}.log',

