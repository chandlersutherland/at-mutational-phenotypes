#!/usr/bin/env bash
# Scan of nuclear PASS SNV / indel calls in all libraries for overlap with NLR gene spans (Araport11 protein-coding
# spans, $GENES_BED, of the 132 genes in $NLR_BED; _1 = hvNLR). Pure awk. Counts PASS rows per site = duplex
# molecules. Run from the repository root (rule fig_table_nlr_scan):
#   STRAT=<strategy> NLR_BED=... GENES_BED=... bash workflow/scripts/figure_tables/scan_nlr_mutations.sh > out.tsv
set -euo pipefail
STRAT=${STRAT:-nn_vcf_mask_compartment}
NLR_BED=${NLR_BED:?NLR_BED (resources/nlr/all_NLR.bed) required}
GENES=${GENES_BED:?GENES_BED (rule gene_annotation pc_genes_nuclear_sorted.bed) required}

spans=$(mktemp)
trap 'rm -f "$spans"' EXIT
awk 'NR==FNR { if (FNR > 1) { id = $4; cls = (id ~ /_1$/) ? "hvNLR" : "non-hv"; sub(/_[01]$/, "", id); c[id] = cls }; next }
     ($4 in c) { print $1, $2 + 1, $3, $4, c[$4] }' OFS='\t' "$NLR_BED" "$GENES" > "$spans"

printf 'sample_id\ttype\tchrom\tpos\tref\talt\tn_molecules\tgene\tclass\n'
for f in results/dupcaller/*/"$STRAT"/nuclear/*/*_snv.vcf \
         results/dupcaller/*/"$STRAT"/nuclear/*/*_indel.vcf; do
  sid=$(basename "$(dirname "$f")")
  type=$([[ $f == *_snv.vcf ]] && echo SNV || echo indel)
  awk -v sid="$sid" -v type="$type" -F'\t' 'BEGIN { OFS = "\t" }
    NR==FNR { n++; ch[n] = $1; s[n] = $2; e[n] = $3; g[n] = $4; cl[n] = $5; next }
    /^#/ || $7 != "PASS" { next }
    { k = $1 FS $2 FS $4 FS $5; m[k]++; endp[k] = $2 + (length($4) > 0 ? length($4) : 1) - 1 }
    END { for (k in m) { split(k, a, FS)
            for (i = 1; i <= n; i++) if (a[1] == ch[i] && endp[k] >= s[i] && a[2] <= e[i])
              print sid, type, a[1], a[2], a[3], a[4], m[k], g[i], cl[i] } }' "$spans" "$f"
done | sort -k8,8 -k1,1
