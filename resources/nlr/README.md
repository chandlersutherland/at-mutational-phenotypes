# Col-0 NLR annotation (fixed resource)

These three files are shipped as-is. The pipeline does not rebuild them: they come from an earlier project's NLR
population-genetics data (the "e14" project), which is not part of this repository.

| file | rows | used by | content |
|---|---|---|---|
| `all_NLR.bed` | 132 genes (+ track line) | `fig_table_nlr_scan` (Fig 4G mutation scan), `fig_table_s2` (Table S2 NLR flag) | Col-0 NLR genes, TAIR10 coordinates: chrom, start, end, `<gene>_<hv>`, strand. Suffix `_1` = highly variable (hv) NLR (30 genes), `_0` = non-hv. |
| `col0_nlr_class.tsv` | 132 genes | `fig_table_s2` (Table S2 NLR class) | gene_id, refined clade, NLR class (77 TNL / 51 CNL / 4 RNL), TIR / CC / RPW8 flags, hv flag, alignment QC columns |
| `col0_nlr_domains.bed` | 600 intervals | `fig5_nlr`, `fig5_uni_cov` (Fig 4G domain map, Supp Fig 5 uni coverage) | domain intervals in genome coordinates (CDS pieces): chrom, start, end, gene_id, domain (TIR / CC / NB-ARC / LRR), strand, class, domain start/end residue |

## Provenance
- `all_NLR.bed`: copied from `~/e14/data/all_NLR.bed` (dated 2022-08-30), identical bytes.
- `col0_nlr_class.tsv` and `col0_nlr_domains.bed`: written by `build_col0_nlr_domain_annotation.R` (copied here for the
  record; it needs the e14 files below and is not run by the pipeline). Inputs, all from the e14 pan-NLRome
  population-genetics directory, filtered to Col-0 (Ecotype `ATHALIANA`):
  - `Atha_NLRome_GeneTable.txt`: gene -> refined clade
  - `nlr_aa_annotation.csv`: per-clade majority-vote domain ranges (NB-ARC, LRR, TIR, CC) in codon-alignment columns
    of `clades/<clade>/popgenome/<clade>.pal2nal.fas`
  - `panl-nrlome-nlr-domains.tsv`: per-protein InterProScan hits (used only for RPW8 / RNL)
  
  Alignment columns are mapped to Col-0 residues, then to CDS nucleotides, then to the genome via the Araport11 `.1`
  transcript CDS. Class: TIR in clade -> TNL; RPW8 hit or known RNL (ADR1, ADR1-L1/L2, NRG1A/B) -> RNL; else CNL.

## Citations to confirm before release
- The pan-NLRome the clade and gene tables derive from (Van de Weyer et al. 2019, Cell).
- The refined clades and the highly-variable (hv) NLR calls (Prigozhin & Krasileva 2021, Plant Cell).
- The e14 project that produced these tables.
