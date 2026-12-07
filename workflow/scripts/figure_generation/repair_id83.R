if (!is.null(snakemake@input$bsgenome_lib)) .libPaths(c(dirname(snakemake@input$bsgenome_lib), .libPaths()))  # forged TAIR10 BSgenome (rule bsgenome_tair10)
suppressMessages({
  # Bioconductor first so tidyverse's verbs win
  library(MutationalPatterns)
  library(BSgenome.Athaliana.TAIR.TAIR10)
  library(tidyverse)
})

source(file.path(snakemake@scriptdir, 'palette.R'))
source(file.path(snakemake@scriptdir, 'strip_lines.R'))
source(file.path(snakemake@scriptdir, 'id83_helpers.R'))

# ID83 indel rate per group -- the one ID83 panel script (id83_helpers.R), used by Supp Fig 1B
# (WT leaf SD vs LD), 3B (tissues), 4A (repair genotypes; msh2 row kept by the composite) and 5D (autoimmune).
# Every library of a group is pooled (count = sites of each library's *_indel_pass.vcf summed; bp = summed
# 'Duplex coverage'); rate = count / bp. Was two scripts with different palettes / strips, and Supp Fig 1B used one
# library per plant (highest input; col_0_1-8 -> KVKCS001D).
# params:
#   group_col     sample-sheet column that defines the rows (default 'genotype')
#   groups        row order (default WT / atm / csa / msh2)
#   group_labels  named plotmath labels (default WT plain, mutants italic)
#   row_colors    'genotype' (repair_genotype_colors, default) | 'tissue' (tissue_colors_fig2) | 'day_length'
#   cosine_note   TRUE: '; cos vs <first group> = x' on the other rows (ID83 cosine on relative contributions)
#   shared_y, width, height
# Inputs: $indel_vcf (or $indel), $indel_burden, $sample_meta. Outputs: $png, $pdf, $rds, $tsv (group column named
# 'genotype' for figure_constants).

prm <- tryCatch(snakemake@params, error = function(e) list())
group_col <- if (is.null(prm$group_col)) 'genotype' else prm$group_col
GROUPS <- if (is.null(prm$groups)) c('Col-0 26', 'atm', 'csa', 'msh2') else unlist(prm$groups)
LABELS <- if (is.null(prm$group_labels))
  c('Col-0 26' = '"WT"', atm = 'italic("atm")', csa = 'italic("csa1")', msh2 = 'italic("msh2")') else unlist(prm$group_labels)
ROW_COLS <- switch(if (is.null(prm$row_colors)) 'genotype' else prm$row_colors,
                   genotype = repair_genotype_colors, tissue = tissue_colors_fig2, day_length = day_length_colors)
stopifnot(all(GROUPS %in% names(LABELS)), all(GROUPS %in% names(ROW_COLS)))

meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE)
sample_group <- setNames(str_trim(meta[[group_col]]), meta$sample_id)
vcfs <- if (!is.null(snakemake@input$indel_vcf)) snakemake@input$indel_vcf else snakemake@input$indel
stopifnot(all(sample_group[basename(dirname(vcfs))] %in% GROUPS))

long <- id83_long(unlist(vcfs), sample_group, unlist(snakemake@input$indel_burden))

note <- NULL
if (isTRUE(prm$cosine_note)) {
  rel <- long %>% group_by(group) %>% mutate(rel = n / sum(n)) %>% ungroup() %>% arrange(category)
  ref <- rel$rel[rel$group == GROUPS[1]]
  cosv <- map_dbl(GROUPS, function(g) { v <- rel$rel[rel$group == g]; sum(v * ref) / sqrt(sum(v^2) * sum(ref^2)) })
  note <- setNames(c('', sprintf('\ncos vs %s = %.2f', GROUPS[1], cosv[-1])), GROUPS)
  print(tibble(group = GROUPS, cosine_vs_first = cosv))
}

write_tsv(long %>% dplyr::rename(genotype = group) %>% arrange(factor(genotype, levels = GROUPS), category), snakemake@output$tsv)

p <- id83_plot(long, GROUPS, LABELS, row_colors = ROW_COLS, italic_rows = TRUE, shared_y = isTRUE(prm$shared_y),
               row_note = note)

fig_w <- if (is.null(prm$width)) 12 else prm$width; fig_h <- if (is.null(prm$height)) 1.2 + 1.3 * length(GROUPS) else prm$height
ggsave(snakemake@output$png, p, width = fig_w, height = fig_h, dpi = 300)
ggsave(snakemake@output$pdf, p, width = fig_w, height = fig_h, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
