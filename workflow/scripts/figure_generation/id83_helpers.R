# Shared ID83 indel-spectrum helpers (one implementation for every ID83 panel -- Supp Fig 1B,
# 3B, 4A, 5D). Source after palette.R and strip_lines.R; needs MutationalPatterns + BSgenome.Athaliana.TAIR.TAIR10.
#   id83_long(vcf_paths, sample_group, burden_paths) -> one row per group x ID83 category: n (sites from each
#     library's *_indel_pass.vcf, pooled over the group's libraries), bp (pooled 'Duplex coverage' of the
#     libraries' *_indel_burden.txt), rate = n / bp.
#   id83_plot(long, groups, group_labels, row_colors, italic_rows, shared_y, row_note, axis_pt) -> ggplot:
#     COSMIC ID83 bars (x = homopolymer length / repeat units / microhomology length) faceted row = group,
#     column = ID83 class > block (ggh4x::facet_nested, two-level header); facet labels in the
#     strip-line style of the SBS96 panels (strip_lines.R): coloured line under each block label in the block's ID83 colour (palette.R id_colors), row label right of a line in the
#     group colour; 'n = <indels>' (+ optional row_note) top right of each row.

ID83_MUTTYPES <- c('C_deletion', 'T_deletion', 'C_insertion', 'T_insertion',
                   paste0(c('2bp', '3bp', '4bp', '5+bp'), '_deletion'),
                   paste0(c('2bp', '3bp', '4bp', '5+bp'), '_insertion'),
                   paste0(c('2bp', '3bp', '4bp', '5+bp'), '_deletion_with_microhomology'))
# two-line block labels: the 1-bar 2bp MH block is too narrow for one line
ID83_BLOCK_LABELS <- c('1bp\nC del', '1bp\nT del', '1bp\nC ins', '1bp\nT ins',
                       '2bp\ndel', '3bp\ndel', '4bp\ndel', '5+bp\ndel',
                       '2bp\nins', '3bp\nins', '4bp\nins', '5+bp\nins',
                       '2bp\nMH', '3bp\nMH', '4bp\nMH', '5+bp\nMH')
ID83_COLORS <- setNames(unname(id_colors), ID83_BLOCK_LABELS)  # palette.R id_colors is in the same 16-block order
# COSMIC-style two-level column header -- the two-line block labels ('2bp\nMH') were wider than
# the 1-2 bar MH blocks at the 8 in composite width and clipped each other. Top = indel class (spans its blocks),
# bottom = short block label; ID83_BLOCK_LABELS stay the facet / colour keys.
ID83_CLASS_LABELS <- c('1bp deletion', '1bp insertion', '>1bp deletion at repeats', '>1bp insertion at repeats',
                       'Microhomology')
ID83_BLOCK_CLASS <- setNames(ID83_CLASS_LABELS[rep(1:5, c(2, 2, 4, 4, 4))], ID83_BLOCK_LABELS)
ID83_BLOCK_SHORT <- setNames(c('C', 'T', 'C', 'T', rep(c('2', '3', '4', '5+'), 3)), ID83_BLOCK_LABELS)

id83_long <- function(vcf_paths, sample_group, burden_paths) {
  vcf_paths <- setNames(vcf_paths, basename(dirname(vcf_paths)))
  stopifnot(all(names(vcf_paths) %in% names(sample_group)))
  bp <- purrr::map_dfr(burden_paths, function(path) {
    kv <- readr::read_tsv(path, col_names = c('key', 'value'), show_col_types = FALSE)
    tibble::tibble(sample_id = basename(dirname(path)), bp = as.numeric(kv$value[kv$key == 'Duplex coverage']))
  })
  stopifnot(setequal(bp$sample_id, names(vcf_paths)), all(is.finite(bp$bp)))
  group_bp <- bp %>% dplyr::mutate(group = sample_group[sample_id]) %>%
    dplyr::group_by(group) %>% dplyr::summarise(bp = sum(bp), n_libraries = dplyr::n(), .groups = 'drop')
  ref <- BSgenome.Athaliana.TAIR.TAIR10::BSgenome.Athaliana.TAIR.TAIR10
  grl <- MutationalPatterns::read_vcfs_as_granges(vcf_paths, names(vcf_paths), ref, type = 'indel',
                                                  change_seqnames = FALSE, group = 'none')
  counts <- MutationalPatterns::count_indel_contexts(MutationalPatterns::get_indel_context(grl, ref))
  cat_levels <- rownames(counts)  # '<muttype>_<sub>', e.g. 'T_deletion_6+'
  as.data.frame(counts) %>%
    tibble::rownames_to_column('category') %>%
    tidyr::pivot_longer(-category, names_to = 'sample_id', values_to = 'n') %>%
    dplyr::mutate(group = sample_group[sample_id]) %>%
    dplyr::group_by(group, category) %>% dplyr::summarise(n = sum(n), .groups = 'drop') %>%
    dplyr::left_join(group_bp, by = 'group') %>%
    dplyr::mutate(rate = n / bp,
                  muttype = stringr::str_remove(category, '_[^_]+$'),
                  sub = stringr::str_extract(category, '[^_]+$'),
                  category = factor(category, levels = cat_levels))
}

id83_class_of <- function(block) factor(ID83_BLOCK_CLASS[as.character(block)], levels = ID83_CLASS_LABELS)

id83_plot <- function(long, groups, group_labels = setNames(groups, groups), row_colors = NULL, italic_rows = FALSE,
                      shared_y = TRUE, row_note = NULL, axis_pt = 10) {
  stopifnot(setequal(unique(long$muttype), ID83_MUTTYPES), all(groups %in% long$group))
  n_tot <- long %>% dplyr::group_by(group) %>% dplyr::summarise(n = sum(n), .groups = 'drop')
  d <- long %>% dplyr::filter(group %in% groups) %>%
    dplyr::mutate(block = factor(ID83_BLOCK_LABELS[match(muttype, ID83_MUTTYPES)], levels = ID83_BLOCK_LABELS),
                  class = id83_class_of(block),
                  row = factor(group, levels = groups),
                  sub = factor(sub, levels = c('0', '1', '2', '3', '4', '5', '5+', '6+')),
                  rate = rate * 1e8)
  n_lab <- n_tot %>% dplyr::filter(group %in% groups) %>%
    dplyr::mutate(row = factor(group, levels = groups),
                  block = factor(ID83_BLOCK_LABELS[16], levels = ID83_BLOCK_LABELS), class = id83_class_of(block),
                  label = paste0('n = ', format(n, big.mark = ',', trim = TRUE),
                                 if (is.null(row_note)) '' else dplyr::coalesce(row_note[group], '')))
  row_lab <- if (italic_rows) ggplot2::as_labeller(function(x) group_labels[x], ggplot2::label_parsed)
             else ggplot2::as_labeller(function(x) group_labels[x])
  p <- ggplot2::ggplot(d, ggplot2::aes(x = sub, y = rate, fill = block)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::geom_text(data = n_lab, ggplot2::aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
                       hjust = 1, vjust = 1.1, lineheight = 0.9, size = (axis_pt - 1) / ggplot2::.pt) +
    strip_line_layer(GeomColLine, data.frame(row = factor(groups[1], levels = groups),
                                             block = factor(ID83_BLOCK_LABELS, levels = ID83_BLOCK_LABELS),
                                             class = id83_class_of(ID83_BLOCK_LABELS),
                                             col = unname(ID83_COLORS))) +
    ggh4x::facet_nested(row ~ class + block, scales = if (shared_y) 'free_x' else 'free', space = 'free_x',
                        labeller = ggplot2::labeller(row = row_lab, block = ggplot2::as_labeller(ID83_BLOCK_SHORT))) +
    ggplot2::scale_fill_manual(values = ID83_COLORS, guide = 'none') +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::coord_cartesian(clip = 'off') +
    ggplot2::labs(x = 'Homopolymer length (1bp) / repeat units (>1bp) / microhomology length (MH)',
                  y = expression('Indels per bp (x' * 10^-8 * ')')) +
    theme_paper(base_size = axis_pt) +
    ggplot2::theme(axis.text = ggplot2::element_text(size = axis_pt - 2), axis.title = ggplot2::element_text(size = axis_pt),
                   strip.background = ggplot2::element_blank(),
                   strip.text.x = ggplot2::element_text(size = axis_pt - 3, lineheight = 0.9, margin = ggplot2::margin(t = 1, b = 5)),
                   strip.text.y = ggplot2::element_text(size = axis_pt - 1, angle = 0, hjust = 0, margin = ggplot2::margin(l = 5)),
                   panel.spacing.x = ggplot2::unit(1.5, 'pt'), panel.spacing.y = ggplot2::unit(6, 'pt'))
  if (!is.null(row_colors))
    p <- p + strip_line_layer(GeomRowLine, data.frame(row = factor(groups, levels = groups),
                                                      block = factor(ID83_BLOCK_LABELS[16], levels = ID83_BLOCK_LABELS),
                                                      class = id83_class_of(ID83_BLOCK_LABELS[16]),
                                                      col = unname(row_colors[groups])))
  p
}
