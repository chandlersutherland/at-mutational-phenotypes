# genotype_class_rate_panel.R: shared builder for the paper Fig 4 E (SBS6) and F (simple indel
# classes) rate panels -- Fig 2D's tissue SBS6 layout (one row per group, bars coloured by class, 95% CI error
# bars, 'n = ' top-left) with rate instead of proportion, one y range for all rows, and the composite facet-label
# style of strip_lines.R (no strip box; genotype-colour line right of each row, genotype name in black beside it).

# Rates and test (the standard figure rate test, qp_rate_helpers.R): per class, one row per plant (libraries
# summed), exposure = that plant's duplex opportunity for the class; group rate + 95% CI = qp_group_rates; each
# mutant vs control = qp_rate_test (one quasi-Poisson GLM over all genotypes, shared Pearson dispersion floored at 1,
# Wald t; zero-count group -> pooled exact Poisson). BH across the classes within each mutant. Star over a mutant
# bar when BH < 0.05 (either direction; rate_ratio in the TSV gives the direction).

# dplyr:: verbs are explicit (S4Vectors masks rename/select when MutationalPatterns is loaded).
# Needs palette.R, strip_lines.R, qp_rate_helpers.R sourced first; tidyverse + ggh4x loaded.

class_rate_stats <- function(plant_df, control, mutants, classes, dispersion = 'shared') {
  # plant_df: genotype, plant, class, n_mut, exposure (one row per plant x class, zeros included)
  lv <- c(control, mutants)
  pd <- plant_df %>% mutate(genotype = factor(genotype, levels = lv))
  rates <- pd %>% group_by(class) %>%
    group_modify(~ qp_group_rates(.x, 'genotype', exposure = 'exposure')) %>% ungroup() %>%
    dplyr::rename(genotype = group)
  stats <- pd %>% group_by(class) %>%
    group_modify(~ qp_rate_test(.x, 'genotype', setNames(map(mutants, function(m) c(m, control)), mutants),
                                exposure = 'exposure', dispersion = dispersion)) %>%
    ungroup() %>% group_by(test) %>% mutate(p_adj = p.adjust(p, 'BH')) %>% ungroup() %>%
    mutate(sig = case_when(p_adj < 0.001 ~ '***', p_adj < 0.01 ~ '**', p_adj < 0.05 ~ '*', TRUE ~ 'ns'))
  rates %>%
    left_join(stats %>% dplyr::select(class, genotype = test, n_ctrl = n_ref, rate_ratio, rr_low = ci_low, rr_high = ci_high,
                               p, p_adj, sig, test_method = method), by = c('class', 'genotype')) %>%
    mutate(genotype = factor(genotype, levels = lv), class = factor(class, levels = classes),
           star = if_else(!is.na(sig) & sig != 'ns', sig, ''))
}

class_rate_plot <- function(d, fill_colors, row_colors, row_labels, y_lab, axis_pt = 10, x_angle = 0,
                            y_breaks = waiver()) {
  # d from class_rate_stats; row_colors / row_labels (plotmath strings) named by genotype, in row order
  lv <- levels(d$genotype)
  n_lab <- d %>% group_by(genotype) %>% summarise(label = paste0('n = ', sum(n)), .groups = 'drop')
  ymax <- max(d$ci_high, na.rm = TRUE) * 1e8 * 1.2  # headroom for the stars over the tallest CI
  p <- ggplot(d, aes(class, rate * 1e8, fill = class)) +
    geom_col() +
    geom_errorbar(aes(ymin = ci_low * 1e8, ymax = ci_high * 1e8), width = 0.3, linewidth = 0.4) +
    geom_text(aes(y = ci_high * 1e8, label = star), vjust = 0.2, size = (axis_pt + 2) / .pt) +
    geom_text(data = n_lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = -0.1, vjust = 1.3, size = axis_pt / .pt) +
    strip_line_layer(GeomRowLine, data.frame(genotype = factor(lv, levels = lv), col = unname(row_colors[lv]))) +
    scale_fill_manual(values = fill_colors) +
    facet_grid2(genotype ~ ., labeller = labeller(genotype = as_labeller(row_labels[lv], label_parsed))) +
    scale_y_continuous(limits = c(0, ymax), breaks = y_breaks, expand = expansion(0)) +
    coord_cartesian(clip = 'off') +
    labs(x = NULL, y = y_lab) +
    theme_paper(base_size = axis_pt) +
    theme(legend.position = 'none', axis.text = element_text(size = axis_pt),
          axis.title = element_text(size = axis_pt), panel.spacing.y = unit(4, 'pt'),
          strip.background = element_blank(),
          # Fig 4D: genotype row labels rotated 90 degrees, read top to bottom (was set in the composite)
          strip.text.y = element_text(size = axis_pt, angle = -90, hjust = 0.5, margin = margin(l = 3)))
  if (x_angle != 0) p <- p + theme(axis.text.x = element_text(angle = x_angle, hjust = 1, vjust = 1))
  p
}
