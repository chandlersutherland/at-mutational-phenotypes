suppressMessages({
  library(tidyverse)
})

source(file.path(snakemake@scriptdir, 'palette.R'))

# Figure 1C: nuclear SNV and indel mutation rate, SD vs LD, side by
# side, one point per plant with its 95% Poisson CI. Rates are DupCaller's own, read from each library's
# nuclear burden files (<sample>_sbs_burden.txt "Uncorrected burden" + 95% bounds, <sample>_indel_burden.txt
# "Indel burden" + 95% bounds).

# NOTE these files count raw PASS records, not the duplicate-collapsed sets the spectrum panels plot, so the counts
# behind this panel can be higher than the "n =" labels on those panels.

# Duplex bases (exposure for the rate test below) = the burden file's 'Duplex coverage' (not n_mut / burden, which
# is 0/0 for a plant with no mutations). Same
# plants and libraries as the other Figure 1 panels: all 7 plants, every library (col_0_1-8 = its 7 fmol-series
# libraries pooled).
excluded_individuals <- character(0)

sample_meta <- read_csv(snakemake@input$sample_meta, show_col_types = FALSE) %>%
  filter(genotype == 'Col-0 26', tissue == 'leaf', day_length %in% c('SD', 'LD'),
         !individual %in% excluded_individuals) %>%
  select(sample_id, individual, day_length, fmol_input)

# every library of the 6 plants; per-plant point = summed mutations / summed
# duplex bases over that plant's libraries (col_0_1-8 = its 7 fmol-series libraries pooled). Was one
# representative library per plant (col_0_1-8 -> KVKCS001D).
representatives <- sample_meta %>%
  select(sample_id, individual, day_length)

stopifnot(n_distinct(representatives$individual) == 7)

# Optional e23 add-on (figure1_composite_v2 e20+e23 variant, 2026-10-08):
# when the rule passes e23_sample_meta, the e23 Col-0 leaf plants at
# params$e23_age_days (named per day length, e.g. list(SD = 40, LD = 30);
# one library per plant, no fmol titration) are added as extra
# representatives alongside the 6 e20 plants above. Without it, the panel
# is unchanged.
representatives <- representatives %>% mutate(experiment = 'e20')
if (!is.null(snakemake@input$e23_sample_meta)) {
  e23_age_days <- unlist(snakemake@params$e23_age_days)
  e23_representatives <- read_csv(snakemake@input$e23_sample_meta, show_col_types = FALSE) %>%
    filter(str_trim(genotype) == 'Col-0', tissue == 'leaf', day_length %in% names(e23_age_days)) %>%
    filter(str_detect(individual, paste0(' ', e23_age_days[day_length], ' ', day_length, ' '))) %>%
    distinct(sample_id, individual, day_length) %>%
    mutate(experiment = 'e23')
  stopifnot(nrow(e23_representatives) > 0,
            !any(e23_representatives$sample_id %in% representatives$sample_id))
  representatives <- bind_rows(representatives, e23_representatives)
}

# --- parse DupCaller's per-sample key-value burden files (same
# read_burden_kv-style pattern as col0_sd_leaf_nuclear_burden.R) ---
read_dupcaller_burden <- function(path, keys, mutation_type) {
  kv <- read_tsv(path, col_names = c('key', 'value'), show_col_types = FALSE)
  wide <- kv %>% filter(key %in% names(keys)) %>%
    mutate(key = keys[key]) %>%
    pivot_wider(names_from = key, values_from = value)
  wide %>% mutate(
    sample_id = basename(dirname(path)),
    mutation_type = mutation_type,
    across(c(burden, lower, upper, n_mut, duplex_bases), as.numeric)
  )
}

sbs_keys <- c(
  'Uncorrected burden'           = 'burden',
  'Uncorrected burden 95% lower' = 'lower',
  'Uncorrected burden 95% upper' = 'upper',
  'Uncorrected mutation number'  = 'n_mut',
  'Duplex coverage'              = 'duplex_bases'
)
# indel files use "Indel burden", not "Uncorrected ..." -- DupCaller's own
# naming (the dup_re_estimate_bed_indel files use a different prefix)
indel_keys <- c(
  'Indel burden'           = 'burden',
  'Indel burden 95% lower' = 'lower',
  'Indel burden 95% upper' = 'upper',
  'Indel number'           = 'n_mut',
  'Duplex coverage'        = 'duplex_bases'
)

rep_files <- function(input_list) keep(input_list, ~ basename(dirname(.x)) %in% representatives$sample_id)

burden_df <- bind_rows(
  map_dfr(rep_files(snakemake@input$sbs), read_dupcaller_burden, keys = sbs_keys, mutation_type = 'SNV'),
  map_dfr(rep_files(snakemake@input$indel), read_dupcaller_burden, keys = indel_keys, mutation_type = 'Indel')
) %>%
  left_join(representatives, by = 'sample_id') %>%
  mutate(
    mutation_type = factor(mutation_type, levels = c('SNV', 'Indel')),
    day_length    = factor(day_length, levels = c('SD', 'LD'))
  )

stopifnot(nrow(burden_df) == nrow(representatives) * 2)

# pool libraries per plant (exact Poisson 95% CI on the summed count)
burden_df <- burden_df %>%
  group_by(across(any_of(c('individual', 'day_length', 'experiment', 'mutation_type')))) %>%
  summarise(n_libraries = n(), n_mut = sum(n_mut), duplex_bases = sum(duplex_bases), .groups = 'drop') %>%
  mutate(burden = n_mut / duplex_bases,
         lower  = qchisq(0.025, 2 * n_mut) / 2 / duplex_bases,
         upper  = qchisq(0.975, 2 * (n_mut + 1)) / 2 / duplex_bases)
print(burden_df, width = Inf)

# the standard figure rate test (qp_rate_helpers.R): one row per plant (libraries pooled per
# plant), n_mut ~ day_length + offset(log(duplex_bases)), dispersion per params$rate_dispersion (strategy config;
# shared = Pearson phi floored at 1), Wald t. rate_ratio = LD / SD.
# BH within each mutation type's comparison family, as Fig 2 (6 tissue pairs per type) and Figs 3-4 (mutants vs WT
# per type) -- here one SD-vs-LD test per type, so p_adj = p.
source(file.path(snakemake@scriptdir, 'qp_rate_helpers.R'))
RATE_DISP <- if (is.null(snakemake@params$rate_dispersion)) 'shared' else snakemake@params$rate_dispersion
star <- function(p) case_when(p < 0.001 ~ '***', p < 0.01 ~ '**', p < 0.05 ~ '*', TRUE ~ 'ns')
qp_test <- burden_df %>%
  group_by(mutation_type) %>%
  group_modify(function(d, key) {
    r <- qp_rate_test(d, 'day_length', list(c('LD', 'SD')), dispersion = RATE_DISP)
    tibble(n_plants = nrow(d), rate_ratio_LD_vs_SD = r$rate_ratio, ci_low = r$ci_low, ci_high = r$ci_high,
           dispersion = r$dispersion, df = r$df, method = r$method, qp_p = r$p)
  }) %>%
  ungroup() %>%
  group_by(mutation_type) %>% mutate(qp_p_adj = p.adjust(qp_p, method = 'BH')) %>% ungroup() %>%
  mutate(qp_sig = star(qp_p_adj))
print(qp_test, width = Inf)
# label '<fold change>x <stars>' as in Fig 2B; fold change = LD / SD rate ratio
# (quasi-Poisson GLM estimate = pooled LD rate / pooled SD rate, since day_length is the only term)
rate_ratio_test <- qp_test %>%
  mutate(label = fc_label(rate_ratio_LD_vs_SD, qp_sig))  # quasi-Poisson result; '<FC>x, <stars>' as in the other figures

# bracket connecting the SD/LD dodge positions within each mutation_type's
# x category -- SD/LD slots at x +/- SLOT_OFFSET.
SLOT_OFFSET <- 0.2
PLANT_STEP  <- 0.1
bracket_df <- rate_ratio_test %>%
  # gap above the tallest CI = 6% of the whole y range (a fraction of the type's own max lets the low indel
  # bracket touch its CI)
  left_join(burden_df %>% group_by(mutation_type) %>% summarise(y = max(upper), .groups = 'drop') %>%
              mutate(y = y + 0.06 * max(burden_df$upper)), by = 'mutation_type') %>%
  mutate(x = as.numeric(mutation_type) - SLOT_OFFSET, xend = as.numeric(mutation_type) + SLOT_OFFSET)

# day_length_colors from palette.R
# points offset by day_length (dodge) with a little jitter nested inside
# each dodge slot so the 3 replicate samples within one day_length don't
# stack exactly on top of each other. No median crossbar. Fixed, evenly spaced offsets per plant inside each SD/LD slot
# (random jitter could still overlap points), so every plant is visible
burden_df <- burden_df %>%
  group_by(mutation_type, day_length) %>%
  mutate(x_pos = as.numeric(mutation_type) + c(SD = -SLOT_OFFSET, LD = SLOT_OFFSET)[as.character(day_length)] +
           (rank(individual) - (n() + 1) / 2) * PLANT_STEP) %>%
  ungroup()
p <- ggplot(burden_df, aes(x = x_pos, y = burden, color = day_length)) +
  geom_pointrange(aes(ymin = lower, ymax = upper)) +
  scale_x_continuous(breaks = seq_along(levels(burden_df$mutation_type)), labels = levels(burden_df$mutation_type),
                     expand = expansion(add = 0.5)) +
  # bracket with feet, same geom_signif style as Fig 2B (tip_length 0.01)
  ggsignif::geom_signif(data = bracket_df, aes(xmin = x, xmax = xend, annotations = label, y_position = y),
                        manual = TRUE, inherit.aes = FALSE, color = 'black', tip_length = 0.01,
                        vjust = -0.4, textsize = 10 / .pt) +  # label clear of the bracket line
  scale_color_manual(values = day_length_colors, name = NULL) +
  # linear y-axis; tick labels shown in units of 1e-8 (scale = 1e8) to match
  # the "(x10^-8)" in the axis title.
  scale_y_continuous(labels = scales::label_number(scale = 1e8, accuracy = NULL),
                      expand = expansion(mult = c(0.03, 0.12))) +
  # short y title: the panel sits in a narrow composite column and patchwork renders axis titles at true size
  labs(x = NULL, y = expression(paste('Mutations per bp (x10'^-8, ')'))) +
  theme_paper(base_size = 14) +
  # legend inside the plot's top-right corner, no title (SD/LD key labels kept)
  theme(
    legend.position.inside = c(0.97, 0.97),
    legend.justification   = c('right', 'top'),
    legend.background      = element_rect(fill = 'white', color = NA),
    legend.position        = 'inside'
  )

# e23 add-on variant only: distinguish experiments by point shape (group
# pinned to day_length so the dodge stays at 2 slots and the SD/LD bracket
# x positions above still line up).
if (n_distinct(burden_df$experiment) > 1) {
  p <- p +
    aes(shape = experiment, group = day_length) +
    scale_shape_manual(values = c(e20 = 16, e23 = 17),
                       labels = c(e20 = 'e20', e23 = paste0('e23\n', paste0(names(e23_age_days), ' day ', e23_age_days, collapse = '\n'))),
                       name = NULL)
}

ggsave(snakemake@output$png, plot = p, width = 6, height = 6, dpi = 300)
ggsave(snakemake@output$pdf, plot = p, width = 6, height = 6, device = cairo_pdf)
saveRDS(p, snakemake@output$rds)
