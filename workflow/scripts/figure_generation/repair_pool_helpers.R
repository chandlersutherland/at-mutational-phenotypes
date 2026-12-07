# Pool per-library burden rows into one row per plant (WT = Fig 1 set, col_0_1-8's
# 7 fmol-series libraries count as one plant). df needs sample_id, genotype, burden, n_mut (burden
# per bp, unscaled) and duplex_bases = the burden file's 'Duplex coverage' (the exposure; n_mut / burden is 0/0
# for a library with no mutations and carries the burden's rounding). Without duplex_bases, n_mut / burden is used.
# Pooled burden = summed n_mut / summed exposure, exact Poisson 95% CI; the pooled exposure is kept
# (column exposure) for the rate tests. Plants with one library are unchanged (CI recomputed exactly).
pool_plants <- function(df, sample_meta_path) {
  ind <- readr::read_csv(sample_meta_path, show_col_types = FALSE) |>
    dplyr::select(sample_id, individual)
  if (!'duplex_bases' %in% names(df)) df$duplex_bases <- df$n_mut / df$burden
  df |>
    dplyr::left_join(ind, by = 'sample_id') |>
    dplyr::mutate(exposure = duplex_bases) |>
    dplyr::group_by(individual, genotype) |>
    dplyr::summarise(n_libraries = dplyr::n(), n_mut = sum(n_mut), exposure = sum(exposure),
                     .groups = 'drop') |>
    dplyr::mutate(sample_id = individual,
                  burden = n_mut / exposure,
                  lower  = dplyr::if_else(n_mut == 0, 0, qchisq(0.025, 2 * n_mut) / 2) / exposure,
                  upper  = qchisq(0.975, 2 * (n_mut + 1)) / 2 / exposure)
}
