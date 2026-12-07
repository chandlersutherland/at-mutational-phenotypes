# Standard rate test for all figure panels.

#   one row per unit (plant; per sample where a panel's unit is the sample), all groups of the panel in ONE model
#   glm(count ~ group + offset(log(exposure)), family = quasipoisson)       -- MutSeqR model_mf() style; at
#                                                                              duplex rates (~1e-8) identical to
#                                                                              its quasibinomial
#   dispersion = one Pearson phi shared by all groups, floored at 1 (SEs never below Poisson);
#                dispersion = 'group': each group's own phi (floored at 1), Welch-Satterthwaite df (see below)
#                dispersion = 'moderated': per-group phi shrunk toward the panel's (limma::squeezeVar), floored at 1
#   contrast   = Wald t on the log rate ratio with the model's residual df (t quantiles for the CI)
#   zero rule  = a group with 0 mutations is left out of the GLM (its log rate is -Inf); any comparison
#                involving it uses the exact Poisson test on pooled counts (poisson.test; plant variance not
#                estimable); 0 vs 0 is not tested (p = NA)
# Multiple testing is left to the caller (p.adjust within the panel's comparison family).

# qp_rate_test(df, group, pairs)          rate(test) / rate(ref) for each pair c(test, ref)
# qp_rate_test(df, group, vs_one = TRUE)  each group vs 1 (exposure = expected count, i.e. observed / expected)
# qp_trend(df, x)                         rate ratio per unit of a continuous covariate (e.g. log2 fmol)
# All return one row per test: estimate as rate_ratio + CI, p, method, dispersion (raw) and the one used, df.

.qp_fit <- function(d, rhs) {
  fit <- glm(as.formula(paste('.n ~', rhs, '+ offset(log(.e))')), family = quasipoisson(), data = d)
  phi_raw <- summary(fit)$dispersion
  df <- fit$df.residual
  if (df < 1 || !is.finite(phi_raw)) {  # no residual df: dispersion not estimable -> Poisson, z quantiles
    phi_raw <- NA_real_; phi <- 1; df <- Inf
  } else phi <- max(1, phi_raw)
  # vcov(fit) is scaled by the raw dispersion; rescale to the floored one
  V <- vcov(fit) / summary(fit)$dispersion * phi
  list(fit = fit, b = coef(fit), V = V, phi_raw = phi_raw, phi = phi, df = df)
}

.qp_fit_rates <- function(dm, fit_groups) {  # n ~ 0 + group; one group -> intercept-only, coefficient renamed
  if (length(fit_groups) == 1) {
    m <- .qp_fit(dm, '1')
    nm <- paste0('.g', fit_groups); names(m$b) <- nm; dimnames(m$V) <- list(nm, nm)
    return(m)
  }
  dm$.g <- factor(dm$.g, levels = fit_groups)
  .qp_fit(dm, '0 + .g')
}

.qp_wald <- function(m, L) {
  nm <- names(L)
  est <- sum(L * m$b[nm])
  se <- sqrt(as.numeric(t(L) %*% m$V[nm, nm, drop = FALSE] %*% L))
  q <- if (is.finite(m$df)) qt(0.975, m$df) else qnorm(0.975)
  p <- if (is.finite(m$df)) 2 * pt(-abs(est / se), m$df) else 2 * pnorm(-abs(est / se))
  tibble::tibble(rate_ratio = exp(est), ci_low = exp(est - q * se), ci_high = exp(est + q * se), log_rr = est,
                 se = se, p = p, method = 'quasi-Poisson GLM', dispersion = m$phi_raw, dispersion_used = m$phi,
                 df = m$df)
}

# Per-group dispersion (dispersion = 'group'; between-group panels where each group is its own set of plants):
#   phi_g  = Pearson dispersion of group g's units around the group's pooled rate (the joint GLM's fit), df_g =
#            units - 1, floored at 1; a group with one unit (df_g = 0) uses the panel's shared floored phi and
#            residual df
#   SE     = sqrt(phi_a / n_a + phi_r / n_r)  (n = pooled mutation count; Var(log rate) = phi / n)
#   df     = Welch-Satterthwaite: (s_a + s_r)^2 / (s_a^2 / df_a + s_r^2 / df_r), s = phi / n; t reference
# Moderated (dispersion = 'moderated'): the groups' raw Pearson phi_g (df_g) are squeezed with limma::squeezeVar,
#   which estimates a prior phi0 and prior df d0 from how far the phi_g scatter beyond chi-square noise:
#   phi_g* = (d0 phi0 + df_g phi_g) / (d0 + df_g), df_g* = d0 + df_g, capped at the panel's residual df (shrinkage
#   cannot add information beyond the pooled data; d0 = Inf would otherwise give a z test). Consistent groups ->
#   d0 large -> close to the shared test; a clearly heterogeneous group keeps most of its own phi. phi_g* floored at 1,
#   then the Welch-Satterthwaite t as above, with the final df capped at the panel's residual df. Single-unit groups get phi0 with d0 (capped); if squeezeVar cannot be
#   fit (fewer than 2 groups with df > 0) the shared phi / df are used.
# Not for vs_one (within-sample O/E): those cells share samples, so one shared dispersion is used there.
.group_disp <- function(m, dm, moderate = FALSE) {
  mu <- fitted(m$fit)
  x2 <- tapply((dm$.n - mu)^2 / mu, dm$.g, sum)
  k <- tapply(dm$.n, dm$.g, length)
  raw <- ifelse(k > 1, x2 / (k - 1), NA_real_)
  if (!moderate) return(list(raw = raw, phi = ifelse(k > 1, pmax(1, raw), m$phi), df = ifelse(k > 1, k - 1, m$df),
                             d0 = NA_real_, phi0 = NA_real_))
  dfg <- k - 1
  ok <- dfg > 0 & is.finite(raw)
  df_cap <- if (is.finite(m$df)) m$df else sum(dfg)
  sq <- if (sum(ok) >= 2) tryCatch(limma::squeezeVar(pmax(raw[ok], 1e-8), dfg[ok]), error = function(e) NULL) else NULL
  if (is.null(sq)) return(list(raw = raw, phi = setNames(rep(m$phi, length(k)), names(k)),
                               df = setNames(rep(m$df, length(k)), names(k)), d0 = NA_real_, phi0 = NA_real_))
  d0 <- sq$df.prior; phi0 <- sq$var.prior
  post <- ifelse(ok, if (is.finite(d0)) (d0 * phi0 + dfg * raw) / (d0 + dfg) else phi0, phi0)
  list(raw = raw, phi = pmax(post, 1), df = pmin(ifelse(ok, d0 + dfg, d0), df_cap), d0 = d0, phi0 = phi0)
}

.qp_welch <- function(m, gd, tot, a, r, df_cap = Inf) {
  est <- log((tot[[a]] / m$bp[[a]]) / (tot[[r]] / m$bp[[r]]))  # = the group-only GLM's contrast
  s_a <- gd$phi[[a]] / tot[[a]]; s_r <- gd$phi[[r]] / tot[[r]]
  se <- sqrt(s_a + s_r)
  # moderated: both groups borrow the same pooled prior, so Satterthwaite would count the panel's df twice ->
  # cap at the panel's residual df (df_cap); per-group ('group') estimates are independent -> no cap
  df <- min(df_cap, (s_a + s_r)^2 / (s_a^2 / gd$df[[a]] + s_r^2 / gd$df[[r]]))
  q <- if (is.finite(df)) qt(0.975, df) else qnorm(0.975)
  p <- if (is.finite(df)) 2 * pt(-abs(est / se), df) else 2 * pnorm(-abs(est / se))
  tibble::tibble(rate_ratio = exp(est), ci_low = exp(est - q * se), ci_high = exp(est + q * se), log_rr = est,
                 se = se, p = p, method = 'quasi-Poisson GLM, per-group dispersion (Welch-Satterthwaite)',
                 dispersion = NA_real_, dispersion_used = NA_real_, df = df,
                 disp_groups = sprintf('test %.3g (used %.3g, df %g); ref %.3g (used %.3g, df %g)',
                                       gd$raw[[a]], gd$phi[[a]], gd$df[[a]], gd$raw[[r]], gd$phi[[r]], gd$df[[r]]))
}

qp_rate_test <- function(df, group, pairs = NULL, count = 'n_mut', exposure = 'duplex_bases', vs_one = FALSE,
                         dispersion = c('shared', 'group', 'moderated')) {
  dispersion <- match.arg(dispersion)
  if (vs_one && dispersion != 'shared') stop("per-group dispersion is for between-group comparisons, not vs_one")
  d <- tibble::tibble(.g = as.character(df[[group]]), .n = df[[count]], .e = df[[exposure]])
  all_groups <- if (is.factor(df[[group]])) levels(df[[group]]) else unique(d$.g)
  d <- d[d$.e > 0, ]  # units with no callable bases carry no information
  tot <- tapply(d$.n, d$.g, sum)
  bp <- tapply(d$.e, d$.g, sum)
  no_exp <- setdiff(all_groups, names(tot))  # groups with no exposure at all (e.g. uncallable SBS96 channel)
  tot[no_exp] <- 0; bp[no_exp] <- 0
  fit_groups <- names(tot)[tot > 0]
  dm <- d[d$.g %in% fit_groups, ]
  exact <- function(x1, t1, x0, t0) {
    pt <- poisson.test(c(x1, x0), c(t1, t0))
    tibble::tibble(rate_ratio = (x1 / t1) / (x0 / t0), ci_low = pt$conf.int[1], ci_high = pt$conf.int[2],
                   log_rr = log((x1 / t1) / (x0 / t0)), se = NA_real_, p = pt$p.value,
                   method = 'exact Poisson (pooled; zero-count group)', dispersion = NA_real_,
                   dispersion_used = NA_real_, df = NA_real_)
  }
  none <- tibble::tibble(rate_ratio = NA_real_, ci_low = NA_real_, ci_high = NA_real_, log_rr = NA_real_,
                         se = NA_real_, p = NA_real_, method = 'not tested (0 in both)', dispersion = NA_real_,
                         dispersion_used = NA_real_, df = NA_real_)
  if (vs_one) {
    m <- if (length(fit_groups)) .qp_fit_rates(dm, fit_groups) else NULL
    return(purrr::map_dfr(names(tot), function(g) {
      res <- if (bp[[g]] == 0) dplyr::mutate(none, method = 'not tested (no exposure)')
      else if (tot[[g]] > 0) .qp_wald(m, setNames(1, paste0('.g', g))) else {
        pt <- poisson.test(0, bp[[g]], r = 1)
        tibble::tibble(rate_ratio = 0, ci_low = 0, ci_high = pt$conf.int[2], log_rr = -Inf, se = NA_real_,
                       p = pt$p.value, method = 'exact Poisson (pooled; zero count)', dispersion = NA_real_,
                       dispersion_used = NA_real_, df = NA_real_)
      }
      dplyr::bind_cols(tibble::tibble(test = g, ref = NA_character_, n_test = tot[[g]], n_ref = NA_real_), res)
    }))
  }
  stopifnot(!is.null(pairs), all(unlist(pairs) %in% names(tot)))
  m <- if (length(fit_groups) >= 2) { dm$.g <- factor(dm$.g, levels = fit_groups); .qp_fit(dm, '.g') } else NULL
  if (!is.null(m)) m$bp <- bp
  gd <- if (!is.null(m) && dispersion != 'shared') .group_disp(m, dm, moderate = dispersion == 'moderated') else NULL
  coef_of <- function(g) if (g == fit_groups[1]) NULL else paste0('.g', g)
  purrr::map_dfr(pairs, function(pr) {
    a <- pr[1]; r <- pr[2]
    res <- if (bp[[a]] == 0 || bp[[r]] == 0) dplyr::mutate(none, method = 'not tested (no exposure)')
    else if (tot[[a]] > 0 && tot[[r]] > 0 && dispersion != 'shared') {
      w <- .qp_welch(m, gd, tot, a, r, df_cap = if (dispersion == 'moderated') m$df else Inf)
      if (dispersion == 'moderated') dplyr::mutate(w, method = 'quasi-Poisson GLM, moderated per-group dispersion (limma squeezeVar)',
                                                   disp_groups = sprintf('%s; prior phi %.3g, prior df %.3g', disp_groups, gd$phi0, gd$d0))
      else w
    }
    else if (tot[[a]] > 0 && tot[[r]] > 0) {
      L <- c(); if (!is.null(coef_of(a))) L[coef_of(a)] <- 1; if (!is.null(coef_of(r))) L[coef_of(r)] <- -1
      .qp_wald(m, L)
    } else if (tot[[a]] + tot[[r]] == 0) none else exact(tot[[a]], bp[[a]], tot[[r]], bp[[r]])
    dplyr::bind_cols(tibble::tibble(test = a, ref = r, n_test = tot[[a]], n_ref = tot[[r]]), res)
  })
}

qp_trend <- function(df, x, count = 'n_mut', exposure = 'duplex_bases') {
  d <- tibble::tibble(.x = df[[x]], .n = df[[count]], .e = df[[exposure]])
  d <- d[d$.e > 0, ]
  m <- .qp_fit(d, '.x')
  dplyr::bind_cols(tibble::tibble(term = x, n = sum(d$.n)), .qp_wald(m, c(.x = 1)))
}

# qp_group_rates(df, group): each group's rate (pooled count / pooled exposure) with a 95% CI from the same
# quasi-Poisson GLM (n ~ 0 + group + offset(log(exposure)); one shared Pearson dispersion floored at 1; t quantile
# on the residual df). A group with 0 mutations: rate 0, exact Poisson CI. No exposure: NA.
qp_group_rates <- function(df, group, count = 'n_mut', exposure = 'duplex_bases') {
  d <- tibble::tibble(.g = as.character(df[[group]]), .n = df[[count]], .e = df[[exposure]])
  all_groups <- if (is.factor(df[[group]])) levels(df[[group]]) else unique(d$.g)
  d <- d[d$.e > 0, ]
  tot <- tapply(d$.n, d$.g, sum); bp <- tapply(d$.e, d$.g, sum)
  fit_groups <- names(tot)[tot > 0]
  dm <- d[d$.g %in% fit_groups, ]
  m <- if (length(fit_groups)) .qp_fit_rates(dm, fit_groups) else NULL
  purrr::map_dfr(all_groups, function(g) {
    if (!g %in% names(tot)) return(tibble::tibble(group = g, n = 0, exposure = 0, rate = NA_real_, ci_low = NA_real_,
                                                  ci_high = NA_real_, method = 'no exposure'))
    if (tot[[g]] == 0) return(tibble::tibble(group = g, n = 0, exposure = bp[[g]], rate = 0, ci_low = 0,
                                             ci_high = qchisq(0.975, 2) / 2 / bp[[g]], method = 'exact Poisson (zero count)'))
    w <- .qp_wald(m, setNames(1, paste0('.g', g)))
    tibble::tibble(group = g, n = tot[[g]], exposure = bp[[g]], rate = w$rate_ratio, ci_low = w$ci_low,
                   ci_high = w$ci_high, method = w$method)
  })
}

# qb_prop_test(df, group, pairs, success, total): proportion test for the CDF panels --
# fraction of mutations supported by > 1 duplex molecule, per unit (plant). Same rules as qp_rate_test:
#   all groups of the panel in ONE glm(cbind(success, total - success) ~ group, family = quasibinomial),
#   one Pearson dispersion shared by all groups and floored at 1, Wald t on the log odds ratio with the residual
#   df (t-quantile 95% CI on the odds ratio). A group whose pooled fraction is 0 or 1 has no finite log odds:
#   it is left out of the GLM and its comparisons use Fisher's exact test on pooled counts; groups both at 0 (or
#   both at 1) are not tested (p = NA). Only shared dispersion is implemented. Multiple testing by the caller.
qb_prop_test <- function(df, group, pairs, success = 'n_multi', total = 'n_sites') {
  d <- tibble::tibble(.g = as.character(df[[group]]), .s = df[[success]], .t = df[[total]])
  d <- d[d$.t > 0, ]
  S <- tapply(d$.s, d$.g, sum); Tt <- tapply(d$.t, d$.g, sum)
  stopifnot(all(unlist(pairs) %in% names(S)))
  fit_groups <- names(S)[S > 0 & S < Tt]
  m <- NULL
  if (length(fit_groups) >= 2) {
    dm <- d[d$.g %in% fit_groups, ]; dm$.g <- factor(dm$.g, levels = fit_groups)
    fit <- glm(cbind(.s, .t - .s) ~ .g, family = quasibinomial(), data = dm)
    phi_raw <- summary(fit)$dispersion; df_res <- fit$df.residual
    if (df_res < 1 || !is.finite(phi_raw)) { phi_raw <- NA_real_; phi <- 1; df_res <- Inf } else phi <- max(1, phi_raw)
    m <- list(b = coef(fit), V = vcov(fit) / summary(fit)$dispersion * phi, phi_raw = phi_raw, phi = phi, df = df_res)
  }
  coef_of <- function(g) if (g == fit_groups[1]) NULL else paste0('.g', g)
  purrr::map_dfr(pairs, function(pr) {
    a <- pr[1]; r <- pr[2]
    base <- tibble::tibble(test = a, ref = r, success_test = S[[a]], total_test = Tt[[a]], frac_test = S[[a]] / Tt[[a]],
                           success_ref = S[[r]], total_ref = Tt[[r]], frac_ref = S[[r]] / Tt[[r]])
    res <- if (a %in% fit_groups && r %in% fit_groups) {
      L <- c(); if (!is.null(coef_of(a))) L[coef_of(a)] <- 1; if (!is.null(coef_of(r))) L[coef_of(r)] <- -1
      nm <- names(L); est <- sum(L * m$b[nm]); se <- sqrt(as.numeric(t(L) %*% m$V[nm, nm, drop = FALSE] %*% L))
      q <- if (is.finite(m$df)) qt(0.975, m$df) else qnorm(0.975)
      p <- if (is.finite(m$df)) 2 * pt(-abs(est / se), m$df) else 2 * pnorm(-abs(est / se))
      tibble::tibble(odds_ratio = exp(est), ci_low = exp(est - q * se), ci_high = exp(est + q * se), p = p,
                     method = 'quasibinomial GLM', dispersion = m$phi_raw, dispersion_used = m$phi, df = m$df)
    } else if ((S[[a]] == 0 && S[[r]] == 0) || (S[[a]] == Tt[[a]] && S[[r]] == Tt[[r]])) {
      tibble::tibble(odds_ratio = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p = NA_real_,
                     method = 'not tested (same boundary fraction)', dispersion = NA_real_, dispersion_used = NA_real_, df = NA_real_)
    } else {
      ft <- fisher.test(matrix(c(S[[a]], Tt[[a]] - S[[a]], S[[r]], Tt[[r]] - S[[r]]), 2))
      tibble::tibble(odds_ratio = unname(ft$estimate), ci_low = ft$conf.int[1], ci_high = ft$conf.int[2], p = ft$p.value,
                     method = "Fisher's exact (pooled; fraction 0 or 1)", dispersion = NA_real_, dispersion_used = NA_real_, df = NA_real_)
    }
    dplyr::bind_cols(base, res)
  })
}

# cdf_star_df(lab, slot): positions for significance stars drawn next to a CDF line on a
# log2 duplex-count x axis. `lab` has one row per tested line with `y` = that line's ECDF at x = 1 (fraction
# of calls with a single bundle/molecule, i.e. the horizontal segment between x = 1 and 2 the test is about)
# and `stars`; `slot` (1-based integer column name) staggers lines along that segment so near-equal heights
# do not overlap. 'ns' / NA rows are dropped (nothing drawn). Stars sit just above the segment (vjust in caller).
cdf_star_df <- function(lab, slot = 'slot') {
  lab %>% dplyr::filter(!is.na(stars), stars != 'ns') %>%
    dplyr::mutate(x = 2^(0.12 + 0.17 * (.data[[slot]] - 1)))
}
