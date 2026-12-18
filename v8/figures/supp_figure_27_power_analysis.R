# Supplementary Figure 27.
source('~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')
library(rcartocolor)

set.seed(20260816)

POWER_TARGET <- 0.80
BURDEN_ALPHA <- 6.7e-7
GWAS_ALPHA <- 5e-8
N_REPS <- 2000
FORCE_RECOMPUTE <- FALSE
CACHE_TAG <- 'caf_carrier_gwas_maf_1e4_05_sig_plof_iqr_curves'

case_grid <- c(200, 500, 1000, 2500, 5000, 10000, 25000, 50000)
burden_or_grid <- c(1.05, 1.10, 1.15, 1.20, 1.30, 1.40, 1.50, 1.75, 2.00, 2.50, 3.00, 4.00, 5.00, 7.50, 10.00)
gwas_or_grid <- c(1.01, 1.02, 1.03, 1.04, 1.05, 1.075, 1.10, 1.15, 1.20, 1.30, 1.40, 1.50, 1.75, 2.00, 2.50, 3.00)

clrs <- carto_pal(12, "Bold")
# "#7F3C8D" "#11A579" "#3969AC" "#F2B701" "#E73F74" "#80BA5A" "#E68310" "#008695" "#CF1C90" "#F97B72" "#4B4B8F" "#A5AA99"

cache_dir <- '~/Dropbox (Partners HealthCare)/aou_v8/data/power_analysis'
dir.create(path.expand(cache_dir), recursive = TRUE, showWarnings = FALSE)
power_cache_path <- function(stem) file.path(cache_dir, paste0('supp_figure_x_power_', CACHE_TAG, '_', stem, '.tsv'))

pheno_info <- read_tsv('~/Dropbox (Partners HealthCare)/aou_v8/data/phenotype/aou_v8_phenotype_info_qced_with_meta.tsv') %>%
  filter(
    ancestry == 'META',
    pheno_sex == 'both',
    !startsWith(phenoname, 'random'),
    !(category %in% c('onset', 'progression')),
    !is.na(n_cases),
    !is.na(n_controls),
    n_cases >= 200,
    n_controls > 0
  ) %>%
  mutate(control_case_ratio = n_controls / n_cases)

median_control_case_ratio <- median(pheno_info$control_case_ratio, na.rm = TRUE)
print(paste0('Median control:case ratio = ', round(median_control_case_ratio, 2)))

aou_caf <- read_gcs_fast('gs://aou_analysis/v8/data/utils/CAF_pruned/ALL_CAF.txt.bgz')
plof_caf <- aou_caf %>%
  filter(annotation == 'pLoF', !is.na(CAF_0.001), CAF_0.001 > 0, CAF_0.001 <= 0.001) %>%
  pull(CAF_0.001)

# CAF is stored as cumulative allele frequency. For a same-direction pLoF burden,
# approximate the probability of carrying at least one qualifying allele assuming
# independent rare qualifying alleles.
caf_to_carrier_probability <- function(caf) {
  pmin(1, 1 - exp(-2 * caf))
}

frequency_percent_label <- function(x) {
  dplyr::case_when(
    x < 0.00001 ~ scales::percent(x, accuracy = 0.0001),
    x < 0.0001 ~ scales::percent(x, accuracy = 0.001),
    x < 0.001 ~ scales::percent(x, accuracy = 0.01),
    x < 0.01 ~ scales::percent(x, accuracy = 0.1),
    TRUE ~ scales::percent(x, accuracy = 1)
  )
}

burden_caf_quantiles <- c(0.10, 0.25, 0.50, 0.75, 0.90)
burden_caf_display_values <- as.numeric(quantile(plof_caf, probs = burden_caf_quantiles, na.rm = TRUE, names = FALSE)) %>%
  signif(2) %>%
  unique()

meta_sig_plof_burden <- read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_META_gene_signals_Pvalue_Burden_0.001_qced.txt.bgz') %>%
  filter(
    annotation == 'pLoF',
    max_MAF == 0.001,
    Pvalue_Burden < BURDEN_ALPHA
  ) %>%
  select(gene_id, gene_symbol, annotation, phenoname) %>%
  distinct() %>%
  inner_join(
    aou_caf %>% select(gene_id, gene_symbol, annotation, CAF_0.001),
    by = c('gene_id', 'gene_symbol', 'annotation')
  ) %>%
  filter(!is.na(CAF_0.001), CAF_0.001 > 0)

burden_caf_iqr_table <- tibble(
  iqr_bound = c('q1', 'q3'),
  frequency = signif(as.numeric(quantile(meta_sig_plof_burden$CAF_0.001, probs = c(0.25, 0.75), na.rm = TRUE, names = FALSE)), 2)
)
burden_caf_iqr <- burden_caf_iqr_table$frequency
print(paste0('META-significant pLoF burden CAF IQR = ', paste(frequency_percent_label(burden_caf_iqr), collapse = ' - ')))

burden_caf_values <- sort(unique(c(burden_caf_display_values, burden_caf_iqr)))

# Prefer a genome-wide ACAF/variant frequency export here if one is available. The signal summary
# is used as a lightweight tentative source so the script can run with current paper-prep artifacts.
meta_acaf <- read_gcs_fast('gs://aou_wlu/v8_analysis/paper_preparation/summary/aou_v8_META_ACAF_signals_qced.txt.bgz')
acaf_maf <- meta_acaf %>%
  mutate(MAF = pmin(AF_Allele2, 1 - AF_Allele2)) %>%
  filter(!is.na(MAF), MAF > 0, MAF <= 0.5) %>%
  pull(MAF)

acaf_signal_maf_range <- range(acaf_maf, na.rm = TRUE)
print(paste0('Significant AxA ACAF MAF range = ', paste(frequency_percent_label(acaf_signal_maf_range), collapse = ' - ')))
acaf_signal_maf_iqr_table <- tibble(
  iqr_bound = c('q1', 'q3'),
  frequency = signif(as.numeric(quantile(acaf_maf, probs = c(0.25, 0.75), na.rm = TRUE, names = FALSE)), 2)
)
acaf_signal_maf_iqr <- acaf_signal_maf_iqr_table$frequency
print(paste0('Significant AxA ACAF MAF IQR = ', paste(frequency_percent_label(acaf_signal_maf_iqr), collapse = ' - ')))

gwas_maf_display_values <- c(0.0001, 0.001, 0.01, 0.10, 0.50)
gwas_maf_values <- sort(unique(c(gwas_maf_display_values, acaf_signal_maf_iqr)))

burden_surface_caf_values <- as.numeric(quantile(plof_caf, probs = seq(0.05, 0.95, by = 0.05), na.rm = TRUE, names = FALSE)) %>%
  signif(2) %>%
  unique()
gwas_surface_maf_values <- 10^seq(log10(0.0001), log10(0.50), length.out = 25) %>%
  signif(2) %>%
  unique()

trend_pvalue <- function(x_case, x_control, x2_case, x2_control, n_case, n_control) {
  n <- n_case + n_control
  x_sum <- x_case + x_control
  x2_sum <- x2_case + x2_control
  x_bar <- x_sum / n
  sxx <- x2_sum - n * x_bar^2
  expected_case_x <- n_case * x_bar
  variance <- (n_case * n_control / n) * sxx / (n - 1)
  pval <- rep(1, length(variance))
  keep <- is.finite(variance) & variance > 0
  z <- (x_case[keep] - expected_case_x[keep]) / sqrt(variance[keep])
  pval[keep] <- 2 * pnorm(-abs(z))
  pval
}

simulate_burden_power <- function(n_cases, control_case_ratio, caf, odds_ratio, alpha, n_reps) {
  n_controls <- round(n_cases * control_case_ratio)
  p_control <- caf_to_carrier_probability(caf)
  p_case <- odds_ratio * p_control / (1 - p_control + odds_ratio * p_control)
  x_case <- rbinom(n_reps, n_cases, p_case)
  x_control <- rbinom(n_reps, n_controls, p_control)
  pval <- trend_pvalue(
    x_case = x_case,
    x_control = x_control,
    x2_case = x_case,
    x2_control = x_control,
    n_case = n_cases,
    n_control = n_controls
  )
  mean(pval < alpha, na.rm = TRUE)
}

simulate_gwas_power <- function(n_cases, control_case_ratio, maf, odds_ratio, alpha, n_reps) {
  n_controls <- round(n_cases * control_case_ratio)
  p0 <- c((1 - maf)^2, 2 * maf * (1 - maf), maf^2)
  p1 <- p0 * odds_ratio^(0:2)
  p1 <- p1 / sum(p1)
  control_counts <- rmultinom(n_reps, n_controls, p0)
  case_counts <- rmultinom(n_reps, n_cases, p1)
  x_control <- control_counts[2, ] + 2 * control_counts[3, ]
  x_case <- case_counts[2, ] + 2 * case_counts[3, ]
  x2_control <- control_counts[2, ] + 4 * control_counts[3, ]
  x2_case <- case_counts[2, ] + 4 * case_counts[3, ]
  pval <- trend_pvalue(
    x_case = x_case,
    x_control = x_control,
    x2_case = x2_case,
    x2_control = x2_control,
    n_case = n_cases,
    n_control = n_controls
  )
  mean(pval < alpha, na.rm = TRUE)
}

interpolate_detectable_or <- function(power_table, target = POWER_TARGET) {
  power_table %>%
    arrange(odds_ratio) %>%
    mutate(power_monotone = cummax(power)) %>%
    dplyr::summarize(
      detectable_or = {
        if (all(power_monotone < target, na.rm = TRUE)) {
          NA_real_
        } else if (first(power_monotone) >= target) {
          first(odds_ratio)
        } else {
          idx <- which(power_monotone >= target)[1]
          approx(
            x = power_monotone[c(idx - 1, idx)],
            y = odds_ratio[c(idx - 1, idx)],
            xout = target,
            ties = 'ordered'
          )$y
        }
      },
      .groups = 'drop'
    )
}

run_power_grid <- function(grid, or_grid, simulate_fun, alpha, n_reps) {
  grid %>%
    tidyr::crossing(odds_ratio = or_grid) %>%
    rowwise() %>%
    mutate(
      power = simulate_fun(
        n_cases = n_cases,
        control_case_ratio = median_control_case_ratio,
        frequency = frequency,
        odds_ratio = odds_ratio,
        alpha = alpha,
        n_reps = n_reps
      )
    ) %>%
    ungroup()
}

cache_matches_grid <- function(power, grid, or_grid) {
  expected <- grid %>%
    tidyr::crossing(odds_ratio = or_grid) %>%
    mutate(cache_key = paste(n_cases, signif(frequency, 15), odds_ratio, sep = ':')) %>%
    pull(cache_key)
  observed <- power %>%
    mutate(cache_key = paste(n_cases, signif(frequency, 15), odds_ratio, sep = ':')) %>%
    pull(cache_key)
  all(expected %in% observed)
}

load_or_run_power_grid <- function(path, grid, or_grid, simulate_fun, alpha, n_reps) {
  if (file.exists(path.expand(path)) && !FORCE_RECOMPUTE) {
    power <- read_tsv(path, show_col_types = FALSE)
    if (cache_matches_grid(power, grid, or_grid)) {
      power
    } else {
      power <- run_power_grid(grid, or_grid, simulate_fun, alpha, n_reps)
      write_tsv(power, path)
      power
    }
  } else {
    power <- run_power_grid(grid, or_grid, simulate_fun, alpha, n_reps)
    write_tsv(power, path)
    power
  }
}

simulate_burden_power_wrapped <- function(n_cases, control_case_ratio, frequency, odds_ratio, alpha, n_reps) {
  simulate_burden_power(n_cases, control_case_ratio, frequency, odds_ratio, alpha, n_reps)
}

simulate_gwas_power_wrapped <- function(n_cases, control_case_ratio, frequency, odds_ratio, alpha, n_reps) {
  simulate_gwas_power(n_cases, control_case_ratio, frequency, odds_ratio, alpha, n_reps)
}

burden_curve_grid <- tidyr::crossing(n_cases = case_grid, frequency = burden_caf_values)
burden_surface_grid <- tidyr::crossing(n_cases = case_grid, frequency = burden_surface_caf_values)
gwas_curve_grid <- tidyr::crossing(n_cases = case_grid, frequency = gwas_maf_values)
gwas_surface_grid <- tidyr::crossing(n_cases = case_grid, frequency = gwas_surface_maf_values)

burden_curve_power <- load_or_run_power_grid(
  power_cache_path('burden_curve_power'),
  burden_curve_grid, burden_or_grid, simulate_burden_power_wrapped, BURDEN_ALPHA, N_REPS
)
burden_surface_power <- load_or_run_power_grid(
  power_cache_path('burden_surface_power'),
  burden_surface_grid, burden_or_grid, simulate_burden_power_wrapped, BURDEN_ALPHA, N_REPS
)
gwas_curve_power <- load_or_run_power_grid(
  power_cache_path('gwas_curve_power'),
  gwas_curve_grid, gwas_or_grid, simulate_gwas_power_wrapped, GWAS_ALPHA, N_REPS
)
gwas_surface_power <- load_or_run_power_grid(
  power_cache_path('gwas_surface_power'),
  gwas_surface_grid, gwas_or_grid, simulate_gwas_power_wrapped, GWAS_ALPHA, N_REPS
)

burden_curve_mde <- burden_curve_power %>%
  group_by(n_cases, frequency) %>%
  interpolate_detectable_or() %>%
  mutate(
    control_carrier_probability = caf_to_carrier_probability(frequency),
    frequency_label = paste0('CAF = ', frequency_percent_label(frequency))
  ) %>%
  mutate(frequency_label = factor(frequency_label, levels = paste0('CAF = ', frequency_percent_label(sort(unique(burden_curve_power$frequency))))))

burden_curve_plot <- burden_curve_mde %>%
  filter(frequency %in% burden_caf_display_values) %>%
  group_by(frequency) %>%
  filter(sum(!is.na(detectable_or)) >= 2) %>%
  ungroup()

burden_curve_iqr <- burden_curve_mde %>%
  inner_join(burden_caf_iqr_table, by = 'frequency') %>%
  select(n_cases, iqr_bound, detectable_or) %>%
  pivot_wider(names_from = iqr_bound, values_from = detectable_or) %>%
  mutate(ymin = pmin(q1, q3),
         ymax = pmax(q1, q3)) %>%
  filter(is.finite(ymin), is.finite(ymax))

burden_surface_mde <- burden_surface_power %>%
  group_by(n_cases, frequency) %>%
  interpolate_detectable_or() %>%
  mutate(control_carrier_probability = caf_to_carrier_probability(frequency))

gwas_curve_mde <- gwas_curve_power %>%
  group_by(n_cases, frequency) %>%
  interpolate_detectable_or() %>%
  mutate(frequency_label = paste0('MAF = ', frequency_percent_label(frequency))) %>%
  mutate(frequency_label = factor(frequency_label, levels =  paste0('MAF = ', frequency_percent_label(sort(unique(gwas_maf_display_values))))))

gwas_curve_plot <- gwas_curve_mde %>%
  filter(frequency %in% gwas_maf_display_values) %>%
  group_by(frequency) %>%
  filter(sum(!is.na(detectable_or)) >= 2) %>%
  ungroup()

gwas_curve_iqr <- gwas_curve_mde %>%
  inner_join(acaf_signal_maf_iqr_table, by = 'frequency') %>%
  select(n_cases, iqr_bound, detectable_or) %>%
  pivot_wider(names_from = iqr_bound, values_from = detectable_or) %>%
  mutate(ymin = pmin(q1, q3),
         ymax = pmax(q1, q3)) %>%
  filter(is.finite(ymin), is.finite(ymax))

gwas_surface_mde <- gwas_surface_power %>%
  group_by(n_cases, frequency) %>%
  interpolate_detectable_or()

write_tsv(burden_curve_mde, power_cache_path('burden_curve_mde'))
write_tsv(burden_surface_mde, power_cache_path('burden_surface_mde'))
write_tsv(gwas_curve_mde, power_cache_path('gwas_curve_mde'))
write_tsv(gwas_surface_mde, power_cache_path('gwas_surface_mde'))

power_theme <- themes +
  axa_themes +
  theme(
    legend.position = 'top',
    strip.text = element_text(size = 12, face = 'bold'),
    axis.text = element_text(size =12),
    axis.text.x = element_text(angle = 30, hjust = 1),
    title = element_text(size = 14), legend.text = element_text(size = 10)
  )

p_burden_curve <- burden_curve_plot %>%
  ggplot(aes(x = n_cases, y = detectable_or, color = frequency_label, group = frequency)) +
  geom_ribbon(data = burden_curve_iqr, aes(x = n_cases, ymin = ymin, ymax = ymax),
              inherit.aes = FALSE, fill = 'grey70', alpha = 0.25) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.8) +
  scale_x_log10(labels = comma, breaks = case_grid) +
  scale_y_continuous(labels = scales::number_format(accuracy = 1)) +
  # scale_color_viridis_d(name = NULL, option = 'D', end = 0.85) +
  scale_color_carto_d(name = NULL,palette = "Fall") +
  labs(
    x = 'Number of cases',
    y = 'Minimum detectable pLoF carrier OR'
  ) + power_theme +
  guides(color = guide_legend(nrow = 2))
p_burden_curve

p_burden_surface <- burden_surface_mde %>%
  ggplot(aes(x = n_cases, y = frequency, fill = detectable_or)) +
  geom_tile() +
   # geom_contour(aes(z = detectable_or), breaks = c(1.5, 2, 3), color = 'white', linewidth = 0.35, na.rm = TRUE) +
  scale_x_log10(labels = comma, breaks = case_grid) +
  scale_y_log10(labels = frequency_percent_label) +
  # scale_fill_viridis_c(name = 'Detectable OR', option = 'C', na.value = 'grey90') +
  scale_fill_carto_c(name = 'Detectable OR', palette = "Sunset", direction = -1) +
  labs(
    x = 'Number of cases',
    y = 'pLoF CAF',
    # title = 'RVAS N x CAF'
  ) +
  power_theme
p_burden_surface

p_gwas_curve <- gwas_curve_plot %>%
  ggplot(aes(x = n_cases, y = detectable_or, color = frequency_label, group = frequency)) +
  geom_ribbon(data = gwas_curve_iqr, aes(x = n_cases, ymin = ymin, ymax = ymax),
              inherit.aes = FALSE, fill = 'grey70', alpha = 0.25) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.8) +
  scale_x_log10(labels = comma, breaks = case_grid) +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.01)) +
  # scale_color_viridis_d(name = NULL, option = 'D', end = 0.85) +
  scale_color_carto_d(name = NULL,palette = "Fall") +
  labs(
    x = 'Number of cases',
    y = 'Minimum detectable per-allele OR',
    # title = 'GWAS single variant'
  ) +
  power_theme +
  guides(color = guide_legend(nrow = 2, reverse = T))

p_gwas_surface <- gwas_surface_mde %>%
  ggplot(aes(x = n_cases, y = frequency, fill = detectable_or)) +
  geom_tile() +
  # geom_contour(aes(z = detectable_or), breaks = c(1.05, 1.1, 1.2, 1.5, 2), color = 'white', linewidth = 0.35, na.rm = TRUE) +
  scale_x_log10(labels = comma, breaks = case_grid) +
  scale_y_log10(labels = frequency_percent_label, breaks = c(0.0001, 0.001, 0.01, 0.10, 0.50)) +
  # scale_fill_viridis_c(name = 'Detectable OR', option = 'C', na.value = 'grey90') +
  scale_fill_carto_c(name = 'Detectable OR', palette = "Sunset", direction = -1) +
  labs(
    x = 'Number of cases',
    y = 'MAF',
    # title = 'GWAS N x MAF'
  ) +
  power_theme

supp_figure_27_power <- ggpubr::ggarrange(
  p_burden_curve,
  p_burden_surface,
  p_gwas_curve,
  p_gwas_surface,
  labels = c('a', 'b', 'c', 'd'),
  ncol = 2,
  nrow = 2,
  font.label = list(size = 15, color = 'black', face = 'bold', family = 'Arial'), vjust=1.2
)

output_figure(supp_figure_27_power, 'supplement', 'supp_figure_27_power_analysis', height = 8, width = 10)
