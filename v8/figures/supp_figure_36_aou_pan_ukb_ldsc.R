# Supplementary Figure 36. SNP heritability and genetic correlation.
source('~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')

# Cross-biobank comparison of EUR SNP heritability and genetic correlation for
# exactly mapped AoU/Pan-UKB phenotypes. h2 is compared on the observed scale
# because that is the common scale available for all traits. For binary traits,
# observed-scale h2 depends on sample ascertainment; it is not interchangeable
# with liability-scale h2 (Lee et al., AJHG 2011; doi:10.1016/j.ajhg.2011.02.002).
# Genetic correlations were estimated with cross-trait LDSC (Bulik-Sullivan et
# al., Nature Genetics 2015; doi:10.1038/ng.3406).

ldsc_data_dir <- path.expand(
  '~/Dropbox (Partners HealthCare)/aou_v8/data/LDSC'
)
ldsc_supp_cache_dir <- path.expand(
  '~/Dropbox (Partners HealthCare)/aou_v8/data/cache/supp_figure_x_aou_pan_ukb_ldsc'
)
h2_path <- file.path(
  ldsc_data_dir,
  'aou_pan_ukb_h2.aou_pan_ukb.h2_comparison.tsv'
)
rg_path <- file.path(
  ldsc_data_dir,
  'aou_pan_ukb_all.aou_pan_ukb.rg.tsv'
)
h2_all_ancestries_path <- file.path(
  path.expand('~/Dropbox (Partners HealthCare)/aou_v8/tables'),
  'supplementary_data_x_ldsc_snp_heritability_aou.tsv'
)
REFRESH_AOU_PANUKB_LDSC_CACHE <- FALSE
GWAS_LOCUS_WINDOW_BP <- 500000
GWAS_PVALUE_THRESHOLD <- 5e-8

required_paths <- c(h2_path, rg_path, h2_all_ancestries_path)
missing_paths <- required_paths[!file.exists(required_paths)]
if (length(missing_paths) > 0) {
  stop('Missing LDSC input file(s): ', paste(missing_paths, collapse = ', '))
}

code_col_types <- readr::cols(
  aou_phenotype = readr::col_character(),
  ukb_phenocode = readr::col_character(),
  .default = readr::col_guess()
)

h2_comparison <- readr::read_tsv(
  h2_path, na = c('', 'NA', 'nan'), show_col_types = FALSE,
  col_types = code_col_types
)
rg_comparison <- readr::read_tsv(
  rg_path, na = c('', 'NA', 'nan'), show_col_types = FALSE,
  col_types = code_col_types
)
h2_all_ancestries <- readr::read_tsv(
  h2_all_ancestries_path,
  na = c('', 'NA', 'nan'),
  show_col_types = FALSE,
  col_types = readr::cols(
    phenotype = readr::col_character(),
    ancestry_or_META = readr::col_character(),
    phenotype_category = readr::col_character(),
    .default = readr::col_guess()
  )
)

ldsc_comparison <- h2_comparison %>%
  left_join(
    rg_comparison %>%
      select(
        aou_phenotype, ukb_phenocode,
        n_cases_ukb_eur, n_controls_ukb_eur,
        rg_status = status, rg, rg_se, rg_z = z, rg_p = p,
        rg_h2_aou = h2_aou, rg_h2_aou_se = h2_aou_se,
        rg_h2_panukb = h2_panukb,
        rg_h2_panukb_se = h2_panukb_se,
        gcov_intercept, gcov_intercept_se, rg_log = log
      ),
    by = c('aou_phenotype', 'ukb_phenocode')
  ) %>%
  mutate(
    trait_type = if_else(
      is.finite(n_controls_ukb_eur) & n_controls_ukb_eur > 0,
      'Binary', 'Quantitative'
    ),
    trait_type = factor(trait_type, levels = c('Binary', 'Quantitative')),
    panukb_h2_qc = if_else(
      tolower(as.character(panukb_qc_eur)) %in% c('true', 't', '1'),
      'Pass', 'Does not pass'
    ),
    panukb_h2_qc = factor(
      panukb_h2_qc, levels = c('Pass', 'Does not pass')
    ),
    h2_difference = aou_h2_observed - panukb_h2_observed,
    h2_difference_se = sqrt(
      aou_h2_observed_se^2 + panukb_h2_observed_se^2
    ),
    h2_difference_z = h2_difference / h2_difference_se,
    h2_finite = is.finite(aou_h2_observed) &
      is.finite(aou_h2_observed_se) &
      is.finite(panukb_h2_observed) &
      is.finite(panukb_h2_observed_se),
    rg_finite = is.finite(rg) & is.finite(rg_se),
    phenotype_label = stringr::str_squish(ukb_description)
  )

if (anyDuplicated(ldsc_comparison[c('aou_phenotype', 'ukb_phenocode')])) {
  stop('AoU/Pan-UKB LDSC inputs are not one row per exact phenotype mapping.')
}

safe_cor <- function(x, y, method) {
  complete <- is.finite(x) & is.finite(y)
  if (sum(complete) < 3) return(NA_real_)
  unname(stats::cor(x[complete], y[complete], method = method))
}

safe_effect_cor <- function(x, y, method = 'spearman', minimum_n = 3) {
  complete <- is.finite(x) & is.finite(y)
  if (sum(complete) < minimum_n) return(NA_real_)
  unname(stats::cor(x[complete], y[complete], method = method))
}

ldsc_cache_path <- function(cache_name) {
  file.path(ldsc_supp_cache_dir, paste0(cache_name, '.rds'))
}

read_or_create_ldsc_cache <- function(
    cache_name, expr, refresh = REFRESH_AOU_PANUKB_LDSC_CACHE
) {
  path <- ldsc_cache_path(cache_name)
  if(!refresh && file.exists(path)) {
    return(readRDS(path))
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  value <- force(expr)
  saveRDS(value, path)
  value
}

read_gcs_ldsc_cached <- function(
    gcs_uri, cache_name, refresh = REFRESH_AOU_PANUKB_LDSC_CACHE
) {
  read_or_create_ldsc_cache(cache_name, read_gcs_fast(gcs_uri), refresh = refresh)
}

annotate_variant_position <- function(data) {
  if('locus' %in% colnames(data)) {
    data <- data %>%
      separate(locus, into = c('chromosome', 'BP'), sep = ':', remove = FALSE, convert = TRUE)
  } else if('SNP' %in% colnames(data)) {
    data <- data %>%
      separate(SNP, into = c('chromosome', 'BP', 'ref', 'alt'), sep = ':', remove = FALSE, convert = TRUE)
  } else if(all(c('CHR', 'POS') %in% colnames(data))) {
    data <- data %>%
      mutate(chromosome = CHR, BP = POS)
  } else if(all(c('chr', 'pos') %in% colnames(data))) {
    data <- data %>%
      mutate(chromosome = chr, BP = pos)
  } else {
    stop('No recognizable variant position fields found; expected locus, SNP, CHR/POS, or chr/pos.')
  }

  data %>%
    mutate(
      chromosome = str_remove(as.character(chromosome), '^chr'),
      BP = as.numeric(BP),
      bin_start = (BP %/% GWAS_LOCUS_WINDOW_BP) * GWAS_LOCUS_WINDOW_BP
    )
}

h2_qc_data <- ldsc_comparison %>%
  filter(h2_finite, panukb_h2_qc == 'Pass')
rg_finite_data <- ldsc_comparison %>%
  filter(rg_finite)

h2_summary <- bind_rows(
  h2_qc_data %>% mutate(summary_group = as.character(trait_type)),
  h2_qc_data %>% mutate(summary_group = 'All')
) %>%
  group_by(summary_group) %>%
  dplyr::summarise(
    n_phenotypes = n(),
    h2_pearson = safe_cor(
      aou_h2_observed, panukb_h2_observed, 'pearson'
    ),
    h2_spearman = safe_cor(
      aou_h2_observed, panukb_h2_observed, 'spearman'
    ),
    median_h2_aou = median(aou_h2_observed, na.rm = TRUE),
    median_h2_panukb = median(panukb_h2_observed, na.rm = TRUE),
    median_h2_difference = median(h2_difference, na.rm = TRUE),
    .groups = 'drop'
  )

rg_summary <- bind_rows(
  rg_finite_data %>% mutate(summary_group = as.character(trait_type)),
  rg_finite_data %>% mutate(summary_group = 'All')
) %>%
  group_by(summary_group) %>%
  dplyr::summarise(
    n_phenotypes = n(),
    median_rg = median(rg, na.rm = TRUE),
    q1_rg = quantile(rg, 0.25, na.rm = TRUE),
    q3_rg = quantile(rg, 0.75, na.rm = TRUE),
    n_nominal_rg = sum(rg_p < 0.05, na.rm = TRUE),
    .groups = 'drop'
  )

trait_colors <- c('Binary' = '#334195', 'Quantitative' = '#d56f3e')

# Use identical limits on both h2 axes. Besides preserving the interpretation
# of the y=x line, this prevents coord_equal() from narrowing panel a when the
# automatically selected x and y ranges differ.
h2_axis_range <- range(
  c(
    ldsc_comparison$aou_h2_observed[ldsc_comparison$h2_finite],
    ldsc_comparison$panukb_h2_observed[ldsc_comparison$h2_finite]
  ),
  finite = TRUE
)
h2_axis_padding <- 0.04 * diff(h2_axis_range)
h2_axis_limits <- c(
  min(0, h2_axis_range[[1L]]) - h2_axis_padding,
  h2_axis_range[[2L]] + h2_axis_padding
)

h2_labels <- ldsc_comparison %>%
  dplyr::filter(h2_finite, is.finite(h2_difference)) %>%
  # Label the visually most extreme departures from the y=x identity line.
  # Ranking by the raw difference avoids selecting highly precise points that
  # are statistically unusual but remain buried in the central point cloud.
  dplyr::arrange(dplyr::desc(abs(h2_difference))) %>%
  dplyr::slice_head(n = 8) %>%
  dplyr::mutate(
    phenotype_label = stringr::str_trunc(phenotype_label, width = 38)
  )

p_h2_aou_panukb <- ldsc_comparison %>%
  filter(h2_finite) %>%
  ggplot(aes(x = panukb_h2_observed, y = aou_h2_observed)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.35) +
  geom_point(color = 'grey75', alpha = 0.35, size = 1) +
  geom_point(
    data = . %>% filter(panukb_h2_qc == 'Pass'),
    aes(color = trait_type), alpha = 0.85, size = 1.8
  ) +
  ggrepel::geom_text_repel(
    data = h2_labels,
    aes(label = phenotype_label),
    color = 'grey25', size = 2.4, max.overlaps = 12,
    min.segment.length = 0, show.legend = FALSE
  ) +
  scale_color_manual(name = NULL, values = trait_colors, drop = FALSE) +
  coord_equal(
    xlim = h2_axis_limits, ylim = h2_axis_limits, expand = FALSE
  ) +
  labs(
    x = expression(paste('Pan-UKB EUR observed-scale ', h[SNP]^2)),
    y = expression(paste('AoU EUR observed-scale ', h[SNP]^2))
  ) +
  themes + axa_themes +
  theme(legend.position = 'top')

rg_plot_data <- rg_finite_data %>%
  dplyr::arrange(rg) %>%
  dplyr::mutate(phenotype_rank = dplyr::row_number())

p_rg_aou_panukb <- rg_plot_data %>%
  ggplot(aes(x = phenotype_rank, y = rg)) +
  geom_hline(yintercept = 0, linetype = 3, color = 'grey60') +
  geom_hline(yintercept = 1, linetype = 2, color = 'grey35') +
  geom_errorbar(
    aes(ymin = rg - 1.96 * rg_se, ymax = rg + 1.96 * rg_se,
        color = trait_type, alpha = panukb_h2_qc),
    width = 0, linewidth = 0.25
  ) +
  geom_point(
    aes(color = trait_type, alpha = panukb_h2_qc), size = 1.2
  ) +
  scale_color_manual(name = NULL, values = trait_colors, drop = FALSE) +
  scale_alpha_manual(
    name = 'Pan-UKB h2 QC',
    values = c('Pass' = 0.9, 'Does not pass' = 0.2), drop = FALSE
  ) +
  coord_cartesian(ylim = c(-1.5, 1.5)) +
  labs(
    x = 'Mapped phenotypes ordered by genetic correlation',
    y = expression(paste('AoU-EUR/Pan-UKB-EUR ', r[g]))
  ) +
  themes + axa_themes +
  theme(
    legend.position = 'top', axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

##########################################################################
# Panel D: observed-scale h2 distributions across AoU ancestry groups.    #
##########################################################################
# Points are medians and intervals are interquartile ranges across finite
# phenotype-level estimates. Median/IQR is used because unconstrained LDSC
# estimates can be negative or otherwise extreme when h2 is weakly estimated.
h2_distribution_ancestry_levels <- c(
  'AFR', 'AMR', 'EAS', 'EUR', 'SAS', 'META'
)
h2_distribution_category_levels <- c(
  'Lab measurements', 'Physical measurements', 'PhecodeX',
  'Prescriptions', 'Self-reported'
)

h2_distribution_data <- h2_all_ancestries %>%
  dplyr::mutate(
    ancestry_or_META = toupper(ancestry_or_META),
    phenotype_category_plot = dplyr::case_when(
      phenotype_category == 'lab_measurement' ~ 'Lab measurements',
      phenotype_category == 'physical_measurement' ~ 'Physical measurements',
      phenotype_category == 'mcc2_phecodex' ~ 'PhecodeX',
      phenotype_category == 'r_drug' ~ 'Prescriptions',
      phenotype_category %in% c('pfhh_survey', 'mhwb_survey') ~
        'Self-reported',
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::filter(
    ancestry_or_META %in% h2_distribution_ancestry_levels,
    !is.na(phenotype_category_plot),
    is.finite(h2)
  ) %>%
  dplyr::mutate(
    ancestry_or_META = factor(
      ancestry_or_META, levels = h2_distribution_ancestry_levels
    ),
    phenotype_category_plot = factor(
      phenotype_category_plot,
      levels = h2_distribution_category_levels
    )
  )

h2_distribution_summary <- h2_distribution_data %>%
  dplyr::group_by(ancestry_or_META, phenotype_category_plot) %>%
  dplyr::summarise(
    n_phenotypes = dplyr::n(),
    median_h2 = stats::median(h2),
    q1_h2 = unname(stats::quantile(h2, 0.25)),
    q3_h2 = unname(stats::quantile(h2, 0.75)),
    .groups = 'drop'
  )

p_h2_ancestry_distribution <- h2_distribution_summary %>%
  ggplot(aes(
    x = ancestry_or_META,
    y = median_h2,
    color = phenotype_category_plot,
    group = phenotype_category_plot
  )) +
  geom_hline(yintercept = 0, linetype = 3, color = 'grey60') +
  geom_errorbar(
    aes(ymin = q1_h2, ymax = q3_h2),
    width = 0,
    linewidth = 0.35,
    position = position_dodge(width = 0.62)
  ) +
  geom_point(
    size = 1.8,
    position = position_dodge(width = 0.62)
  ) +
  scale_color_manual(
    name = NULL,
    values = category_colors[h2_distribution_category_levels],
    breaks = h2_distribution_category_levels,
    drop = FALSE
  ) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
  labs(
    x = NULL,
    y = expression(paste('Median observed-scale ', h[SNP]^2, ' (IQR)'))
  ) +
  themes + axa_themes +
  theme(legend.position = 'top')

##########################################################################
# Panel C: single-variant effect-size concordance.                        #
##########################################################################
# Cohort entries share keyed GRCh38 loci and allele ordering in the
# AoU/Pan-UKB meta-analysis export, so source BETA signs refer to the same
# alternate allele. To keep dense LD neighborhoods from dominating the
# comparison, retain one representative variant per phenotype x test type x
# 500kb locus. These are descriptive, selection-conditioned summaries.
single_variant_effect_any <- read_or_create_ldsc_cache(
  'single_variant_effect_any_annotated_v1',
  {
    bind_rows(
      read_gcs_ldsc_cached(
        'gs://aou_wlu/v8_analysis/aou_ukb_meta/significant_in_any_genome_QC.txt.bgz',
        'significant_in_any_genome_QC'
      ) %>%
        mutate(test_type = 'genome_variant', test_label = 'Genome variants'),
      read_gcs_ldsc_cached(
        'gs://aou_wlu/v8_analysis/aou_ukb_meta/significant_in_any_exome_QC.txt.bgz',
        'significant_in_any_exome_QC'
      ) %>%
        mutate(test_type = 'exome_variant', test_label = 'Exome variants')
    ) %>%
      annotate_variant_position() %>%
      filter(!startsWith(phenoname, 'random'),
             !(phenoname %in% c('PP_928.1', 'PP_932.11')))
  }
) %>%
  mutate(
    aou_sig_calc = !is.na(aou_Pvalue) & aou_Pvalue <= GWAS_PVALUE_THRESHOLD,
    ukb_sig_calc = !is.na(ukb_Pvalue) & ukb_Pvalue <= GWAS_PVALUE_THRESHOLD,
    meta_sig_calc = !is.na(META_Pvalue) & META_Pvalue <= GWAS_PVALUE_THRESHOLD,
    sig_in_any_calc = aou_sig_calc | ukb_sig_calc | meta_sig_calc
  ) %>%
  filter(sig_in_any_calc)

single_variant_effect_loci <- single_variant_effect_any %>%
  filter(
    is.finite(aou_BETA), is.finite(ukb_BETA),
    is.finite(aou_SE), is.finite(ukb_SE),
    aou_SE > 0, ukb_SE > 0,
    aou_BETA != 0, ukb_BETA != 0
  ) %>%
  mutate(
    selection_p = pmin(aou_Pvalue, ukb_Pvalue, META_Pvalue, na.rm = TRUE)
  ) %>%
  group_by(test_type, test_label, phenoname, chromosome, bin_start) %>%
  slice_min(order_by = selection_p, n = 1, with_ties = FALSE) %>%
  ungroup()

single_variant_effect_concordance <- single_variant_effect_loci %>%
  group_by(test_type, test_label, phenoname, description, trait_type) %>%
  dplyr::summarise(
    n_independent_loci = n(),
    beta_sign_concordance = mean(sign(aou_BETA) == sign(ukb_BETA)),
    beta_spearman = safe_effect_cor(aou_BETA, ukb_BETA, 'spearman'),
    beta_pearson = safe_effect_cor(aou_BETA, ukb_BETA, 'pearson'),
    .groups = 'drop'
  ) %>%
  mutate(beta_sign_concordance_pct = 100 * beta_sign_concordance)

single_variant_effect_overall <- single_variant_effect_loci %>%
  group_by(test_type, test_label) %>%
  dplyr::summarise(
    n_phenotypes = n_distinct(phenoname),
    n_independent_loci = n(),
    beta_sign_concordance_pct = 100 * mean(sign(aou_BETA) == sign(ukb_BETA)),
    pooled_beta_spearman = safe_effect_cor(aou_BETA, ukb_BETA, 'spearman'),
    .groups = 'drop'
  )

write_tsv(
  single_variant_effect_concordance,
  paste0(
    '~/Dropbox (Partners HealthCare)/aou_v8/tables/',
    'supplementary_data_aou_pan_ukb_single_variant_effect_concordance.tsv'
  )
)

single_variant_effect_plot_data <- single_variant_effect_concordance %>%
  dplyr::filter(n_independent_loci >= 3, is.finite(beta_spearman)) %>%
  dplyr::mutate(
    trait_type_normalized = tolower(as.character(trait_type)),
    trait_type_plot = dplyr::case_when(
      stringr::str_detect(trait_type_normalized, 'binary') ~ 'Binary',
      stringr::str_detect(
        trait_type_normalized, 'continuous|biomarker'
      ) ~ 'Quantitative',
      TRUE ~ NA_character_
    )
  )

if(anyNA(single_variant_effect_plot_data$trait_type_plot)) {
  unknown_trait_types <- unique(
    single_variant_effect_plot_data$trait_type[
      is.na(single_variant_effect_plot_data$trait_type_plot)
    ]
  )
  stop(
    'Unrecognized single-variant trait type(s): ',
    paste(unknown_trait_types, collapse = ', ')
  )
}

if(nrow(single_variant_effect_plot_data) > 0) {
  p_single_variant_effect_concordance <- single_variant_effect_plot_data %>%
    ggplot(aes(
      x = beta_spearman,
      y = beta_sign_concordance_pct,
      size = n_independent_loci,
      color = trait_type_plot
    )) +
    geom_vline(xintercept = 0, linetype = 3, color = 'grey60') +
    geom_hline(yintercept = 50, linetype = 3, color = 'grey60') +
    geom_point(alpha = 0.7) +
    facet_grid(~test_label) +
    scale_color_manual(
      name = NULL,
      values = c('Binary' = '#334195', 'Quantitative' = '#d56f3e')
    ) +
    scale_size_continuous(name = 'Independent loci', range = c(1.5, 6)) +
    scale_x_continuous(limits = c(-1, 1)) +
    scale_y_continuous(limits = c(0, 100), labels = function(x) paste0(x, '%')) +
    labs(
      x = 'Within-phenotype AoU/UKB effect-size Spearman correlation',
      y = 'Effect-direction concordance'
    ) +
    themes + axa_themes +
    theme(legend.position = 'top')
} else {
  p_single_variant_effect_concordance <- ggplot() +
    annotate('text', x = 0.5, y = 0.5,
             label = 'No phenotype has >=3 finite AoU/UKB effect-size pairs',
             size = 5, color = 'grey30') +
    xlim(0, 1) +
    ylim(0, 1) +
    theme_void()
}

panel_label_args <- list(
  label_size = 16,
  label_fontface = 'bold',
  label_fontfamily = 'Arial',
  label_colour = 'black',
  hjust = 0,
  vjust = 1
)

p_aou_panukb_ldsc_top <- do.call(
  cowplot::plot_grid,
  c(
    list(
      p_h2_aou_panukb,
      p_rg_aou_panukb,
      labels = c('a', 'b'),
      ncol = 2,
      rel_widths = c(1, 1.15)
    ),
    panel_label_args
  )
)

p_aou_panukb_ldsc_middle <- do.call(
  cowplot::plot_grid,
  c(
    list(
      p_single_variant_effect_concordance,
      labels = 'c',
      ncol = 1
    ),
    panel_label_args
  )
)

p_aou_panukb_ldsc_bottom <- do.call(
  cowplot::plot_grid,
  c(
    list(
      p_h2_ancestry_distribution,
      labels = 'd',
      ncol = 1
    ),
    panel_label_args
  )
)

supp_figure_36_aou_panukb_ldsc <- cowplot::plot_grid(
  p_aou_panukb_ldsc_top,
  p_aou_panukb_ldsc_middle,
  p_aou_panukb_ldsc_bottom,
  ncol = 1,
  rel_heights = c(1, 0.9, 0.9)
)

output_figure(
  supp_figure_36_aou_panukb_ldsc,
  folder = 'supplement',
  name = 'supp_figure_36_aou_pan_ukb_ldsc',
  height = 12,
  width = 11
)

# Standalone exports without embedded panel letters, preserving the assembled figure's
# approximate per-panel dimensions.
ldsc_panel_plots <- list(
  a = p_h2_aou_panukb,
  b = p_rg_aou_panukb,
  c = p_single_variant_effect_concordance,
  d = p_h2_ancestry_distribution
)
ldsc_panel_sizes <- list(
  a = c(height = 4.25, width = 5.25),
  b = c(height = 4.25, width = 5.75),
  c = c(height = 4.25, width = 11),
  d = c(height = 4.25, width = 11)
)
for (panel_label in names(ldsc_panel_plots)) {
  output_figure(
    ldsc_panel_plots[[panel_label]],
    folder = 'supplement',
    name = paste0('supp_figure_36_aou_pan_ukb_ldsc_', panel_label),
    height = ldsc_panel_sizes[[panel_label]][['height']],
    width = ldsc_panel_sizes[[panel_label]][['width']]
  )
}

write_tsv(
  ldsc_comparison,
  '~/Dropbox (Partners HealthCare)/aou_v8/tables/supplementary_data_aou_pan_ukb_ldsc.tsv'
)

cat('\n=== AoU EUR versus Pan-UKB EUR observed-scale h2 (Pan-UKB h2-QC pass) ===\n')
print(as_tibble(h2_summary), n = Inf)
cat(sprintf(
  paste0(
    'Panel a summary formerly shown as a subtitle: colored points pass ',
    'Pan-UKB manifest qcflags.pass_all; Pearson r = %.2f (N = %d).\n'
  ),
  h2_summary$h2_pearson[h2_summary$summary_group == 'All'],
  h2_summary$n_phenotypes[h2_summary$summary_group == 'All']
))
cat('\n=== AoU EUR versus Pan-UKB EUR genetic correlation ===\n')
print(as_tibble(rg_summary), n = Inf)
cat(sprintf(
  paste0(
    'Panel b summary formerly shown as a subtitle: median rg = %.2f ',
    '[IQR %.2f, %.2f]; N = %d finite estimates.\n'
  ),
  rg_summary$median_rg[rg_summary$summary_group == 'All'],
  rg_summary$q1_rg[rg_summary$summary_group == 'All'],
  rg_summary$q3_rg[rg_summary$summary_group == 'All'],
  rg_summary$n_phenotypes[rg_summary$summary_group == 'All']
))
cat(sprintf(
  '\nLDSC rg was finite for %d/%d exact phenotype mappings.\n',
  sum(ldsc_comparison$rg_finite), nrow(ldsc_comparison)
))

cat('\n=== AoU/UKB single-variant effect-size concordance ===\n')
cat('One representative variant per phenotype, test type, and 500kb locus; summaries are conditioned on significance in AoU, UKB, or META.\n')
print(as_tibble(single_variant_effect_overall), n = Inf)
cat('\nPanel c plotted phenotype counts by test and trait type:\n')
print(
  single_variant_effect_plot_data %>%
    dplyr::count(test_label, trait_type_plot, name = 'n_phenotypes') %>%
    dplyr::arrange(test_label, trait_type_plot),
  n = Inf
)

cat('\n=== AoU observed-scale h2 distributions across ancestry groups and META ===\n')
cat('Panel d points are medians and error bars are interquartile ranges.\n')
print(as_tibble(h2_distribution_summary), n = Inf)
