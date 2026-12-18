# Supplementary Figure 37. Cross-biobank burden signal components.
source(if (file.exists('R/constants.R')) 'R/constants.R' else '~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')
supp_only <- identical(Sys.getenv('AOU_SUPP_ONLY'), '1')

library(stringr)
library(locusviz)

figure4a_threshold <- 1e-10
# Both gene tests model increasing dosage of qualifying alternate alleles in
# the same gene and mask. Unlike a single-variant analysis, a burden test has no
# single effect allele to strand-flip; the shared orientation is increasing
# alternate-allele burden.
burden_effect_direction <- 'Increasing qualifying alternate-allele burden'
stouffer_z_definition <- '-qnorm(min(P_Burden, 0.99) / 2) * sign(BETA_Burden)'
comparison_path_001 <- paste0(
  'gs://aou_wlu/v8_analysis/revision_v1/',
  'significant_in_any_burden_0.001.txt.bgz'
)
comparison_path_01 <- paste0(
  'gs://aou_wlu/v8_analysis/revision_v1/',
  'significant_in_any_burden_0.01.txt.bgz'
)

meta_components_001_raw <- read_gcs_fast(comparison_path_001) %>%
  dplyr::filter(annotation != 'pLoF;missenseLC')
companion_components_01_raw <- read_gcs_fast(comparison_path_01) %>%
  dplyr::filter(annotation != 'pLoF;missenseLC')

required_component_fields <- c(
  'aou_Pvalue_Burden', 'aou_BETA_Burden',
  'ukb_Pvalue_Burden', 'ukb_BETA_Burden'
)
missing_component_fields_001 <- setdiff(
  required_component_fields, names(meta_components_001_raw)
)
missing_component_fields_01 <- setdiff(
  required_component_fields, names(companion_components_01_raw)
)
if (length(missing_component_fields_001) > 0) {
  stop(
    'The 0.001 comparison table is missing cohort component fields: ',
    paste(missing_component_fields_001, collapse = ', ')
  )
}
if (length(missing_component_fields_01) > 0) {
  stop(
    'The 0.01 comparison table is missing cohort component fields: ',
    paste(missing_component_fields_01, collapse = ', ')
  )
}

# This export has used both upper- and lower-case prefixes across pipeline
# versions. Resolve the cross-biobank burden p-value explicitly.
meta_p_candidates <- c('META_Pvalue_Burden', 'meta_Pvalue_Burden')
meta_p_field <- meta_p_candidates[
  meta_p_candidates %in% names(meta_components_001_raw) &
    meta_p_candidates %in% names(companion_components_01_raw)
][1]
if (is.na(meta_p_field)) {
  stop(
    'No shared cross-biobank meta-analysis p-value was found in the 0.001 ',
    'and 0.01 tables. Expected one of: ',
    paste(meta_p_candidates, collapse = ', ')
  )
}

# Reproduce the Figure 4a association set, including its CAF availability
# requirement. The CAF fields are retained so this data frame can be audited
# directly against the Figure 4a input.
aou_caf <- read_gcs_fast(
  'gs://aou_analysis/v8/data/utils/CAF_pruned/ALL_CAF.txt.bgz'
)
ukb_caf <- read_gcs_fast(
  'gs://aou_analysis/v8/data/utils/CAF_pruned/genebass_gene_caf_500k.txt.bgz'
) %>%
  dplyr::select(gene_symbol = gene_id, annotation, CAF_genebass_01 = CAF) %>%
  dplyr::mutate(
    annotation = if_else(annotation == 'missense|LC', 'missenseLC', annotation)
  )
full_caf <- aou_caf %>%
  merge(ukb_caf, by = c('gene_symbol', 'annotation')) %>%
  dplyr::mutate(max_CAF = pmax(CAF_0.01, CAF_genebass_01))

prepare_figure4a_set <- function(comparison_data) {
  comparison_data %>%
    dplyr::filter(
      ukb_Pvalue_Burden < figure4a_threshold |
        .data[[meta_p_field]] < figure4a_threshold
    ) %>%
    merge(full_caf, by = c('gene_symbol', 'annotation', 'gene_id')) %>%
    # Figure 4a maps these fields to x and y; ggplot cannot render a point if
    # either is missing.
    dplyr::filter(
      !is.na(ukb_Pvalue_Burden),
      !is.na(.data[[meta_p_field]])
    ) %>%
    dplyr::distinct(gene_id, gene_symbol, annotation, phenoname, .keep_all = TRUE)
}

# Figure 4a and all signed-Z summaries use the 0.1% max-MAF results.
meta_components <- prepare_figure4a_set(meta_components_001_raw)
# The companion Figure-4a-style panel alone uses the 1% max-MAF results.
companion_components_01 <- prepare_figure4a_set(companion_components_01_raw)

missing_figure4a_components <- meta_components %>%
  dplyr::filter(
    is.na(aou_Pvalue_Burden) | is.na(ukb_Pvalue_Burden) |
      is.na(aou_BETA_Burden) | is.na(ukb_BETA_Burden)
  )
missing_component_patterns <- missing_figure4a_components %>%
  dplyr::transmute(
    missing_aou_p = is.na(aou_Pvalue_Burden),
    missing_aou_beta = is.na(aou_BETA_Burden),
    missing_ukb_p = is.na(ukb_Pvalue_Burden),
    missing_ukb_beta = is.na(ukb_BETA_Burden)
  ) %>%
  dplyr::count(
    missing_aou_p, missing_aou_beta, missing_ukb_p, missing_ukb_beta,
    name = 'n_associations'
  )
if (nrow(missing_figure4a_components) > 0) {
  warning(
    nrow(missing_figure4a_components),
    ' Figure 4a associations lack an AoU or UKB burden P-value/beta; ',
    'paired component statistics will use complete AoU-UKB pairs.'
  )
  print(missing_component_patterns, n = Inf)
}
message(
  'Figure 4a (max MAF 0.001) associations used for component analysis: ',
  nrow(meta_components)
)
message(
  'Companion max MAF 0.01 associations plotted: ',
  nrow(companion_components_01)
)

description_candidates <- c('description', 'aou_description', 'ukb_description')
description_field <- description_candidates[description_candidates %in% names(meta_components)][1]
if (is.na(description_field)) {
  meta_components <- meta_components %>%
    dplyr::mutate(phenotype_description = phenoname)
} else {
  meta_components <- meta_components %>%
    dplyr::mutate(
      phenotype_description = dplyr::coalesce(.data[[description_field]], phenoname)
    )
}

annotation_labels <- c(
  'pLoF' = 'pLoF',
  'missenseLC' = 'missense|LC',
  'synonymous' = 'Synonymous',
  'pLoF;missenseLC' = 'pLoF|missense|LC'
)
cohort_colors <- c('All of Us' = '#d95f0e', 'UK Biobank' = '#6a51a3')

# Convert each two-sided burden P-value to the unweighted signed Z_i used by
# saige_aou_v8.py before multiplication by sqrt(Neff * 2pq). The 0.99 cap,
# division by two, upper-tail normal quantile, and beta sign match that code.
signed_z <- function(pvalue, beta) {
  pvalue <- pmin(
    pmax(as.numeric(pvalue), .Machine$double.xmin),
    0.99
  )
  stats::qnorm(pvalue / 2, lower.tail = FALSE) * sign(as.numeric(beta))
}

meta_signal_components_wide <- meta_components %>%
  dplyr::mutate(
    annotation = factor(annotation,
                        levels = names(annotation_labels),
                        labels = unname(annotation_labels)),
    phenotype_label = phenotype_description,
    phenotype_label = stringr::str_squish(phenotype_label),
    phenotype_label = stringr::str_trunc(phenotype_label, width = 45),
    association = paste0(phenotype_label, ' | ', gene_symbol),
    # Do not orient each cohort to the meta-analysis sign: that would erase
    # genuine discordance. Both source betas already use the shared increasing-
    # burden direction used by the cross-biobank Stouffer analysis.
    aou_beta_oriented = as.numeric(aou_BETA_Burden),
    ukb_beta_oriented = as.numeric(ukb_BETA_Burden),
    aou_z = signed_z(aou_Pvalue_Burden, aou_beta_oriented),
    ukb_z = signed_z(ukb_Pvalue_Burden, ukb_beta_oriented),
    component_pair_complete = complete.cases(
      aou_Pvalue_Burden, ukb_Pvalue_Burden,
      aou_beta_oriented, ukb_beta_oriented,
      aou_z, ukb_z
    )
  )

# Guard against an accidental sign reversal during signed-Z construction.
z_orientation_valid <- all(
  meta_signal_components_wide$aou_z == 0 |
    sign(meta_signal_components_wide$aou_z) ==
      sign(meta_signal_components_wide$aou_beta_oriented),
  na.rm = TRUE
) && all(
  meta_signal_components_wide$ukb_z == 0 |
    sign(meta_signal_components_wide$ukb_z) ==
      sign(meta_signal_components_wide$ukb_beta_oriented),
  na.rm = TRUE
)
if (!z_orientation_valid) {
  stop('Signed-Z orientation does not match the cohort burden-beta direction.')
}

# Annotation-level comparison of the two cohort components. Spearman
# correlation is used because signed Z scores have long, outlier-prone tails.
meta_component_statistics <- meta_signal_components_wide %>%
  dplyr::group_by(annotation) %>%
  dplyr::summarise(
    effect_direction = burden_effect_direction,
    z_definition = stouffer_z_definition,
    z_scale = 'Unweighted cohort Z_i before sqrt(Neff * 2pq) weighting',
    n_associations = dplyr::n(),
    n_complete_aou_ukb_pairs = sum(component_pair_complete),
    n_missing_aou_or_ukb_component = sum(!component_pair_complete),
    effect_direction_concordance_pct = 100 * mean(
      sign(aou_beta_oriented[component_pair_complete]) ==
        sign(ukb_beta_oriented[component_pair_complete]),
      na.rm = TRUE
    ),
    signed_z_spearman = stats::cor(
      aou_z[component_pair_complete], ukb_z[component_pair_complete],
      method = 'spearman',
      use = 'complete.obs'
    ),
    median_abs_z_aou = median(abs(aou_z[component_pair_complete]), na.rm = TRUE),
    median_abs_z_ukb = median(abs(ukb_z[component_pair_complete]), na.rm = TRUE),
    pct_abs_z_ukb_gt_aou = 100 * mean(
      abs(ukb_z[component_pair_complete]) > abs(aou_z[component_pair_complete]),
      na.rm = TRUE
    ),
    .groups = 'drop'
  )
print(meta_component_statistics, n = Inf)
if (!supp_only) write_tsv(
  meta_component_statistics,
  paste0(
    '~/Dropbox (Partners HealthCare)/aou_v8/tables/',
    'supplementary_data_aou_ukb_figure4a_0.001_signal_component_statistics.tsv'
  )
)
if (!supp_only) write_tsv(
  missing_figure4a_components,
  paste0(
    '~/Dropbox (Partners HealthCare)/aou_v8/tables/',
    'supplementary_data_aou_ukb_figure4a_0.001_associations_missing_components.tsv'
  )
)

# Plot 1: annotation-level summaries of the unweighted Stouffer Z_i inputs.
meta_component_statistics_plot <- meta_component_statistics %>%
  dplyr::mutate(
    annotation_plot = as.character(annotation),
    annotation_plot = factor(annotation_plot, levels = annotation_plot)
  )

z_agreement_plot_data <- meta_component_statistics_plot %>%
  dplyr::select(
    annotation_plot,
    `Effect-direction concordance (%)` = effect_direction_concordance_pct,
    `Signed Stouffer-input Z[i] Spearman rho` = signed_z_spearman
  ) %>%
  tidyr::pivot_longer(
    cols = -annotation_plot,
    names_to = 'metric',
    values_to = 'value'
  ) %>%
  dplyr::mutate(
    metric = factor(
      metric,
      levels = c(
        'Effect-direction concordance (%)',
        'Signed Stouffer-input Z[i] Spearman rho'
      )
    ),
    value_label = if_else(
      metric == 'Effect-direction concordance (%)',
      sprintf('%.1f%%', value),
      sprintf('%.2f', value)
    )
  )

p_z_agreement <- z_agreement_plot_data %>%
  ggplot(aes(x = annotation_plot, y = value)) +
  geom_hline(
    data = data.frame(
      metric = factor(
        'Signed Stouffer-input Z[i] Spearman rho',
        levels = levels(z_agreement_plot_data$metric)
      ),
      intercept = 0
    ),
    aes(yintercept = intercept),
    linetype = 2, linewidth = 0.3, color = 'grey50', inherit.aes = FALSE
  ) +
  geom_col(width = 0.65, fill = '#4c78a8') +
  facet_wrap(~metric, scales = 'free_y', nrow = 1, labeller = label_wrap_gen(width = 25)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = 'Functional group', y = NULL) +
  themes +
  theme(
    legend.position = 'none',
    axis.text.x = element_text(size = 11, angle = 30, hjust = 1),
    axis.text.y = element_text(size = 11),
    axis.title.x = element_text(size = 14, face = 'bold'),
    strip.background = element_rect(fill = '#E6E6E6', colour = NA),
    strip.text = element_text(size = 12, face = 'bold')
  )

# Plot 2: relative strength of the unweighted cohort Z_i values. Text above each annotation is
# the percentage of complete pairs for which |Z_UKB| exceeds |Z_AoU|.
z_strength_plot_data <- meta_component_statistics_plot %>%
  dplyr::select(
    annotation_plot,
    `All of Us` = median_abs_z_aou,
    `UK Biobank` = median_abs_z_ukb
  ) %>%
  tidyr::pivot_longer(
    cols = -annotation_plot,
    names_to = 'cohort',
    values_to = 'median_abs_z'
  ) %>%
  dplyr::mutate(cohort = factor(cohort, levels = names(cohort_colors)))

z_strength_labels <- meta_component_statistics_plot %>%
  dplyr::transmute(
    annotation_plot,
    y = 1.04 * pmax(median_abs_z_aou, median_abs_z_ukb),
    label = sprintf('UKB stronger\n%.1f%%', pct_abs_z_ukb_gt_aou)
  )

p_z_strength <- z_strength_plot_data %>%
  ggplot(aes(x = annotation_plot, y = median_abs_z, fill = cohort)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65) +
  geom_text(
    data = z_strength_labels,
    aes(x = annotation_plot, y = y, label = label),
    inherit.aes = FALSE, size = 3.8, vjust = 0
  ) +
  scale_fill_manual(name = NULL, values = cohort_colors, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.32))) +
  labs(
    x = 'Functional group',
    y = expression(Median~'|'*Z[i]*'|'~'(before weighting)')
  ) +
  themes +
  theme(
    legend.position = 'top',
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 14, face = 'bold'),
    legend.text = element_text(size = 13)
  )

# Plot 3: Figure-4a-style companion panel from the separate 1% max-MAF set.
companion_figure4a_plot_data_01 <- companion_components_01 %>%
  dplyr::mutate(
    annotation = if_else(annotation == 'missenseLC', 'missense|LC', annotation),
    annotation = factor(annotation, levels = annotation_types, labels = annotation_names),
    col_field = log10(CAF_0.01 / CAF_genebass_01)
  )

p_figure4a_01 <- companion_figure4a_plot_data_01 %>%
  ggplot(aes(
    x = -log10(ukb_Pvalue_Burden),
    y = -log10(.data[[meta_p_field]]),
    color = col_field
  )) +
  geom_point() +
  geom_abline(intercept = 0, slope = 1, linetype = 2, linewidth = 0.3) +
  geom_segment(
    x = 0, xend = -log10(figure4a_threshold),
    y = -log10(figure4a_threshold), yend = -log10(figure4a_threshold),
    color = 'black', linetype = 2, linewidth = 0.3
  ) +
  geom_segment(
    x = -log10(figure4a_threshold), xend = -log10(figure4a_threshold),
    y = 0, yend = -log10(figure4a_threshold),
    color = 'black', linetype = 2, linewidth = 0.3
  ) +
  scale_x_continuous(
    trans = locusviz::trans_loglog_p(), labels = comma,
    breaks = c(0, 5, 10, 30, 100)
  ) +
  scale_y_continuous(
    trans = locusviz::trans_loglog_p(), labels = comma,
    breaks = c(0, 5, 10, 30, 100)
  ) +
  scale_color_gradient2(
    high = '#008080', low = 'black', mid = 'grey90',
    name = expression(paste(log[10], '(', frac(AxA~CAF, Genebass~CAF), ')'))
  ) +
  labs(
    x = expression(-log[10](Genebass-P[Burden])),
    y = expression(-log[10](META-P[Burden])),
  ) +
  facet_grid(~annotation, labeller = label_type) +
  themes + caf_comparison_style()

p_z_summary <- ggpubr::ggarrange(
  p_z_agreement,
  p_z_strength,
  labels = c('a', 'b'),
  ncol = 2,
  widths = c(1.15, 0.85),
  hjust = 0,
  vjust = 1,
  font.label = list(size = 18, color = 'black', face = 'bold', family = 'Arial')
)

supp_figure_37_aou_ukb_meta_signal_components <- ggpubr::ggarrange(
  p_z_summary,
  p_figure4a_01,
  labels = c('', 'c'),
  ncol = 1,
  heights = c(0.9, 1.1),
  hjust = 0,
  vjust = 1,
  font.label = list(size = 18, color = 'black', face = 'bold', family = 'Arial')
)

supp_figure_37_aou_ukb_meta_signal_components
output_figure(
  supp_figure_37_aou_ukb_meta_signal_components,
  'supplement',
  'supp_figure_37_aou_ukb_meta_signal_components_revision_v1_new',
  height = 9.6,
  width = 12
)
