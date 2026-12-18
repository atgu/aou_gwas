# Supplementary Figure 29.
source('~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')

library(tidyverse)
library(patchwork)

# Compares survey (PFHH), EHR (PhecodeX), and combined META phenotype associations for the
# 87 curated pfhh_phecodex pairs, using the per-pair summary TSVs produced by
# aou_gwas/v8/figure_prep/compare_combo_meta_associations.py. Addresses the reviewer question of
# whether systematically combining paired survey and EHR phenotypes improves PheWAS discovery.

REFRESH_COMBO_CACHE <- isTRUE(get0('REFRESH_COMBO_CACHE', ifnotfound = FALSE, inherits = TRUE)) ||
  tolower(Sys.getenv('REFRESH_COMBO_CACHE', unset = 'false')) %in% c('true', 't', '1', 'yes', 'y')
COMBO_CACHE_DIR <- '~/Dropbox (Partners HealthCare)/aou_v8/data/cache/supp_figure_x_combo_meta_associations/'

cache_path <- function(cache_name) {
  file.path(path.expand(COMBO_CACHE_DIR), paste0(cache_name, '.rds'))
}

read_or_create_cache <- function(cache_name, expr, refresh = REFRESH_COMBO_CACHE) {
  path <- cache_path(cache_name)
  if (!refresh && file.exists(path)) {
    message('Reading cached ', cache_name, ': ', path)
    return(readRDS(path))
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  message('Creating cached ', cache_name, ': ', path)
  value <- force(expr)
  saveRDS(value, path)
  value
}

read_gcs_cached <- function(gcs_uri, cache_name, refresh = REFRESH_COMBO_CACHE) {
  read_or_create_cache(cache_name, read_gcs_fast(gcs_uri), refresh = refresh)
}

## ================= pull per-pair summaries (cached; one GCS read per phecodex pair) =================
pairs <- read.delim(
  '~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/v8/resources/pfhh_phecodex_pairs.tsv',
  colClasses = 'character'
)

combo_root <- 'gs://aou_wlu/v8_analysis/phenotype/combo_meta_association_comparison'

combined <- read_or_create_cache('combined_summary_all_pairs', {
  lapply(pairs$phecodex, function(code) {
    read_gcs_cached(
      paste0(combo_root, '/COMB__', code, '__observed_any.summary.tsv'),
      paste0('combo_summary_', code)
    )
  }) |> dplyr::bind_rows()
})

stopifnot(dplyr::n_distinct(combined$combo) == 87)

# Source-specific observed case fractions, pooled across the overlap-summary cohort.
# Missing responses are excluded from each source's denominator. These are not
# modality-specific GWAS sample fractions; the same prevalence is used in A and B.
prevalence_summary <- read_gcs_cached(
  'gs://aou_wlu/v8_analysis/phenotype/pfhh_phecodex_curated_87_summary.txt.bgz',
  'curated_87_prevalence_summary'
)
stopifnot(all(c('phenoname', 'phecodex', 'n_self_cases', 'n_self_controls',
                'n_phecodex_cases', 'n_phecodex_controls') %in% names(prevalence_summary)))
prevalence_by_source <- prevalence_summary |>
  dplyr::transmute(
    pheno1 = as.character(phenoname), pheno2 = as.character(phecodex),
    `Self-reported` = n_self_cases / (n_self_cases + n_self_controls),
    PhecodeX = n_phecodex_cases / (n_phecodex_cases + n_phecodex_controls)
  ) |>
  tidyr::pivot_longer(c('Self-reported', 'PhecodeX'),
                      names_to = 'source', values_to = 'prevalence') |>
  dplyr::mutate(prevalence_group = factor(
    dplyr::if_else(prevalence > 0.15, '>15%', '\u226415%'),
    levels = c('\u226415%', '>15%')
  ))
stopifnot(
  !anyDuplicated(prevalence_by_source[c('pheno1', 'pheno2', 'source')]),
  all(is.finite(prevalence_by_source$prevalence)),
  all(prevalence_by_source$prevalence >= 0 & prevalence_by_source$prevalence <= 1)
)
prevalence_size_scale <- function() {
  scale_size_manual(
    name = 'Prevalence',
    values = c('\u226415%' = 2, '>15%' = 4),
    limits = c('\u226415%', '>15%'), drop = FALSE
  )
}

# Association counts: one row per phenotype pair, modality, test, and counting unit.
counts <- combined |>
  dplyr::filter(
    stratum == 'all',
    unit %in% c('raw_association', 'distance_window', 'unique_gene')
  ) |>
  dplyr::select(pheno1, pheno2, combo, modality, test, unit, metric, value) |>
  tidyr::pivot_wider(names_from = metric, values_from = value)

# Beta/Stouffer-Z correlations between each individual phenotype and the combined phenotype.
correlations <- combined |>
  dplyr::filter(
    unit %in% c('beta_correlation', 'burden_Z_correlation'),
    grepl('__', metric)
  ) |>
  tidyr::separate(
    metric,
    into = c('comparison', 'scope', 'statistic'),
    sep = '__'
  ) |>
  dplyr::select(
    pheno1, pheno2, combo, modality, test, stratum,
    unit, comparison, scope, statistic, value
  ) |>
  tidyr::pivot_wider(names_from = statistic, values_from = value) |>
  dplyr::rename(n_associations = n, correlation = pearson_r)

## ================= figure =================
# Reuse the manuscript's category colors: survey (PFHH) and PhecodeX EHR phenotypes already have
# defined hues elsewhere in the paper (category_colors, keyed by display label, not category_name);
# the combo-specific overlap categories in panel C get a neutral "shared" grey and an accent
# "combined-only" amber not otherwise used as a category.
stopifnot(all(c('Self-reported', 'PhecodeX') %in% names(category_colors)))
col_survey <- unname(category_colors['Self-reported'])
col_ehr <- unname(category_colors['PhecodeX'])
col_shared <- 'grey45'
col_combo_only <- '#eda100'

modality_levels <- c('ACAF', 'exome', 'gene')
modality_labels <- c(ACAF = 'ACAF\n(single-variant)',
                     exome = 'Exome variant\n(single-variant)',
                     gene  = 'Gene-based\n(SKAT-O)')

# Shared lead windows (default +/-500 kb), not LD pruning. Gene associations
# match exactly on (gene_id, annotation, max_MAF) within SKAT-O; no gene collapse.
primary_counts <- counts |>
  dplyr::filter(
    (modality %in% c('ACAF', 'exome') & unit == 'distance_window') |
    (modality == 'gene' & test == 'SKATO' & unit == 'raw_association')
  )
stopifnot(
  nrow(primary_counts) == 87L * 3L,
  !anyDuplicated(primary_counts[c('combo', 'modality')]),
  !anyNA(primary_counts[c('n_pheno1', 'n_pheno2', 'n_combo',
                        paste0('n_exclusive_mask_', 1:7))])
)

FIGURE_FONT <- 'Arial'
base_theme <- themes + axa_themes +
  theme(
    text = element_text(family = FIGURE_FONT),
    strip.text = element_text(family = FIGURE_FONT, size = 12, face = 'bold', lineheight = 1),
    axis.title = element_text(family = FIGURE_FONT, lineheight = 1.05),
    plot.tag = element_text(family = FIGURE_FONT, size = 20, face = 'bold'),
    legend.position = 'top',
    legend.title = element_blank()
  )

## ---- Panel A: discovery counts, individual phenotype vs. combo ----
# Primary unit: distance-defined loci for variants; gene-mask-MAF tests for SKAT-O.
panelA_data <- primary_counts |>
  dplyr::mutate(
    pheno1 = as.character(pheno1), pheno2 = as.character(pheno2),
    modality = factor(modality, levels = modality_levels)
  ) |>
  dplyr::select(pheno1, pheno2, modality, n_pheno1, n_pheno2, n_combo) |>
  tidyr::pivot_longer(c(n_pheno1, n_pheno2), names_to = 'source', values_to = 'n_individual') |>
  dplyr::mutate(source = ifelse(source == 'n_pheno1', 'Self-reported', 'PhecodeX')) |>
  dplyr::left_join(prevalence_by_source, by = c('pheno1', 'pheno2', 'source'))
stopifnot(!anyNA(panelA_data$prevalence))

panelA <- ggplot(panelA_data, aes(x = n_individual, y = n_combo, color = source)) +
  geom_abline(slope = 1, intercept = 0, color = 'grey60', linewidth = 0.4, linetype = '22') +
  geom_point(aes(size = prevalence_group), stroke = 0) +
  prevalence_size_scale() +
  guides(
    color = guide_legend(title = NULL, order = 1, nrow = 1,
                         override.aes = list(size = 3)),
    size = guide_legend(order = 2, nrow = 1)
  ) +
  facet_wrap(~modality, nrow = 1, scales = 'free', labeller = labeller(modality = modality_labels)) +
  scale_color_manual(values = c('Self-reported' = col_survey, 'PhecodeX' = col_ehr)) +
  scale_x_continuous(trans = 'log1p', breaks = c(0, 1, 3, 10, 30, 100, 300)) +
  scale_y_continuous(trans = 'log1p', breaks = c(0, 1, 3, 10, 30, 100, 300)) +
  labs(
    x = 'Associated loci / gene tests\n(Individual phenotype)',
    y = 'Associated loci / gene tests\n(Combined phenotype)'
  ) +
  base_theme +
  theme(legend.title = element_text(family = FIGURE_FONT, size = 11, face = 'plain'),
        legend.text = element_text(family = FIGURE_FONT, size = 11, face = 'plain'),
        legend.box = 'horizontal',
        legend.direction = 'horizontal',
        legend.title.position = 'left',
        legend.key.width = grid::unit(4.5, 'mm'),
        legend.key.height = grid::unit(4.5, 'mm'),
        legend.spacing.x = grid::unit(2, 'mm'),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0),
        legend.box.spacing = grid::unit(1, 'mm'),
        plot.margin = margin(5.5, 5.5, 5.5, 0))

## ---- Panel B: beta correlation, individual phenotype vs. combo ----
# Variant-level only (ACAF/exome); gene-burden Z correlations are stratified by annotation/max_MAF
# with many underpowered strata and are not shown here.
# Require at least five contributing variants for each plotted correlation.
# These are unpruned variant correlations, not correlations at independent loci.
MIN_CORRELATION_VARIANTS <- 5L
panelB_data <- correlations |>
  dplyr::filter(
    modality %in% c('ACAF', 'exome'),
    unit == 'beta_correlation',
    scope == 'either_significant',
    is.finite(correlation),
    n_associations >= MIN_CORRELATION_VARIANTS
  ) |>
  dplyr::mutate(
    pheno1 = as.character(pheno1), pheno2 = as.character(pheno2),
    modality = factor(modality, levels = c('ACAF', 'exome')),
    comparison = ifelse(comparison == 'pheno1_vs_combo', 'Self-reported', 'PhecodeX')
  ) %>%
  merge(., full_pheno_sum %>% dplyr::select(phenoname, description) %>% dplyr::distinct(), by.x = 'pheno1', by.y = 'phenoname') %>%
  merge(., full_pheno_sum %>% dplyr::select(phenoname, description, disease_category) %>% dplyr::distinct(), by.x = 'pheno2', by.y = 'phenoname', suffixes = c('PFHH', 'PhecodeX')) |>
  dplyr::left_join(prevalence_by_source,
                   by = c('pheno1', 'pheno2', 'comparison' = 'source'))
stopifnot(!anyNA(panelB_data$prevalence))

panelB <- ggplot(panelB_data, aes(x = comparison, y = correlation, color = comparison)) +
  geom_point(aes(size = prevalence_group),
             position = position_jitter(width = 0.12, height = 0, seed = 1), stroke = 0) +
  prevalence_size_scale() +
  geom_boxplot(width = 0.35, fill = NA, outlier.shape = NA, linewidth = 0.5, color = 'grey30') +
  facet_wrap(~modality, nrow = 1, labeller = labeller(modality = c(ACAF = 'ACAF single-variant', exome = 'Exome single-variant'))) +
  scale_color_manual(values = c('Self-reported' = col_survey, 'PhecodeX' = col_ehr)) +
  scale_x_discrete(labels = c('Self-reported' = 'Self-reported',
                              'PhecodeX' = 'PhecodeX')) +
  scale_y_continuous(limits = c(NA, 1), breaks = scales::pretty_breaks()) +
  labs(
    x = NULL,
    y = 'Correlation of β vs. combined'
  ) +
  base_theme +
  theme(legend.position = 'none', axis.text.x = element_text(angle = 0, hjust = 0.5),
        plot.margin = margin(5.5, 5.5, 5.5, 0))

## ---- Panel C: composition of the combo phenotype's significant hits ----
panelC_data <- primary_counts |>
  dplyr::mutate(modality = factor(modality, levels = modality_levels)) |>
  dplyr::group_by(modality) |>
  dplyr::summarise(
    `All sources` = sum(n_exclusive_mask_7),
    `PhecodeX & combined` = sum(n_exclusive_mask_6),
    `Self-reported & combined` = sum(n_exclusive_mask_5),
    `Combined phenotype only` = sum(n_exclusive_mask_4),
    .groups = 'drop'
  ) |>
  tidyr::pivot_longer(-modality, names_to = 'category', values_to = 'n') |>
  dplyr::mutate(category = factor(category, levels = c(
    'All sources', 'PhecodeX & combined',
    'Self-reported & combined', 'Combined phenotype only'
  ))) |>
  dplyr::group_by(modality) |>
  dplyr::mutate(total = sum(n), frac = dplyr::if_else(total > 0, n / total, 0)) |>
  dplyr::ungroup()

cat_colors <- c(
  'All sources' = col_shared,
  'PhecodeX & combined' = col_ehr,
  'Self-reported & combined' = col_survey,
  'Combined phenotype only' = col_combo_only
)

stopifnot(!anyNA(panelC_data$category),
          all(levels(panelC_data$category) %in% names(cat_colors)))

combo_only_labels <- panelC_data |>
  dplyr::filter(category == 'Combined phenotype only') |>
  dplyr::mutate(label = paste0(
    dplyr::recode(as.character(modality), ACAF = 'ACAF', exome = 'Exome', gene = 'SKAT-O'),
    ': ', dplyr::if_else(total > 0, scales::percent(frac, accuracy = 0.1), 'NA')
  ))

totals_label <- panelC_data |>
  dplyr::distinct(modality, total) |>
  dplyr::mutate(label = paste0('N = ', total))

panelC <- ggplot(panelC_data, aes(x = modality, y = frac, fill = category)) +
  geom_col(width = 0.6, position = position_stack(reverse = TRUE)) +
  geom_text(
    # Keep every category in the text layer so hidden labels do not shift stacks.
    aes(label = ifelse(frac > 0.025,
                       paste0(n, ' (', scales::percent(frac, accuracy = 1), ')'), '')),
    position = position_stack(vjust = 0.5, reverse = TRUE),
    size = 3.3, family = FIGURE_FONT, color = 'black', lineheight = 1
  ) +
  geom_text(
    data = totals_label, aes(x = modality, y = 1.03, label = label),
    inherit.aes = FALSE, size = 3.5, family = FIGURE_FONT, color = 'grey30'
  ) +
  scale_x_discrete(labels = modality_labels) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1.07), expand = c(0, 0)) +
  scale_fill_manual(values = cat_colors, labels = function(x) stringr::str_wrap(x, width = 27)) +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
  labs(
    x = NULL,
    y = 'Proportion of associations\ndetected using combined\nphenotypes'
  ) +
  base_theme +
  theme(axis.text.x = element_text(size = 12))

figure_caption <- paste(
  'Association discovery after combining 87 paired survey and EHR phenotypes.',
  paste('A, Discovery counts for individual versus combined phenotypes, with two comparisons per pair.',
        'In A and B, small and large points indicate individual-source prevalence of \u226415% and >15%, respectively.',
        'Prevalence is calculated as cases divided by cases plus controls, excluding missing values,',
        'pooled across the overlap-summary cohort; the same size scale is used in both panels and all modalities.',
        'These descriptive prevalences are not modality-specific GWAS sample case fractions.',
        'Dashed lines indicate equal counts; axes use log(1 + count) transformations.',
        'ACAF/exome counts represent distance-defined loci; SKAT-O counts represent significant gene × annotation × maxMAF tests.',
        'Gene-test overlaps require the same gene_id, annotation, and max_MAF across phenotypes; different masks or MAF thresholds are counted separately.'),
  paste0('B, Pearson correlations of beta estimates at matched variants significant in either phenotype. ',
         'Variants are unpruned; comparisons require at least ', MIN_CORRELATION_VARIANTS,
         ' contributing variants. Points represent phenotype comparisons; boxes show the median and ',
         'interquartile range, with whiskers extending to observations within 1.5 times the interquartile range. ',
         'Correlations are descriptive because participants overlap and variants may be correlated.'),
  paste0('C, Composition of associations detected using combined phenotypes. Detected only by the combined phenotype: ',
         paste(combo_only_labels$label, collapse = '; '), '. ',
         'Totals count phenotype-locus or phenotype–gene-test associations summed across 87 pairs, not globally unique loci or genes. ',
         'Combined-only does not establish biological novelty: individual-source results may be nonsignificant or unavailable. ',
         'Associations detected only in individual-source analyses are not displayed in C.'),
  sep = '\n'
)
figure_caption <- paste(stringr::str_wrap(strsplit(figure_caption, '\n', fixed = TRUE)[[1]], width = 115),
                        collapse = '\n')
# Caption is for the manuscript text, not embedded in the figure.
cat(figure_caption, '\n')

# Let A/B use their own left-axis widths rather than reserving C's wider title space.
supp_figure_29_combo_meta <- wrap_plots(
                                      patchwork::free(panelA, side = 'l'),
                                      patchwork::free(panelB, side = 'l'),
                                      panelC, ncol = 1,
                                      heights = c(1, 1, 1.15)) +
  plot_annotation(
    tag_levels = 'a',
    theme = theme(
      text = element_text(family = FIGURE_FONT),
      plot.tag = element_text(family = FIGURE_FONT, size = 2, face = 'bold')
    )
  )

output_figure(supp_figure_29_combo_meta, 'supplement', 'supp_figure_29_combo_meta_associations', height = 10, width = 8)

## ================= headline numbers for the rebuttal text =================
summary_tbl <- primary_counts |>
  dplyr::group_by(modality) |>
  dplyr::summarise(
    sum_pheno1 = sum(n_pheno1), sum_pheno2 = sum(n_pheno2), sum_combo = sum(n_combo),
    sum_combo_only = sum(n_exclusive_mask_4),
    frac_combo_only = dplyr::if_else(sum(n_combo) > 0,
                                   sum(n_exclusive_mask_4) / sum(n_combo), NA_real_),
    sum_individual_only = sum(n_exclusive_mask_1 + n_exclusive_mask_2 + n_exclusive_mask_3),
    pairs_with_gain = sum(n_combo > pmax(n_pheno1, n_pheno2)),
    pairs_with_equal_counts = sum(n_combo == pmax(n_pheno1, n_pheno2)),
    pairs_with_fewer = sum(n_combo < pmax(n_pheno1, n_pheno2)),
    .groups = 'drop'
  )
print(as.data.frame(summary_tbl))
