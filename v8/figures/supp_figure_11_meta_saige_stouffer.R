# Supplementary Figure 11.
source('~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')

library(tidyverse)
library(ggpubr)

# Genome-wide comparison tables produced by run_meta_saige_aou_v8.py.
# The finalized validation tables contain directly matched META-SAIGE and
# Stouffer p-values for SKAT-O, SKAT and burden. Cauchy rows are excluded.
comparison_root <- 'gs://aou_wlu/v8_analysis/metaSAIGE/validation'

phenotypes <- tribble(
  ~phenotype,                  ~label,
  'height',                    'Height',
  'random_0.5_continuous_1',   'Random phenotype (continuous)',
  'CV_431.12',                 'Hemorrhagic stroke',
  'NS_331.6',                  'Migraine',
  'RE_475',                    'Asthma',
  'CV_401.1',                  'Essential hypertension'
)

# Use the META, both-sex phenotype record so the subtitle reflects the same
# cross-ancestry sample represented by the meta-analysis.
phenotype_subtitles <- pheno_info_full %>%
  filter(
    ancestry == 'META',
    pheno_sex == 'both',
    phenoname %in% phenotypes$phenotype
  ) %>%
  transmute(
    phenotype = phenoname,
    subtitle = if_else(
      trait_type == 'binary',
      sprintf(
        'META prevalence: %.2f%% (%s cases; N = %s)',
        100 * n_cases / (n_cases + n_controls),
        scales::comma(n_cases),
        scales::comma(n_cases + n_controls)
      ),
      sprintf(
        'N = %s',
        scales::comma(n_cases)
      )
    )
  )

phenotypes <- phenotypes %>%
  left_join(phenotype_subtitles, by = 'phenotype')

if (any(is.na(phenotypes$subtitle))) {
  stop(
    'Missing META/both-sex phenotype metadata for: ',
    paste(phenotypes$phenotype[is.na(phenotypes$subtitle)], collapse = ', ')
  )
}

significance_thresholds <- c(
  '2.5e-6' = 2.5e-6,
  '6.7e-7' = 6.7e-7
)

safe_neglog10 <- function(p) {
  p <- as.numeric(p)
  positive_p <- p[is.finite(p) & p > 0]
  p_floor <- if (length(positive_p) > 0) {
    max(min(positive_p) / 10, .Machine$double.xmin)
  } else {
    .Machine$double.xmin
  }
  -log10(pmax(p, p_floor))
}

test_columns <- tribble(
  ~test_type, ~meta_column,                 ~stouffer_column,
  'SKAT-O',   'meta_saige_Pvalue_SKATO',    'stouffer_Pvalue_SKATO',
  'SKAT',     'meta_saige_Pvalue_SKAT',     'stouffer_Pvalue_SKAT',
  'Burden',   'meta_saige_Pvalue_Burden',   'stouffer_Pvalue_Burden'
)

# The same large validation table supplies all three tests. Retain each table
# in memory after its first download so it is read only once per phenotype.
comparison_table_cache <- new.env(parent = emptyenv())

load_comparison <- function(phenotype, test_type = 'SKAT-O') {
  path <- file.path(
    comparison_root,
    phenotype,
    'genome_wide.meta_saige_vs_stouffer.tsv'
  )

  if (exists(phenotype, envir = comparison_table_cache, inherits = FALSE)) {
    x <- get(phenotype, envir = comparison_table_cache, inherits = FALSE)
  } else {
    x <- read_gcs_fast(path)
    assign(phenotype, x, envir = comparison_table_cache)
  }

  test_spec <- test_columns %>%
    filter(.data$test_type == !!test_type)
  if (nrow(test_spec) != 1) {
    stop('Unknown test type: ', test_type)
  }

  meta_column <- test_spec$meta_column[[1]]
  stouffer_column <- test_spec$stouffer_column[[1]]
  required_columns <- c(
    'gene_id', 'meta_saige_annotation', 'max_MAF', 'meta_saige_test',
    meta_column, stouffer_column
  )
  missing_columns <- setdiff(required_columns, names(x))
  if (length(missing_columns) > 0) {
    stop(
      phenotype, ': missing required columns: ',
      paste(missing_columns, collapse = ', ')
    )
  }

  x %>%
    filter(meta_saige_test == 'SKAT-O') %>%
    mutate(
      meta_saige_p = as.numeric(.data[[meta_column]]),
      stouffer_p = as.numeric(.data[[stouffer_column]])
    ) %>%
    filter(
      is.finite(meta_saige_p), is.finite(stouffer_p),
      between(meta_saige_p, 0, 1), between(stouffer_p, 0, 1)
    ) %>%
    mutate(
      phenotype = !!phenotype,
      test_type = !!test_type,
      meta_saige_logp = safe_neglog10(meta_saige_p),
      stouffer_logp = safe_neglog10(stouffer_p)
    )
}

count_significance <- function(x, threshold) {
  tibble(
    threshold = threshold,
    both = sum(x$meta_saige_p < threshold & x$stouffer_p < threshold),
    meta_saige_only = sum(
      x$meta_saige_p < threshold & x$stouffer_p >= threshold
    ),
    stouffer_only = sum(
      x$stouffer_p < threshold & x$meta_saige_p >= threshold
    )
  )
}

test_types <- c('SKAT-O', 'SKAT', 'Burden')

comparison_data <- expand_grid(
  test_type = test_types,
  phenotype_index = seq_len(nrow(phenotypes))
) %>%
  pmap_dfr(function(test_type, phenotype_index) {
    phenotype_row <- phenotypes[phenotype_index, ]
    load_comparison(phenotype_row$phenotype, test_type) %>%
      mutate(
        label = phenotype_row$label,
        subtitle = phenotype_row$subtitle
      )
  })

comparison_summary <- comparison_data %>%
  group_by(test_type, phenotype, label) %>%
  group_modify(function(x, keys) {
    pearson_r <- cor(
      x$stouffer_logp,
      x$meta_saige_logp,
      method = 'pearson',
      use = 'complete.obs'
    )

    map_dfr(
      significance_thresholds,
      ~count_significance(x, .x),
      .id = 'threshold_label'
    ) %>%
      mutate(
        n_finite_pairs = nrow(x),
        pearson_neglog10_p = pearson_r
      )
  }) %>%
  ungroup() %>%
  select(
    test_type, phenotype, label, threshold_label, threshold,
    n_finite_pairs, pearson_neglog10_p,
    both, meta_saige_only, stouffer_only
  )

print(comparison_summary, n = Inf)

trait_colors <- c(
  'Height' = '#0072B2',
  'Random phenotype (continuous)' = '#009E73',
  'Hemorrhagic stroke' = '#E69F00',
  'Migraine' = '#CC79A7',
  'Asthma' = '#56B4E9',
  'Essential hypertension' = '#6A3D9A'
)

make_test_panel <- function(current_test) {
  x <- comparison_data %>%
    filter(test_type == current_test)
  data_limit <- max(x$stouffer_logp, x$meta_saige_logp, na.rm = TRUE)
  panel_limit <- max(1, data_limit * 1.4)

  correlation_labels <- comparison_summary %>%
    filter(
      test_type == current_test,
      threshold_label == names(significance_thresholds)[[1]]
    ) %>%
    arrange(match(label, phenotypes$label)) %>%
    mutate(
      correlation_label = sprintf(
        '%s: r = %.3f',
        label,
        pearson_neglog10_p
      ),
      annotation_x = panel_limit * 0.03,
      annotation_y = seq(
        panel_limit * 0.96,
        data_limit * 1.04,
        length.out = n()
      )
    )

  ggplot(
    x,
    aes(
      x = stouffer_logp,
      y = meta_saige_logp,
      color = label
    )
  ) +
    geom_point(size = 0.3, alpha = 0.16) +
    geom_abline(slope = 1, intercept = 0, color = 'red', linewidth = 0.55) +
    geom_label(
      data = correlation_labels,
      aes(
        x = annotation_x,
        y = annotation_y,
        label = correlation_label,
        color = label
      ),
      inherit.aes = FALSE,
      hjust = 0,
      size = 3.2,
      label.size = 0.15,
      fill = scales::alpha('white', 0.88),
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = trait_colors,
      breaks = phenotypes$label
    ) +
    coord_equal(xlim = c(0, panel_limit), ylim = c(0, panel_limit)) +
    labs(
      title = current_test,
      x = paste0('-log10(P), Stouffer ', current_test),
      y = paste0('-log10(P), META-SAIGE ', current_test),
      color = 'Phenotype'
    ) +
    themes +
    theme(
      plot.title = element_text(face = 'bold', hjust = 0.5),
      panel.grid.minor = element_blank(),
      legend.position = 'none'
    )
}

supp_figure_11_meta_saige_stouffer <- ggpubr::ggarrange(
  plotlist = map(test_types, make_test_panel),
  nrow = 1,
  ncol = 3,
  common.legend = TRUE,
  legend = 'none'
)

output_figure(
  supp_figure_11_meta_saige_stouffer,
  'supplement',
  'supp_figure_11_meta_saige_vs_stouffer',
  height = 3.5,
  width = 12
)

phenotype_caption_information <- phenotypes %>%
  select(phenotype, label, subtitle)

print(phenotype_caption_information, n = Inf)
