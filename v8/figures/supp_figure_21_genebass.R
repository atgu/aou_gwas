# Supplementary Figure 21.
source('~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')
threshold <- 6.7e-7

# Same log-log axis as locusviz, without evaluating log10 on negative
# expansion coordinates in the unused branch of ifelse().
figure21_p_transform <- locusviz::trans_loglog_p()
figure21_p_transform$transform <- function(x) {
  high <- !is.na(x) & x >= 10
  result <- x
  result[high] <- 10 * log10(x[high])
  result
}

meta_comparison <- read_gcs_fast(paste0('gs://aou_wlu/v8_analysis/revision_v1/aou_ukb_gene_signals_Pvalue_Burden.txt.bgz'))
eur_comparison <- read_gcs_fast(paste0('gs://aou_wlu/v8_analysis/revision_v1/aou_ukb_eur_gene_signals_Pvalue_Burden.txt.bgz'))

meta_comparison <- meta_comparison %>%
  dplyr::filter(!is.na(ukb_Pvalue_Burden) & !is.na(aou_Pvalue_Burden)) %>%
  dplyr::mutate(annotation = if_else(annotation == 'missenseLC', 'missense|LC', annotation)) %>%
  dplyr::mutate(annotation = if_else(annotation == 'pLoF;missenseLC', 'pLoF|missense|LC', annotation)) %>%
  dplyr::filter((aou_Pvalue_Burden < threshold | ukb_Pvalue_Burden < threshold) ) %>%
  dplyr::mutate(annotation = factor(annotation, levels = annotation_types2),
         significance = if_else(aou_Pvalue_Burden < threshold & ukb_Pvalue_Burden < threshold, 'Both', 'Either') )


eur_comparison <- eur_comparison %>%
  dplyr::filter(!is.na(ukb_Pvalue_Burden) & !is.na(aou_Pvalue_Burden)) %>%
  dplyr::mutate(annotation = if_else(annotation == 'missenseLC', 'missense|LC', annotation)) %>%
  dplyr::mutate(annotation = if_else(annotation == 'pLoF;missenseLC', 'pLoF|missense|LC', annotation)) %>%
  dplyr::filter((aou_Pvalue_Burden < threshold | ukb_Pvalue_Burden < threshold) ) %>%
  dplyr::mutate(annotation = factor(annotation, levels = annotation_types2),
         ukb_BETA_Burden = if_else(aou_BETA_Burden < 0, -ukb_BETA_Burden, ukb_BETA_Burden),
         aou_BETA_Burden = if_else(aou_BETA_Burden < 0, -aou_BETA_Burden, aou_BETA_Burden),
         significance = if_else(aou_Pvalue_Burden < threshold & ukb_Pvalue_Burden < threshold, 'Both', 'Either') )

p1 <- eur_comparison %>%
  ggplot + aes(y = ukb_BETA_Burden, x=aou_BETA_Burden, color=annotation, group = annotation, alpha=significance) +
  labs(x = expression(beta[All~by~All~v8~(EUR)]), y = expression(beta[Genebass]), alpha=expression(Significance ~ (6.7 %*% 10^{-7})))+
  geom_point() +
  geom_errorbar(aes(ymin = ukb_BETA_Burden- 1.96*as.numeric(ukb_SE_Burden),ymax = ukb_BETA_Burden + 1.96*as.numeric(ukb_SE_Burden)), lwd=0.1, alpha=0.3) +
  geom_errorbarh(aes(xmin = aou_BETA_Burden- 1.96*as.numeric(aou_SE_Burden),xmax = aou_BETA_Burden + 1.96*as.numeric(aou_SE_Burden)), lwd=0.1, alpha=0.3) +
  geom_abline(slope = 1, intercept = 0, lty=2) +
  geom_abline(slope = -1, intercept = 0, lty=2) +
  scale_alpha_manual(values = c(Both = 1, Either = 0.3)) +
  annotation_color_scale2 +
  themes +
  theme(legend.position = 'top',
        legend.direction = "horizontal",
        # legend.box = "horizontal",
        legend.spacing = unit(0, "pt"),      # spacing between keys
        legend.spacing.y = unit(-2, "pt"),   # vertical spacing between legends
        legend.box.spacing = unit(0, "pt"),   # spacing between groups of legends
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        axis.title = element_text(size = 8, face = 'bold'),
        axis.text = element_text(size = 6)
  )  +
  coord_cartesian(xlim = c(0, NA), ylim = c(-0.25, 0.5)) +
  guides(
    fill = guide_legend(nrow = 1, byrow = F, reverse = F,  keywidth = 0.5, keyheight = 0.2),
    color = guide_legend(nrow = 1, byrow = F, reverse = F,  keywidth = 0.5, keyheight = 0.2),
    alpha = guide_legend(nrow = 1, byrow = F, reverse = F,  keywidth = 0.5, keyheight = 0.2)
  )+
  geom_segment(aes(yend = -0.25, xend = aou_BETA_Burden),
               arrow = arrow(length = unit(0.2, "cm")),
               data = eur_comparison %>% dplyr::filter(ukb_BETA_Burden- 1.96*as.numeric(ukb_SE_Burden) < -0.25), show.legend = F) +
  geom_segment(aes(yend =0.5, xend = aou_BETA_Burden),
               arrow = arrow(length = unit(0.2, "cm")),
               data = eur_comparison %>% dplyr::filter(ukb_BETA_Burden+ 1.96*as.numeric(ukb_SE_Burden) > 0.5), show.legend = F)

p2 <- meta_comparison %>%
  ggplot + aes(y = -log10(pmax(ukb_Pvalue_Burden, 1e-320)), x=-log10(pmax(aou_Pvalue_Burden, 1e-320)), color=annotation, group = annotation, alpha=significance) +
  labs(x = expression(P[All~by~All~v8~(META)]), y = expression(P[Genebass]))+
  geom_point() +
  geom_abline(slope = 1, intercept = 0, lty=2) +
  # geom_abline(slope = -1, intercept = 0, lty=2) +
  scale_alpha_manual(name = 'Significance (6.7e-7)', values = c(Both = 1, Either = 0.3)) +
  scale_x_continuous(trans = figure21_p_transform, labels=comma, breaks = c(0, 5, 10, 30, 100, 300, 500)) +
  scale_y_continuous(trans = figure21_p_transform, labels=comma, breaks = c(0, 5, 10, 30, 100, 300, 500)) +
  annotation_color_scale2 +
  themes +
  theme(legend.position = 'top',
        legend.direction = "horizontal",
        # legend.box = "horizontal",
        legend.spacing.y = unit(-2, 'cm'),
        legend.title = element_text(size = 6),
        legend.text = element_text(size = 6),
        axis.title = element_text(size = 8, face = 'bold'),
        axis.text = element_text(size = 6)
  )  +
  guides(
    fill = guide_legend(nrow = 1, byrow = F, reverse = F,  keywidth = 0.5, keyheight = 0.2),
    color = guide_legend(nrow = 1, byrow = F, reverse = F,  keywidth = 0.5, keyheight = 0.2)
  )

# Compare phenotype prevalence for the 0.1% max-MAF burden associations. The
# association export is joined to the dedicated mapped-phenotype metadata below.
meta_comparison_001 <- read_gcs_fast(
  'gs://aou_wlu/v8_analysis/revision_v1/aou_ukb_gene_signals_Pvalue_Burden_0.001.txt.bgz'
)

phenotype_maps <- read_gcs_fast(
  'gs://aou_wlu/v8_analysis/aou_ukb_meta/aou_ukb_matched_all_phenotype_v8.csv'
) %>%
  dplyr::transmute(
    aou_phenoname = as.character(phenoname),
    ukb_phenocode = as.character(ukb_phenocode),
    mapping_description = description,
    phenotype_category = category
  ) %>%
  dplyr::distinct(aou_phenoname, ukb_phenocode, .keep_all = TRUE)

aou_phenotype_info <- read_tsv(
  '~/Dropbox (Partners HealthCare)/aou_v8/data/phenotype/aou_v8_phenotype_info_qced_both.tsv',
  show_col_types = FALSE
) %>%
  dplyr::mutate(phenoname = as.character(phenoname)) %>%
  dplyr::group_by(phenoname) %>%
  dplyr::summarise(
    aou_description = dplyr::first(description),
    aou_category = dplyr::first(category),
    aou_trait_type = dplyr::first(trait_type),
    aou_n_cases = sum(n_cases, na.rm = TRUE),
    aou_n_controls = sum(n_controls, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  dplyr::mutate(
    aou_n = if_else(
      aou_trait_type == 'binary',
      aou_n_cases + aou_n_controls,
      aou_n_cases
    ),
    aou_prevalence = if_else(
      aou_trait_type == 'binary' & aou_n > 0,
      aou_n_cases / aou_n,
      NA_real_
    )
  ) %>%
  dplyr::rename(aou_phenoname = phenoname)

ukb_phenotype_info <- read_delim(
  '~/Dropbox (Partners HealthCare)/0_very_often_used/genebass_pheno_results.txt.bgz',
  delim = '\t',
  show_col_types = FALSE
) %>%
  dplyr::filter(pheno_sex == 'both_sexes') %>%
  dplyr::transmute(
    ukb_phenocode = as.character(phenocode),
    ukb_description = description,
    ukb_description_more = description_more,
    ukb_category = category,
    ukb_trait_type = trait_type,
    ukb_coding = coding,
    ukb_modifier = modifier,
    ukb_n_cases = n_cases,
    ukb_n_controls = n_controls,
    ukb_n_cases_defined = n_cases_defined,
    ukb_n_cases_both_sexes = n_cases_both_sexes,
    ukb_n = if_else(!is.na(n_controls), n_cases + n_controls, n_cases),
    ukb_prevalence = if_else(
      !is.na(n_controls) & (n_cases + n_controls) > 0,
      n_cases / (n_cases + n_controls),
      NA_real_
    )
  ) %>%
  dplyr::distinct(ukb_phenocode, .keep_all = TRUE)

mapped_phenotype_info <- phenotype_maps %>%
  dplyr::left_join(aou_phenotype_info, by = 'aou_phenoname') %>%
  dplyr::left_join(ukb_phenotype_info, by = 'ukb_phenocode')

required_prevalence_fields <- c(
  'aou_phenoname', 'aou_n_cases', 'aou_n_controls', 'aou_prevalence',
  'ukb_n_cases', 'ukb_n_controls', 'ukb_prevalence'
)
missing_prevalence_fields <- setdiff(required_prevalence_fields, names(mapped_phenotype_info))
if (length(missing_prevalence_fields) > 0) {
  stop(
    'The mapped phenotype table is missing prevalence fields: ',
    paste(missing_prevalence_fields, collapse = ', ')
  )
}

# This is the manuscript-ready phenotype mapping table. Continuous traits have
# NA prevalence because their n_cases field represents the analyzed sample N.
write_tsv(
  mapped_phenotype_info %>%
    dplyr::arrange(phenotype_category, aou_phenoname, ukb_phenocode),
  '~/Dropbox (Partners HealthCare)/aou_v8/tables/supplementary_data_aou_ukb_mapped_phenotypes.tsv'
)

sig_state_colors <- c(
  'Both' = '#d56f3e',
  'AoU only' = '#262262',
  'UKB only' = '#005F6F'
)

prevalence_comparison <- meta_comparison_001 %>%
  dplyr::mutate(phenoname = as.character(phenoname)) %>%
  dplyr::filter(!is.na(aou_Pvalue_Burden), !is.na(ukb_Pvalue_Burden)) %>%
  dplyr::left_join(
    mapped_phenotype_info,
    by = c('phenoname' = 'aou_phenoname')
  ) %>%
  dplyr::mutate(
    sig_state = dplyr::case_when(
      aou_Pvalue_Burden < threshold & ukb_Pvalue_Burden < threshold ~ 'Both',
      aou_Pvalue_Burden < threshold & ukb_Pvalue_Burden >= threshold ~ 'AoU only',
      aou_Pvalue_Burden >= threshold & ukb_Pvalue_Burden < threshold ~ 'UKB only',
      TRUE ~ NA_character_
    ),
    prevalence_ratio = aou_prevalence / ukb_prevalence,
    sig_state = factor(sig_state, levels = names(sig_state_colors))
  ) %>%
  # n_controls == 0 denotes a quantitative phenotype in these exports.
  dplyr::filter(
    !is.na(sig_state),
    aou_n_controls > 0,
    ukb_n_controls > 0,
    is.finite(aou_prevalence), aou_prevalence > 0, aou_prevalence < 1,
    is.finite(ukb_prevalence), ukb_prevalence > 0, ukb_prevalence < 1
  ) %>%
  dplyr::distinct(gene_id, gene_symbol, annotation, phenoname, sig_state, .keep_all = TRUE)

p3 <- prevalence_comparison %>%
  ggplot(aes(x = ukb_prevalence, y = aou_prevalence, color = sig_state)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, linewidth = 0.3, color = 'grey40') +
  geom_point(alpha = 0.55, size = 1) +
  scale_x_log10(labels = scales::label_percent(accuracy = 0.1)) +
  scale_y_log10(labels = scales::label_percent(accuracy = 0.1)) +
  scale_color_manual(name = NULL, values = sig_state_colors, drop = FALSE) +
  labs(x = 'Phenotype prevalence (UK Biobank)',
       y = 'Phenotype prevalence (All of Us)') +
  themes +
  theme(
    legend.position = 'top',
    axis.title = element_text(size = 8, face = 'bold'),
    axis.text = element_text(size = 6),
    legend.text = element_text(size = 7)
  )

p4 <- prevalence_comparison %>%
  ggplot(aes(x = sig_state, y = log2(prevalence_ratio), fill = sig_state)) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3, color = 'grey40') +
  geom_violin(trim = FALSE, width = 0.85, alpha = 0.35, color = NA) +
  geom_boxplot(width = 0.24, outlier.shape = NA, linewidth = 0.3) +
  scale_fill_manual(name = NULL, values = sig_state_colors, drop = FALSE, guide = 'none') +
  labs(x = NULL, y = expression(log[2](AoU~prevalence/UKB~prevalence))) +
  themes +
  theme(
    axis.title = element_text(size = 8, face = 'bold'),
    axis.text = element_text(size = 6)
  )


p_top <- ggpubr::ggarrange(
  p1 + theme(plot.margin = unit(c(0.5, 0, 0, 0), 'cm')),
  p2 + theme(plot.margin = unit(c(0.5, 0, 0, 0), 'cm')),
  labels = c('(A) Burden effect size comparison (Genebass vs. AoU-EUR-like)',
             '(B) Burden p-value comparison (Genebass vs. AoU-META)'),
  hjust = 0, vjust = 1, nrow = 1, widths = c(0.5, 0.5),
  common.legend = TRUE, legend = 'top',
  font.label = list(size = 8, color = 'black', face = 'bold', family = 'Arial')
)

p_bottom <- ggpubr::ggarrange(
  p3, p4,
  labels = c('(C) Prevalence comparison for 0.1% burden associations',
             '(D) Prevalence ratio by significance state'),
  hjust = 0, vjust = 1, nrow = 1,
  common.legend = FALSE,
  font.label = list(size = 8, color = 'black', face = 'bold', family = 'Arial')
)

supp_figure_21_genebass <- ggpubr::ggarrange(p_top, p_bottom, ncol = 1, heights = c(1, 1))
output_figure(supp_figure_21_genebass, 'supplement', 'supp_figure_21_genebass_revision_v1', height = 6, width = 8)
