# Supplementary Figure 26.
source('~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')
library(ggsci)

create_long_burden_data <- function(p, maxMAF){
  print(paste0('----------', p, '--------', maxMAF, '----------'))
  unique <- read_gcs_fast(paste0('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_META_gene_signals_', p,'_', maxMAF,'_qced.txt.bgz'))
  unique$P <- unique[[p]]
  unique <- unique %>%
    filter(P < 6.7e-7)
  unique_long <- unique %>%
    select(gene_id, gene_symbol, annotation, max_MAF, phenoname, description, P) %>%
    mutate(ancestry = 'META')
  for(ancestry in ANCESTRIES[1:6]){
    ancestry = toupper(ancestry)
    print(paste0('#########', ancestry, ':'))

    tmp <- read_gcs_fast(paste0('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_', ancestry,'_gene_signals_', p,'_', maxMAF,'_qced.txt.bgz'))
    if(nrow(tmp) == 0){
      unique[[paste0('ancestry.', tolower(ancestry))]] = NA
      next
    }
    tmp$P <- tmp[[p]]
    tmp <- tmp %>%
      filter(P < 6.7e-7) %>%
      select(gene_id, gene_symbol, annotation, max_MAF, phenoname, description, P) %>%
      mutate(ancestry = ancestry)
    unique_long = rbind(unique_long, tmp)
  }
  unique_long <- unique_long %>%
    filter(!startsWith(phenoname, 'random') & !(phenoname %in% c('PP_928.1', 'PP_932.11')))
  return(unique_long)
}

add_color_scale <- function(figure, name) {
  if (name == "ancestry") {
    figure <- figure +
      scale_color_manual(
        name   = NULL,
        values = pop_colors,
        breaks = names(pops),
        labels = pops
      ) +
      scale_fill_manual(
        name   = NULL,
        values = pop_colors,
        breaks = names(pops),
        labels = pops
      ) +
      guides(
        fill  = guide_legend(nrow = 1, byrow = T, keywidth = 1.2, keyheight = 0.4),
        color = guide_legend(nrow = 1, byrow = T, keywidth = 1.2, keyheight = 0.4)
      )
  } else {
    figure <- figure +
      scale_color_jama(
        name   = "Trait type",
        breaks = c("continuous", "binary"),
        labels = c("Continuous", "Binary")
      ) +
      scale_fill_jama(
        name   = "Trait type",
        breaks = c("continuous", "binary"),
        labels = c("Continuous", "Binary")
      ) +
      guides(
        fill  = guide_legend(nrow = 2, byrow = TRUE, keywidth = 1.2, keyheight = 0.4),
        color = guide_legend(nrow = 2, byrow = TRUE, keywidth = 1.2, keyheight = 0.4)
      )
  }

  return(figure)
}

plot_cdf <- function(data,
                     field,
                     group       = NULL,
                     save        = FALSE,
                     output_path = "~/Dropbox (Partners HealthCare)/aou/phenotype/figures/phenotype_cdf/") {

  if (is.null(group)) {
    cdf_data <- data %>%
      dplyr::arrange(get(field)) %>%
      dplyr::mutate(
        id      = row_number(),
        n_total = dplyr::n(),
        cdf     = id / n_total
      )

    figure <- cdf_data %>%
      ggplot() +
      aes(x = get(field), y = cdf)

  } else {
    cdf_data <- data %>%
      dplyr::arrange(get(field)) %>%
      dplyr::group_by(get(group)) %>%
      dplyr::mutate(
        id      = row_number(),
        n_total = dplyr::n(),
        cdf     = id / n_total
      )

    figure <- cdf_data %>%
      ggplot() +
      aes(x = get(field), y = cdf * 100, color = get(group))

    figure <- add_color_scale(figure, group)
  }

  figure <- figure +
    labs(
      x = str_to_title(str_replace_all(field, "_", " ")),
      y = "Proportion"
    ) +
    geom_line() +
    geom_hline(yintercept = 100, lty = 2) +
    themes +
    labs(
      x        = "Number of Associations",
      y        = "Phenotype Percentile",
    ) +
    scale_x_log10(labels = scales::comma) +
    geom_line(linewidth = 0.9, alpha = 0.85)  +
    theme_classic()+
    theme(
      plot.title       = element_text(face = "bold", size = 14, margin = margin(b = 4)),
      plot.subtitle    = element_text(color = "grey40", size = 10, margin = margin(b = 10)),
      plot.margin      = unit(c(0.5, 0.5, 0.3, 0.3), "cm"),
      axis.title       = element_text(size = 11),
      axis.text        = element_text(color = "grey30"),
      legend.position  = "top",
      legend.title     = element_text(face = "bold", size = 10),
      legend.text      = element_text(size = 9)
    )

  if (save) {
    suffix <- if_else(is.null(group), "", paste0("_by_", group))
    png(
      paste0(output_path, "supp_figure_26_cdf_", field, suffix, ".png"),
      width  = 5,
      height = 3,
      units  = "in",
      res    = 300
    )
    print(figure)
    dev.off()
  }

  return(figure)
}


# Supplementary Figure 26 in the manuscript.
# Preserve the CDF denominator: all eligible tested phenotypes, including zero hits.
# Unlike the manuscript association totals, this figure does not exclude correlated phenotypes.
cdf_pheno_universe <- full_pheno_sum %>%
  dplyr::filter(!category %in% c('onset', 'progression'),
                !startsWith(phenoname, 'random'),
                !phenoname %in% c('PP_928.1', 'PP_932.11')) %>%
  dplyr::transmute(Phenotype = phenoname, ancestry = toupper(ancestry), description, category) %>%
  dplyr::distinct()
stopifnot(!anyDuplicated(cdf_pheno_universe[c('Phenotype', 'ancestry')]))
cdf_data_dir <- path.expand(
  '~/Partners HealthCare Dropbox/Wenhan Lu/github_repo/aou_gwas/v8/results/data'
)
gwas_pruning <- readr::read_tsv(file.path(cdf_data_dir, 'distance_pruned.leads.tsv'),
                               show_col_types = FALSE)
gwas_pheno_counts <- gwas_pruning %>%
  dplyr::group_by(ancestry, Phenotype) %>%
  dplyr::summarise(before = sum(P < 5e-8),
                   after = sum(P < 5e-8 & distance_status == 'retained'), .groups = 'drop')
gwas_pheno_counts <- cdf_pheno_universe %>%
  dplyr::left_join(gwas_pheno_counts, by = c('ancestry', 'Phenotype')) %>%
  dplyr::mutate(before = dplyr::coalesce(before, 0L), after = dplyr::coalesce(after, 0L))
gwas_ld_pruned_pheno_assoc <- gwas_pheno_counts %>%
  dplyr::transmute(ancestry = tolower(ancestry), Phenotype, description, category, n_assoc = after)

burden_001_qced <- create_long_burden_data('Pvalue_Burden', '0.001')
burden_pheno_counts <- burden_001_qced %>%
  dplyr::filter(P < 6.7e-7) %>%
  dplyr::count(ancestry, Phenotype = phenoname, name = 'n_assoc')
burden_001_qced_pheno_assoc <- cdf_pheno_universe %>%
  dplyr::left_join(burden_pheno_counts, by = c('ancestry', 'Phenotype')) %>%
  dplyr::mutate(n_assoc = dplyr::coalesce(n_assoc, 0L), ancestry = tolower(ancestry)) %>%
  dplyr::rename(phenoname = Phenotype)

# Print exact numerators and denominators instead of reading percentages off the CDF.
cdf_threshold_counts <- gwas_pheno_counts %>%
  dplyr::group_by(ancestry) %>%
  dplyr::summarise(phenotypes = dplyr::n(),
    single_variant_ge10_before = sum(before >= 10),
    single_variant_ge10_after = sum(after >= 10), .groups = 'drop') %>%
  dplyr::left_join(
    burden_001_qced_pheno_assoc %>%
      dplyr::mutate(ancestry = toupper(ancestry)) %>%
      dplyr::group_by(ancestry) %>%
      dplyr::summarise(burden_ge3 = sum(n_assoc >= 3), .groups = 'drop'),
    by = 'ancestry'
  ) %>%
  dplyr::mutate(single_variant_pct_before = 100 * single_variant_ge10_before / phenotypes,
                single_variant_pct_after = 100 * single_variant_ge10_after / phenotypes,
                burden_pct = 100 * burden_ge3 / phenotypes)
print(cdf_threshold_counts, n = Inf, width = Inf)
cdf_meta_counts <- cdf_threshold_counts %>% dplyr::filter(ancestry == 'META')
with(cdf_meta_counts, cat(sprintf(paste0(
  '\nMETA: %d/%d phenotypes (%.2f%%) had >=10 LD + distance-pruned single-variant associations; ',
  '%d/%d (%.2f%%) had >=3 gene-burden associations (max MAF = 0.1%%).\n'
), single_variant_ge10_after, phenotypes, single_variant_pct_after,
  burden_ge3, phenotypes, burden_pct)))
readr::write_tsv(cdf_threshold_counts,
  file.path(cdf_data_dir, 'supplementary_figure26_phenotype_threshold_counts.tsv'))
# End Supplementary Figure 26 threshold counts.


p1 <- plot_cdf(
  gwas_ld_pruned_pheno_assoc,
  field       = "n_assoc",
  group       = "ancestry",
  save        = FALSE,
  output_path = ""
)  + ylim(25, 100)

p2 <- plot_cdf(
  burden_001_qced_pheno_assoc,
  field       = "n_assoc",
  group       = "ancestry",
  save        = FALSE,
  output_path = ""
) + ylim(85, 100)


supp_figure_26_pheno_cdf = ggpubr::ggarrange(p1, p2,
                      nrow=1, hjust = 0, widths = c(1,1),align = "h",
                      labels = c('(A) Single-variant associations', '(B) Gene burden associations'),
                      common.legend = T, font.label = list(size = 10, color = "black", face = "bold", family = 'Arial')
)
output_figure(supp_figure_26_pheno_cdf, 'supplement', 'supp_figure_26_pheno_assoc_cdf', height=3.5, width=8)
