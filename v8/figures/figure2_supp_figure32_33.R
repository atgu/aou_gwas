# Gene panels use the completed revision_v1 exports (Batch 8458007).
# Scale both device dimensions together; keep the existing journal aspect ratio.
# Native text retains its point size. Embedded PNG text needs source regeneration.
figure_scale <- 0.95
# Main Figure 2 and Supplementary Figures 32-33.
source(if (file.exists('R/constants.R')) 'R/constants.R' else '~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')
supp_only <- identical(Sys.getenv('AOU_SUPP_ONLY'), '1')
main_only <- !supp_only && identical(Sys.getenv('AOU_MAIN_ONLY'), '1')
figure2_table_dir <- path.expand('~/Partners HealthCare Dropbox/Wenhan Lu/aou_v8/tables')
dir.create(figure2_table_dir, recursive = TRUE, showWarnings = FALSE)
# Use the same font engine as the column-width measurements for main Figure 2.
figure2_png <- function(filename, width, height) {
  ragg::agg_png(filename, width = width, height = height, units = 'in', res = 300)
}
output_figure2 <- function(figure, folder, name, height, width) {
  if (!endsWith(name, '_new')) name <- paste0(name, '_new')
  if (folder == 'main' || startsWith(name, 'supp_figure_32_')) {
    previous_text_options <- showtext::showtext_opts()
    showtext::showtext_opts(dpi = 300)
    on.exit(showtext::showtext_opts(previous_text_options), add = TRUE)
    filename <- path.expand(file.path('~/Dropbox (Partners HealthCare)/aou_v8/figures', folder, paste0(name, '.png')))
    figure2_png(filename, width, height)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(figure)
  } else {
    output_figure(figure, folder, name, height, width)
  }
}


# This independent variant-number block is unchanged and opt-in for this refresh.
if (tolower(Sys.getenv('REFRESH_FIGURE2_VARIANT_NUMBERS', 'false')) %in% c('true', '1')) {
# Manuscript numbers: heterogeneity of LD + 500-kb distance-pruned META leads.
# Inputs share the phenotype filters used for the 48,831 -> 22,805 comparison.
# Significance in >=2 groups is assessed from ancestry GWAS P < 5e-8;
# the variant need not be the retained lead in each ancestry. META is not a group.
figure2_variant_data_dir <- path.expand('~/Partners HealthCare Dropbox/Wenhan Lu/aou_v8/data')
figure2_variant_output_dir <- path.expand(
  '~/Partners HealthCare Dropbox/Wenhan Lu/github_repo/aou_gwas/v8/results/data'
)
figure2_meta_leads <- readr::read_tsv(
  file.path(figure2_variant_output_dir, 'distance_pruned.manuscript.leads.tsv'),
  show_col_types = FALSE
) %>%
  dplyr::filter(ancestry == 'META', distance_status == 'retained') %>%
  dplyr::transmute(phenoname = Phenotype, SNP) %>%
  dplyr::distinct()

read_figure2_variant_signals <- function(anc) {
  filename <- paste0('aou_v8_', anc, '_ACAF_signals_qced')
  cache <- file.path(figure2_variant_data_dir, 'cache/supp_figure_x_GWAS_analysis',
                     paste0(filename, '.rds'))
  x <- if (file.exists(cache)) readRDS(cache) else read_gcs_fast(paste0(
    'gs://aou_wlu/v8_analysis/paper_preparation/summary/', filename, '.txt.bgz'
  ))
  tibble::as_tibble(x) %>%
    dplyr::filter(phenoname %in% figure2_meta_leads$phenoname) %>%
    dplyr::mutate(SNP = paste0(locus, ':', stringr::str_replace_all(
      stringr::str_remove_all(alleles, '\\[|\\]|"|\\s'), ',', ':'
    ))) %>%
    dplyr::semi_join(figure2_meta_leads, by = c('phenoname', 'SNP'))
}
figure2_variant_meta <- read_figure2_variant_signals('META') %>%
  dplyr::select(phenoname, SNP, meta_pop, Q) %>%
  dplyr::distinct() %>%
  dplyr::mutate(
    k = stringr::str_count(meta_pop, '"(?:AFR|AMR|EAS|EUR|MID|SAS)"'),
    # Cochran's Q uses k - 1 degrees of freedom, with k contributing groups:
    # https://pmc.ncbi.nlm.nih.gov/articles/PMC3197760/
    Q_df = k - 1,
    log_P_het = dplyr::if_else(is.finite(Q) & Q_df >= 1,
      stats::pchisq(Q, df = Q_df, lower.tail = FALSE, log.p = TRUE), NA_real_),
    P_het = exp(log_P_het),
    neg_log10_P_het = -log_P_het / log(10),
    het_pos = log_P_het < log(0.05)
  )
figure2_variant_ancestry <- dplyr::bind_rows(lapply(
  c('AFR', 'AMR', 'EAS', 'EUR', 'MID', 'SAS'), function(anc) {
    read_figure2_variant_signals(anc) %>%
      dplyr::filter(Pvalue < 5e-8) %>%
      dplyr::transmute(phenoname, SNP, ancestry = anc, BETA, AF_Allele2) %>%
      dplyr::distinct()
  }
))
stopifnot(!anyDuplicated(figure2_variant_meta[c('phenoname', 'SNP')]),
          !anyDuplicated(figure2_variant_ancestry[c('phenoname', 'SNP', 'ancestry')]))
figure2_variant_shared <- figure2_variant_ancestry %>%
  dplyr::group_by(phenoname, SNP) %>%
  dplyr::summarise(n_sig = dplyr::n_distinct(ancestry),
    opposite_direction = any(BETA > 0, na.rm = TRUE) & any(BETA < 0, na.rm = TRUE),
    .groups = 'drop') %>%
  dplyr::filter(n_sig >= 2) %>%
  dplyr::left_join(figure2_variant_meta, by = c('phenoname', 'SNP'))

# AF ranges use significant groups that contributed to the corresponding META.
figure2_variant_af <- figure2_variant_ancestry %>%
  dplyr::inner_join(figure2_variant_shared, by = c('phenoname', 'SNP')) %>%
  dplyr::filter(stringr::str_detect(meta_pop, ancestry), is.finite(AF_Allele2)) %>%
  dplyr::group_by(phenoname, SNP) %>%
  dplyr::summarise(n_groups = dplyr::n_distinct(ancestry),
    AF_range = max(AF_Allele2) - min(AF_Allele2),
    het_pos = dplyr::first(het_pos),
    neg_log10_P_het = dplyr::first(neg_log10_P_het), .groups = 'drop') %>%
  dplyr::filter(n_groups >= 2, !is.na(het_pos), is.finite(neg_log10_P_het))
figure2_variant_af_summary <- figure2_variant_af %>%
  dplyr::group_by(het_pos) %>%
  dplyr::summarise(n = dplyr::n(), median_AF_range = median(AF_range), .groups = 'drop')
figure2_variant_wilcox <- stats::wilcox.test(AF_range ~ het_pos,
  data = figure2_variant_af, exact = FALSE)
figure2_variant_cor <- stats::cor.test(figure2_variant_af$AF_range,
  figure2_variant_af$neg_log10_P_het, method = 'pearson')
figure2_variant_numbers <- figure2_variant_shared %>%
  dplyr::summarise(
    associations = dplyr::n(), n_with_Q = sum(!is.na(het_pos)),
    heterogeneous = sum(het_pos, na.rm = TRUE),
    percent_heterogeneous = 100 * mean(het_pos, na.rm = TRUE),
    opposite_direction = sum(opposite_direction),
    percent_opposite_direction = 100 * opposite_direction / associations,
    opposite_and_heterogeneous = sum(figure2_variant_shared$opposite_direction & het_pos, na.rm = TRUE)
  ) %>%
  dplyr::mutate(AF_associations = nrow(figure2_variant_af),
    median_AF_range_heterogeneous = figure2_variant_af_summary$median_AF_range[figure2_variant_af_summary$het_pos],
    median_AF_range_nonheterogeneous = figure2_variant_af_summary$median_AF_range[!figure2_variant_af_summary$het_pos],
    wilcoxon_p = figure2_variant_wilcox$p.value,
    pearson_r = unname(figure2_variant_cor$estimate), pearson_p = figure2_variant_cor$p.value)
cat('\nFigure 2: manuscript-filtered LD + distance-pruned variant associations\n')
print(figure2_variant_numbers, width = Inf)
print(figure2_variant_af_summary)
with(figure2_variant_numbers, cat(sprintf(paste0(
  '\nAmong %d associations, %d (%.1f%%) showed nominal heterogeneity; ',
  '%d (%.2f%%) had opposite effect directions, of which %d showed heterogeneity.\n',
  'Median AF ranges: %.2f vs %.2f percentage points (heterogeneous vs nonheterogeneous); ',
  'Wilcoxon P = %.3g. Pearson r = %.3f, P = %.3g.\n'
), associations, heterogeneous, percent_heterogeneous, opposite_direction,
  percent_opposite_direction, opposite_and_heterogeneous,
  100 * median_AF_range_heterogeneous, 100 * median_AF_range_nonheterogeneous,
  wilcoxon_p, pearson_r, pearson_p)))
readr::write_tsv(figure2_variant_shared,
  file.path(figure2_variant_output_dir, 'figure2_distance_pruned_variant_heterogeneity.tsv'))
readr::write_tsv(figure2_variant_numbers,
  file.path(figure2_variant_output_dir, 'figure2_distance_pruned_variant_numbers.tsv'))
readr::write_tsv(figure2_variant_af,
  file.path(figure2_variant_output_dir, 'figure2_distance_pruned_variant_AF_ranges.tsv'))
# End Figure 2 single-variant manuscript numbers.
}


# Install and load necessary libraries
if (!require("ComplexUpset")) install.packages("ComplexUpset")
if (!require("tidyr")) install.packages("tidyr")
library(ComplexUpset)
library(tidyr)

category_colors <- c('#334195', '#d56f3e', '#7e57c2', '#4f345a','#880d1e', '#43aa8b')
category_labels <- c('Lab\nmeasurements', 'Physical\nmeasurements', 'Phecode', 'PhecodeX', 'Prescriptions', 'Self-reported')
categories <- category_labels
names(category_colors) <- category_labels
category_color_scale<- scale_color_manual(name = NULL, values = category_colors, breaks = names(category_colors), labels = category_labels)
category_fill_scale <- scale_fill_manual(name = NULL, values = category_colors, breaks = names(category_colors), labels = category_labels)

if (!supp_only) {
gene_burden_001 <- rbind(read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_AFR_gene_signals_Pvalue_Burden_0.001_qced.txt.bgz'),
                         read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_AMR_gene_signals_Pvalue_Burden_0.001_qced.txt.bgz'),
                         read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_EAS_gene_signals_Pvalue_Burden_0.001_qced.txt.bgz'),
                         read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_EUR_gene_signals_Pvalue_Burden_0.001_qced.txt.bgz'),
                         read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_MID_gene_signals_Pvalue_Burden_0.001_qced.txt.bgz'),
                         read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_SAS_gene_signals_Pvalue_Burden_0.001_qced.txt.bgz'),
                         read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_META_gene_signals_Pvalue_Burden_0.001_qced.txt.bgz') %>%
                           dplyr::select(-N, -n_cases, -n_controls, -ancestries) %>% dplyr::mutate(ancestry = 'META')
) %>%
  dplyr::filter(!startsWith(phenoname, 'random') & !(phenoname %in% c('PP_928.1', 'PP_932.11')))

# Supplementary Table 9. Group and META burden counts before phenotype correlation pruning.
# Export refreshed counts alongside the plots, including zero-discovery groups.
figure2_gene_numbers <- gene_burden_001 %>%
  dplyr::filter(Pvalue_Burden < 6.7e-7) %>%
  dplyr::distinct(ancestry, gene_id, annotation, phenoname) %>%
  dplyr::mutate(ancestry = factor(ancestry, levels = c('AFR', 'AMR', 'EAS', 'EUR', 'MID', 'SAS', 'META')),
                annotation = factor(annotation, levels = c('pLoF', 'missenseLC', 'pLoF;missenseLC', 'synonymous'))) %>%
  dplyr::count(ancestry, annotation, name = 'n_associations', .drop = FALSE)
if (!main_only) readr::write_tsv(figure2_gene_numbers, file.path(figure2_table_dir, 'figure2_gene_counts_revision_v1.tsv'))
print(tibble::as_tibble(figure2_gene_numbers), n = Inf)

lof_upset <- gene_burden_001 %>% dplyr::filter(annotation == 'pLoF') %>%
  dplyr::filter(sig) %>%
  dplyr::distinct()


}

aou_info_wide <-  read_tsv('~/Dropbox (Partners HealthCare)/aou_v8/data/phenotype/aou_v8_phenotype_info_qced_with_meta.tsv')  %>%
  dplyr::filter(pheno_sex == 'both') %>%
  dplyr::mutate(presence = 1, ancestry = tolower(ancestry)) %>%
  dplyr::distinct(phenoname, ancestry, presence) %>%
  pivot_wider(.,
              names_from = ancestry,                # Create columns from `group`
  names_expand = TRUE,
              values_from = presence,            # Use the `presence` column
              values_fill = 0  # Ensure missing values are filled with 0
  ) %>%
  dplyr::mutate(all_6 = (afr+amr+eas+eur+mid+sas == 6),
         big_3_only = (afr+amr+eur == 3) & (afr+amr+eas+eur+mid+sas == 3),
         big_3_at_least = (afr+amr+eur == 3)) %>%
  dplyr::select(phenoname, all_6, big_3_only, big_3_at_least)


if (!supp_only) {
data <- lof_upset %>%
  merge(., pheno_info_full %>% dplyr::select(phenoname, disease_category) %>% dplyr::distinct(), by = 'phenoname') %>%
  dplyr::filter(sig & !(phenoname %in% c('PP_928.1', 'PP_932.11')) & annotation == 'pLoF') %>%
  dplyr::mutate(ancestry = factor(ancestry, levels=toupper(names(pops)), labels=pops), presence = 1)

# Reshape the data to wide format
data_wide <- pivot_wider(
  data %>% dplyr::select(-gene_symbol, -Pvalue_Burden, -BETA_Burden) %>% dplyr::distinct(),
  names_from = ancestry,                # Create columns from `group`
  values_from = presence,            # Use the `presence` column
  values_fill = 0  # Ensure missing values are filled with 0
) %>%
  dplyr::mutate(category = if_else(category %in% c('pfhh_survey', 'mhwb_survey'), 'self-reported', category))%>%
  dplyr::mutate(category = factor(category, levels = c('lab_measurement', 'physical_measurement', 'mcc2_phecodex', 'r_drug', 'self-reported'),
                           labels=c("Lab\nmeasurements", "Physical\nmeasurements", "PhecodeX", "Prescriptions", 'Self-reported'))) %>%
  merge(., aou_info_wide, by = 'phenoname')

p_top <- upset(
  data_wide %>% dplyr::filter(big_3_at_least),
  intersect = c('AFR-like', 'AMR-like', 'EAS-like', 'EUR-like', 'META'),
  name = '',
  queries = list(
    upset_query(set = 'AFR-like', fill = pop_colors["afr"]),
    upset_query(set ='AMR-like', fill = pop_colors["amr"]),
    upset_query(set = 'EAS-like', fill = pop_colors["eas"]),
    upset_query(set = 'EUR-like', fill = pop_colors["eur"]),
    # upset_query(set = pops['mid'], fill = pop_colors["mid"]),
    # upset_query(set = pops['sas'], fill = pop_colors["sas"]),
    upset_query(set = 'META', fill = pop_colors["meta"])
  ),
  base_annotations=list(
    ' '=(
      intersection_size(
        text=list(
          vjust=-0.1,
          size = 6
        ),
        mapping=aes(fill=category),
        bar_number_threshold=1,  # show all numbers on top of bars
        width=0.5,   # reduce width of the bars
      )
      # add some space on the top of the bars
      + scale_y_continuous(expand=expansion(mult=c(0, 0.18)), limits = c(0, NA))
      + scale_fill_manual(name = NULL, values = category_colors, breaks = names(category_colors), labels = gsub('\n', ' ', category_labels))
      +labs(x=NULL, y=NULL)
      + theme(
        # hide grid lines
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        # show axis lines
        axis.line.x=element_line(colour='black', linewidth = 0.1),
        axis.line.y=element_blank(),
        axis.text.y=element_blank(),
        legend.text = element_text(size = 18, color = 'black'),
        legend.position = 'inside',
        legend.position.inside = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.key.size = unit(6, 'mm'),
        legend.direction = 'vertical'
      )+
        guides(
          fill = guide_legend(ncol = 2, byrow = TRUE)
        )
    )
  ),
  stripes=upset_stripes(
    geom=geom_segment(size=5),  # make the stripes larger
    colors=c('grey95', 'white')
  ),
  # to prevent connectors from getting the colorured
  # use `fill` instead of `color`, together with `shape='circle filled'`
  matrix=intersection_matrix(
    geom=geom_point(
      shape='circle filled',
      size=3.5,
      stroke=0.45
    ),
  )+ labs(x=NULL, y=NULL),
  # set_sizes=(
  #   upset_set_size(geom=geom_bar(width = 0.8), position='right') +
  #     geom_text(aes(label=..count..), hjust=1, stat='count', size = 3, color = 'white') +
  #     theme(
  #     # axis.line.x=element_line(colour='black'),
  #     # axis.ticks.x=element_line()
  #       panel.grid.major = element_blank(),
  #       panel.grid.minor = element_blank(),
  #       # strip.background = element_blank(),
  #     axis.text.x = element_blank()
  #   ) + labs(x = NULL, y= NULL) + scale_y_log10()
  # ),
  # guides='over',

  set_sizes= FALSE,
  themes=upset_modify_themes(
    list(
      'intersections_matrix'=theme(text=element_text(size=15, color='black')),
      'overall_sizes'=theme(axis.text.x=element_text(size=15, vjust = 1))
    )
  ),
  # annotations =list(
  #       'Phenotype category'=list(
  #           aes=aes(x=intersection, fill=category),
  #           geom=list(
  #               geom_bar(stat='count', position='fill', na.rm=TRUE),
  #               scale_fill_manual(name = NULL, values = category_colors, breaks = names(category_colors), labels = category_labels)
  #           )
  #       )
  #   )
  # sort_sets='ascending',
  # sort_intersections='ascending'
) + labs(x=NULL, y = NULL) + axa_themes
p_top
if (!main_only) output_figure2(p_top, 'main', 'figure2_upper_upset_plot_CAF_weight_v2_revision_v1', 4, 10)

}

multi_ancestry <- rbind(read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_AFR_meta_component_Pvalue_Burden_raw.txt.bgz') %>% dplyr::select(-N_eff),
                        read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_AMR_meta_component_Pvalue_Burden_raw.txt.bgz') %>% dplyr::select(-N_eff),
                        read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_EAS_meta_component_Pvalue_Burden_raw.txt.bgz') %>% dplyr::select(-N_eff),
                        read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_EUR_meta_component_Pvalue_Burden_raw.txt.bgz') %>% dplyr::select(-N_eff),
                        read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_MID_meta_component_Pvalue_Burden_raw.txt.bgz') %>% dplyr::select(-N_eff),
                        read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_SAS_meta_component_Pvalue_Burden_raw.txt.bgz') %>% dplyr::select(-N_eff)
) %>%
  dplyr::distinct()
meta_explode <- read_gcs_fast('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_meta_gene_signals_Pvalue_Burden_0.001_qced_exploded.txt.bgz') %>%
  dplyr::mutate(meta_p = Pvalue_Burden, meta_N = N, ancestry = tolower(ancestry)) %>%
  dplyr::select(-Pvalue_Burden, -N) %>%
  dplyr::filter(sig ) %>%
  dplyr::distinct()
library(stringr)

truncate_sentence <- function(x, n = 4) {
  vapply(x, function(s) {
    if (is.na(s) || !nzchar(s)) return(s)
    # normalize any Unicode spaces to regular spaces, then squish
    s <- str_replace_all(s, "\\p{Z}+", " ")
    s <- str_squish(s)
    words <- str_split(s, " ", simplify = FALSE)[[1]]
    if (length(words) > n) {
      paste(paste(words[seq_len(n)], collapse = " "), "...")
    } else {
      s
    }
  }, character(1))
}


full_data <- meta_explode %>%
  dplyr::filter(annotation == 'pLoF') %>%
  dplyr::mutate(ancestry = toupper(ancestry)) %>%
  merge(., multi_ancestry %>% dplyr::filter(max_MAF == 0.001), all.x = T, by = c('gene_id', 'gene_symbol', 'annotation', 'phenoname', 'description', 'category', 'max_MAF', 'ancestry')) %>%
  dplyr::mutate(description = str_split(description, '\\[') %>% map_chr(., 1)) %>%
  dplyr::mutate(description = trimws(description, which = "right")) %>%
  # dplyr::mutate(association = paste0(truncate_sentence(str_to_sentence(description)), if_else(!(category %in% c('physical_measurement', 'lab_measurement')), paste0('|', str_pad(phenoname, width = 9, side = "left")), '') , '|', str_pad(gene_symbol, width = 8, side = "left"))) %>%
  dplyr::mutate(association = paste0(str_to_sentence(description), if_else(!(category %in% c('physical_measurement', 'lab_measurement')), paste0('|', str_pad(phenoname, width = 9, side = "left")), '') , '|', str_pad(gene_symbol, width = 8, side = "left"))) %>%
  dplyr::mutate(association = if_else(grepl('itamin d', association), str_replace(association, 'itamin d', 'itamin D'), association)) %>%
  dplyr::mutate(association = if_else(grepl('itamin b', association), str_replace(association, 'itamin b', 'itamin B'), association)) %>%
  dplyr::mutate(association = if_else(grepl('itamin c', association), str_replace(association, 'itamin c', 'itamin C'), association)) %>%
  dplyr::mutate(association = if_else(grepl('itamin a', association), str_replace(association, 'itamin a', 'itamin A'), association)) %>%
  dplyr::mutate(association = if_else(grepl('Mch', association), str_replace(association, 'Mch', 'MCH'), association)) %>%
  dplyr::mutate(association = if_else(grepl('hdl', association), str_replace(association, 'hdl', 'HDL'), association)) %>%
  dplyr::filter(complete.cases(.)) %>%
  dplyr::group_by(association) %>%
  dplyr::mutate(n_big_3 = sum(as.integer(ancestry %in% c('AFR', 'AMR', 'EUR')))) %>%
  dplyr::filter(n_big_3 == 3) %>%
  # Retain the exported column name for compatibility. The normalized contribution
  # retains the CAF term and sqrt(N_eff / N) from export_gene_summary.py.
  dplyr::mutate(unweighted_Z = weighted_Z/sqrt(N),
         total_unweighted_Z = sum(unweighted_Z),
         total_Z = sum(weighted_Z),
         oppo_sign = any(weighted_Z > 0) + any(weighted_Z < 0)) %>%
  # dplyr::filter(oppo_sign == 1) %>%
  dplyr::mutate(prop_Z = weighted_Z/total_Z,
         prop_unweighted_Z = unweighted_Z/total_unweighted_Z) %>%
  dplyr::mutate(total_prop_Z = sum(prop_Z),
         total_prop_unweighted_Z = sum(prop_unweighted_Z)) %>%
  merge(., aou_info_wide, by = 'phenoname') %>%
  dplyr::distinct() %>%
  dplyr::arrange(desc(total_unweighted_Z))


full_data_filtered_table <- full_data %>%
  dplyr::group_by(association) %>%
  dplyr::mutate(n_significant = sum(Pvalue_Burden < 6.7e-7)) %>%
  dplyr::filter(n_significant == 0) %>%
  # dplyr::filter(meta_N > 150000) %>%
  # dplyr::filter(meta_N > 280000 | category == 'lab_measurement') %>%
  dplyr::mutate(prop_N = N/sum(N),
         prop_Z = unweighted_Z/sum(unweighted_Z))
print(nrow(full_data_filtered_table %>% dplyr::select(gene_id, gene_symbol, annotation, phenoname) %>% dplyr::distinct()))
print(nrow(full_data %>% dplyr::select(gene_id, gene_symbol, annotation, phenoname) %>% dplyr::distinct()))
if (!main_only && !supp_only) readr::write_tsv(full_data_filtered_table, file.path(figure2_table_dir, 'supplementary_data3_revision_v1.tsv'))

full_data_filtered <- full_data %>%
  dplyr::group_by(association) %>%
  dplyr::mutate(n_significant = sum(Pvalue_Burden < 6.7e-7)) %>%
  dplyr::filter(n_significant == 0) %>%
  # dplyr::filter(meta_N > 150000) %>%
  # dplyr::filter(meta_N > 280000 | category == 'lab_measurement') %>%
  dplyr::filter(category != 'physical_measurement') %>%
  dplyr::mutate(prop_N = N/sum(N),
                prop_Z = unweighted_Z/sum(unweighted_Z))


# Render label fields as independent columns; proportional fonts need no padding.
element_component_labels <- function(size = 14.5) {
  # constants.R loads emojifont, which enables showtext. Register the same font
  # there too; otherwise showtext silently draws wider fallback glyphs.
  if (!'Arial Narrow' %in% sysfonts::font_families()) {
    font <- systemfonts::match_fonts('Arial Narrow')
    sysfonts::font_add('Arial Narrow', regular = font$path)
  }
  element <- element_text(family = 'Arial Narrow', size = size, colour = 'black',
                          hjust = 1, margin = margin(r = 4))
  class(element) <- c('element_component_labels', class(element))
  element
}

element_grob.element_component_labels <- function(element, label = '', y = NULL, ...) {
  fields <- stringr::str_split(as.character(label), stringr::fixed('|'))
  stopifnot(length(unique(lengths(fields))) == 1)
  columns <- lapply(seq_len(length(fields[[1]])), function(i)
    stringr::str_trim(vapply(fields, function(x) x[i], character(1))))
  # Shorten display text only. Keep association keys, codes and gene symbols intact.
  columns[[1]] <- dplyr::recode(columns[[1]],
    'Cholesterol.total/cholesterol in HDL' = 'Total chol./HDL-C',
    'Non high density lipoprotein cholesterol' = 'Non-HDL-C',
    'High density lipoprotein' = 'HDL',
    'Total cholesterol' = 'Total chol.',
    'Activated partial thromboplastin time' = 'aPTT',
    'Prothrombin time' = 'PT',
    'Mean corpuscular volume' = 'MCV',
    'Mean platelet volume' = 'MPV',
    'Red cell distribution width' = 'RDW',
    'Nucleated erythrocytes' = 'Nucleated RBCs',
    'Monocyte percentage' = 'Monocytes (%)',
    'Alkaline phosphatase' = 'ALP',
    'Alanine aminotransferase' = 'ALT',
    'Aspartate aminotransferase' = 'AST',
    'Bilirubin.total' = 'Total bilirubin',
    'Lump or mass in breast or nonspecific abnormal breast exam' = 'Breast mass or nonspecific abnormal exam',
    'Disorders of fluid, electrolyte and acid-base balance' = 'Fluid, electrolyte and acid-base disorders',
    'Disorders of mineral metabolism and mineral deficiencies' = 'Mineral metabolism disorders and deficiencies',
    'Malignant neoplasm of other and ill-defined sites' = 'Cancer of other and ill-defined sites',
    'Malignant neoplasm of the breast' = 'Breast cancer',
    'Abnormal findings on diagnostic imaging of lung' = 'Abnormal lung imaging',
    'Other disorders of the kidney and ureters' = 'Other kidney and ureter disorders',
    'Cancer (solid tumor, excluding bcc)' = 'Solid tumor (excluding BCC)')
  gp <- grid::gpar(fontfamily = element$family, fontsize = element$size, col = 'black')
  # cowplot measures on a temporary PDF device that may lack this font.
  # Use installed font metrics consistently for both assembly and PNG rendering.
  widths <- lapply(columns, function(x) grid::unit(max(systemfonts::string_width(
    x, family = element$family, size = element$size, res = 300))/300, 'in') + grid::unit(0.5, 'mm'))
  gap <- grid::unit(2.5, 'mm')
  offset <- grid::unit(0, 'mm')
  children <- list()
  for (i in rev(seq_along(columns))) {
    children[[length(children) + 1]] <- grid::textGrob(columns[[i]],
      x = grid::unit(1, 'npc') - element$margin[2] - offset, y = y,
      hjust = 1, gp = gp)
    offset <- offset + widths[[i]] + gap
  }
  # Match the axis title grob contract so ggplot reserves the measured label width.
  grid::gTree(children = do.call(grid::gList, children),
    widths = grid::unit.c(element$margin[4], offset - gap, element$margin[2]),
    heights = grid::unit(1, 'null'), cl = 'titleGrob')
}

plot_component_bars <- function(data, association_levels, value_column = 'unweighted_Z',
                                value_label = 'Normalized Z-score contribution', label_width = 48, aligned_labels = FALSE, z_limits = NULL) {
  data <- data %>%
    dplyr::mutate(ancestry = tolower(ancestry),
                  association = factor(association, levels = association_levels),
                  category = if_else(endsWith(category, 'measurement'), 'Lab measurements', category)) %>%
    dplyr::filter(category %in% c('mcc2_phecodex', 'Lab measurements'))
  rows <- data %>%
    dplyr::group_by(category, association) %>%
    dplyr::summarize(overall_contribution = sum(unweighted_Z), .groups = 'drop') %>%
    dplyr::arrange(category, association) %>%
    dplyr::mutate(panel = dplyr::case_when(
      category != 'Lab measurements' ~ 'PhecodeX',
      overall_contribution > 0 ~ 'Lab measurements (+)',
      overall_contribution < 0 ~ 'Lab measurements (-)',
      overall_contribution == 0 ~ 'Lab measurements (0)',
      .default = NA_character_)) %>%
    dplyr::mutate(panel = factor(panel, levels = c('Lab measurements (+)',
                                                 'Lab measurements (-)',
                                                 'Lab measurements (0)', 'PhecodeX')),
                  label = stringr::str_wrap(stringr::str_squish(
                    stringr::str_replace_all(as.character(association), stringr::fixed('|'), ' | ')), width = label_width),
                  lines = stringr::str_count(label, '\n') + 1) %>%
    dplyr::group_by(panel) %>%
    dplyr::mutate(label = if (aligned_labels) as.character(association) else label,
                  lines = stringr::str_count(label, '\n') + 1) %>%
    dplyr::mutate(position = cumsum((lines + dplyr::lag(lines, default = 0))/2 + 0.1)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(position = position + as.integer(panel) * (sum(lines) + 10))
  data <- dplyr::left_join(data, rows, by = c('category', 'association'))
  ggplot(data, aes(x = position, y = .data[[value_column]], fill = ancestry)) +
    geom_col(width = 0.85) +
    geom_hline(yintercept = 0, color = 'black', linewidth = 0.2) +
    scale_x_continuous(breaks = rows$position, labels = rows$label,
                       expand = expansion(add = max(rows$lines)/2)) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 3)) +
    scale_fill_manual(name = NULL, values = pop_colors, breaks = names(pops), labels = pops) +
    coord_flip(ylim = z_limits) +
    facet_wrap(~panel, ncol = 3, scales = 'free', labeller = label_wrap_gen(width = if (aligned_labels) 12 else 18)) +
    labs(x = NULL, y = value_label) +
    theme_classic() + themes +
    theme(axis.text.y = if (aligned_labels) element_component_labels() else
            element_text(size = 11, family = 'sans', lineheight = 0.7),
          axis.text.x = element_text(size = 10),
          axis.title = element_text(size = 12),
          strip.text = element_text(size = 10),
          legend.position = 'bottom', legend.text = element_text(size = 11),
          panel.spacing.x = unit(0.25, 'cm'),
          plot.margin = margin(6, 6, 6, 6)) +
    guides(fill = guide_legend(nrow = 1, keywidth = 0.6, keyheight = 0.3))
}
# Continue each group across two columns, keeping its ordering and scale.
plot_component_layout <- function(data, association_levels, value_column = 'unweighted_Z',
                                  value_label = 'Normalized Z-score contribution') {
  base <- plot_component_bars(data, association_levels, aligned_labels = TRUE)
  rows <- base$data %>% dplyr::ungroup() %>%
    dplyr::distinct(association, panel) %>% dplyr::arrange(panel, association)
  groups <- split(as.character(rows$association), rows$panel, drop = TRUE)
  # With flipped axes the last factor level is at the top of each column.
  halves <- lapply(groups, function(ids) {
    ids <- rev(ids)
    split(ids, ceiling(seq_along(ids) / ceiling(length(ids)/2)))
  })
  plots <- list()
  for (group in names(groups)) {
    subset <- dplyr::filter(data, association %in% groups[[group]])
    # Positive and negative contributions stack separately around zero.
    totals <- subset %>% dplyr::group_by(association, positive = .data[[value_column]] > 0) %>%
      dplyr::summarise(total = sum(.data[[value_column]]), .groups = 'drop')
    limits <- range(0, totals$total)
    for (ids in halves[[group]]) {
      plots[[length(plots) + 1]] <- plot_component_bars(
        dplyr::filter(subset, association %in% ids), association_levels, value_column, value_label,
        aligned_labels = TRUE, z_limits = limits) +
        theme(axis.text.x = element_text(size = 11), axis.title.x = element_blank(),
              plot.margin = margin(3, 5, 3, 4),
              strip.text = element_blank(), strip.background = element_blank())
    }
  }
  legend_plot <- plots[[1]] + guides(fill = guide_legend(nrow = 1)) +
    theme(legend.text = element_text(size = 17), legend.key.size = unit(6, 'mm'),
          legend.margin = margin(0, 0, 0, 0))
  legend <- gtable::gtable_filter(ggplotGrob(legend_plot), 'guide-box-bottom')
  plots <- lapply(plots, function(p) p + theme(legend.position = 'none'))
  # Both rows share the same midpoint. Only the two labs within a half
  # share their remaining bar space after accounting for label widths.
  disease <- halves[['PhecodeX']]
  lab_groups <- halves[names(halves) != 'PhecodeX']
  labs <- unlist(lab_groups, recursive = FALSE)
  lab_pairs <- split(plots[seq_along(labs)], rep(seq_along(lab_groups), lengths(lab_groups)))
  lab_pairs <- lapply(lab_pairs, function(pair) {
    do.call(gridExtra::gtable_cbind, lapply(pair, ggplotGrob))
  })
  lab_row <- cowplot::plot_grid(plotlist = lab_pairs, nrow = 1)
  disease_row <- cowplot::plot_grid(plotlist = plots[length(labs) + seq_along(disease)], nrow = 1)
  footer <- cowplot::plot_grid(
    cowplot::ggdraw() + cowplot::draw_label(value_label, size = 12),
    legend, ncol = 1, rel_heights = c(1, 1))
  # The headers span the labels and bars together, using the same split as the plots.
  header <- function(label) {
    grid::grobTree(grid::rectGrob(gp = grid::gpar(fill = '#E6E6E6', col = 'white', lwd = 2)),
                   grid::textGrob(label, gp = grid::gpar(fontsize = 16, fontface = 'bold')))
  }
  lab_headers <- cowplot::plot_grid(plotlist = lapply(names(lab_groups), header), nrow = 1)
  heights <- c(1.45, max(lengths(labs)) + 1.55, 1.45, max(lengths(disease)) + 1.55, 3.5)
  cowplot::plot_grid(lab_headers, lab_row, header('PhecodeX'), disease_row, footer,
                     ncol = 1, rel_heights = heights)
}
if (!supp_only) {
p_bottom <- plot_component_layout(full_data_filtered, unique(full_data$association))

p_bottom

if (!main_only) output_figure2(p_bottom, 'main', 'figure2_lower_component_plot_revision_v1', 10, 15)

# Reserve top padding for the complete UpSet grob, not only its last subplot.
p_top_padded <- cowplot::ggdraw() +
  cowplot::draw_plot(p_top, x = 0.005, y = 0, width = 0.99, height = 0.95)
# Leave room for the panel letter above the full-width lab headers.
p_bottom_padded <- p_bottom + theme(plot.margin = margin(t = 30))
pp = ggpubr::ggarrange(p_top_padded,
                       p_bottom_padded, ncol=1, hjust = 0, heights =c(0.92, 2.08), vjust=1, label.y=0.99,
                       labels = c('a',
                                  'b'),
                       font.label = list(size = 20, color = "black", face = "bold", family = 'Arial'), common.legend = FALSE
                       # Category and ancestry fills have different meanings; retain both legends.
)
output_figure2(pp, 'main', 'figure2_new', height=350*figure_scale/25.4, width=183*2*figure_scale/25.4)
}
if (!main_only) {





full_data %>%
  dplyr::group_by(association) %>%
  dplyr::mutate(prop_N = N/sum(N),
                prop_Z = unweighted_Z/sum(unweighted_Z))%>%
  dplyr::group_by(ancestry) %>%
  dplyr::summarize(avg_Z = mean(prop_Z),
                   avg_N = mean(prop_N)) %>%
  dplyr::summarize(tidy(cor.test(avg_Z, avg_N)))

supp_figure_33_avg_proportion_z_scores_vs_avg_n <- full_data %>%
  dplyr::group_by(association) %>%
  dplyr::mutate(
    prop_N = N / sum(N),
    prop_Z = unweighted_Z / sum(unweighted_Z)
  ) %>%
  dplyr::group_by(ancestry) %>%
  dplyr::summarize(
    avg_Z = mean(prop_Z),
    avg_N = mean(prop_N)
  ) %>%
  dplyr::mutate(ancestry = tolower(ancestry)) %>%
  ggplot() +
  aes(x = avg_N, y = avg_Z, color = ancestry) +
  geom_abline(
    intercept = 0, slope = 1,
    linetype = "dashed", color = "grey60", linewidth = 0.5
  ) +
  geom_point(size = 4, alpha = 0.9) +
  scale_color_manual(name = NULL, values = pop_colors, breaks = names(pops), labels = pops) +
  labs(x = 'Mean sample-size share',
       y = 'Mean share of normalized\nZ-score contribution') +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, NA)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, NA)) +
  themes +
  theme(axis.title = element_text(size = 14), axis.text = element_text(size = 12),
        legend.position = 'bottom', legend.text = element_text(size = 12),
        legend.key.size = unit(5, 'mm'), legend.key.spacing.x = unit(2, 'mm'),
        legend.location = 'plot', legend.box.spacing = unit(1, 'mm')) +
  guides(color = guide_legend(nrow = 1))

supp_figure_33_avg_proportion_z_scores_vs_avg_n
output_figure2(supp_figure_33_avg_proportion_z_scores_vs_avg_n, 'supplement', 'supp_figure_33_avg_proportion_z_scores_vs_avg_n_revision_v1', height=4.2, width=7)


# Keep the original proportions. Lab sign refers to the signed total before division.
supp_figure_32_proportion_z_scores <- plot_component_layout(
  full_data_filtered, unique(full_data$association),
  value_column = 'prop_Z', value_label = 'Share of total normalized Z-score contribution')
output_figure2(supp_figure_32_proportion_z_scores, 'supplement',
               'supp_figure_32_proportion_z_scores_revision_v1', height = 14, width = 14)
}
