# Gene-summary panels use the completed revision_v1 exports.
# Scale both device dimensions together; keep the existing journal aspect ratio.
# Native text sizes are set below. Embedded PNG text needs source regeneration.
figure_scale <- 0.90
source(if (file.exists('R/constants.R')) 'R/constants.R' else '~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')
main_only <- identical(Sys.getenv('AOU_MAIN_ONLY'), '1')
library(magick)
# Use enlarged-label PNGs by default; missing regenerated panels must fail visibly.
manhattan_image <- function(path) {
  image_read(sub('\\.png$', paste0(Sys.getenv('MANHATTAN_SUFFIX', '_new'), '.png'), path))
}
manhattan_path <- '~/Dropbox (Partners HealthCare)/aou/axaou/v8/'
threshold = 6.7e-7

axa_themes <- theme(
  axis.title = element_text(face = 'plain', size = 17),
  axis.text =  element_text(size = 16),
  legend.text = element_text(size = 13),
)

p_GIGYF1 <- ggdraw() +
  draw_image(manhattan_image(paste0(manhattan_path, 'gene/META/phenotype_3004501.META.Pvalue_Burden_log10_0.001.gene.manhattan_pLoF.png')))+
  theme(plot.margin = unit(c(0.5, 0, 0, 0), "cm"))
p_TIMD4 <- ggdraw() +
  draw_image(manhattan_image(paste0(manhattan_path, 'gene/META/phenotype_3022192.META.Pvalue_Burden_log10_0.001.gene.manhattan_pLoF.png')))+
  theme(plot.margin = unit(c(0.5, 0, 0, 0), "cm"))

# p_TNN <- ggdraw() +
#   draw_image(manhattan_image(paste0(manhattan_path, 'gene/META/phenotype_heart-rate-mean.META.Pvalue_Burden_log10_0.001.gene.qq_and_manhattan_pLoF.png')))+
#   theme(plot.margin = unit(c(0.5, 0, 0, 0), "cm"))

# source('~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/phecode_mega.R')
# phecode <- read_gcs_fast(paste0('gs://aou_wlu/v8_analysis/phecode_meta_gene_burden.txt.bgz')) %>%
#   dplyr::filter(max_MAF == 0.001)
# p_mega <- phecode_mega_figure(data=phecode, save_plot = F, output_path=paste0('~/Desktop/',pop, '_',  test, '_', maxmaf,'_mega_phecode.png')) +
#   theme(axis.title = element_text(size = 8, face = 'bold'),
#         axis.text = element_text(size = 6),
#         plot.margin = unit(c(0.5,0,0,0), 'cm'))

meta_detail <- read_gcs_fast(paste0('gs://aou_wlu/v8_analysis/revision_v1/aou_v8_META_gene_signals_Pvalue_Burden_0.001_qced.txt.bgz')) %>%
  dplyr::filter(!startsWith(phenoname, 'random') & !(phenoname %in% c('PP_928.1', 'PP_932.11'))) %>%
  dplyr::filter(Pvalue_Burden < 6.7e-7) %>%
  dplyr::mutate(annotation = factor(if_else(annotation == 'missenseLC', 'missense|LC', if_else(annotation == 'pLoF;missenseLC', 'pLoF|missense|LC', annotation)), levels = annotation_types2))

pleiotropic_genes <- meta_detail %>%
  dplyr::select(gene_id, gene_symbol, annotation, category, BETA_Burden) %>%
  dplyr::group_by(gene_id, gene_symbol, annotation) %>%
  dplyr::summarize(n_domain = dplyr::n_distinct(category),
                   n_pos = sum(BETA_Burden>0),
                   n_neg = sum(BETA_Burden < 0) )%>%
  dplyr::filter(n_domain > 1 & annotation != 'pLoF|missense|LC')

meta_detail_filtered <- meta_detail %>%
  dplyr::group_by(gene_id, gene_symbol, annotation) %>%
  dplyr::mutate(n_domain = dplyr::n_distinct(category)) %>%
  dplyr::filter(n_domain > 1 & annotation != 'pLoF|missense|LC')

pfhh_phecodex <- read_gcs_fast('gs://aou_wlu/v8_analysis/phenotype/pfhh_phecodex_pairwise_metrics_gene.txt.bgz')

pfhh_phecodex_annotated <- pfhh_phecodex %>%
  dplyr::mutate(pfhh_code = as.character(pfhh_code)) %>%
  merge(., pheno_info_full %>% dplyr::select(phenoname, description) %>% dplyr::distinct(), by.x = 'pfhh_code', by.y = 'phenoname', all.x = T) %>%
  merge(., pheno_info_full %>% dplyr::select(phenoname, description, disease_category) %>% dplyr::distinct(), by.x = 'phecodex', by.y = 'phenoname', all.x = T, suffix = c('.pfhh', '.phecodex'))

disease_names <- unique(pfhh_phecodex_annotated$disease_category)
icd_colors <- icd_colors[-1]
names(icd_colors) <- disease_names
icd_colors <- icd_colors[which(!is.na(names(icd_colors)))]
disease_color_scale<- scale_color_manual(name = NULL, values = icd_colors, breaks = names(icd_colors), labels = names(icd_colors))
disease_fill_scale <- scale_fill_manual(name = NULL, values = icd_colors, breaks = names(icd_colors), labels = names(icd_colors))

pfhh_phecodex_p <- read_gcs_fast(Sys.getenv('FIGURE3_PAIRED_RESULTS',
  'gs://aou_wlu/v8_analysis/revision_v1/pfhh_phecodex_signals_chunkfix_new.txt.bgz')) %>%
  tibble::as_tibble()
stopifnot(nrow(pfhh_phecodex_p) > 0,
          !anyDuplicated(pfhh_phecodex_p[c('gene_id', 'gene_symbol', 'annotation', 'max_MAF', 'phenoname', 'phenoname_1')]))
pfhh_phecodex_p <- pfhh_phecodex_p %>%
  dplyr::mutate(phenoname_1 = as.character(phenoname_1)) %>%
  merge(., pheno_info_full %>% dplyr::select(phenoname, description) %>% dplyr::distinct(), by.x = 'phenoname_1', by.y = 'phenoname', all.x = T) %>%
  merge(., pheno_info_full %>% dplyr::select(phenoname, description, disease_category) %>% dplyr::distinct(), by.x = 'phenoname', by.y = 'phenoname', all.x = T, suffix = c('.pfhh', '.phecodex'))
# pfhh_phecodex_p_for_josh <- pfhh_phecodex_p %>%
#   dplyr::mutate(
#     PhecodeX = phenoname,
#     PFHH = phenoname_1,
#     META_Pvalue_Burden.phecodex = META_Pvalue_Burden,
#     META_Pvalue_Burden.pfhh = META_Pvalue_Burden_1
#   ) %>%
#   dplyr::select(gene_id, gene_symbol, annotation, max_MAF, PhecodeX, description.phecodex, META_Pvalue_Burden.phecodex, PFHH, description.pfhh, META_Pvalue_Burden.pfhh, disease_category)
# write_tsv(pfhh_phecodex_p_for_josh, '~/Desktop/pfhh_phecodex_disease_category_comparison.tsv')

pfhh1 <- pfhh_phecodex_p %>%
  dplyr::filter(max_MAF == 0.001) %>%
  dplyr::filter(META_Pvalue_Burden_1 < 1e-4 | META_Pvalue_Burden < 1e-4) %>%
  ggplot + aes(x = -log10(META_Pvalue_Burden_1), y = -log10(META_Pvalue_Burden), color = disease_category) +
  geom_point(size = 2) +
  geom_hline(yintercept = -log10(threshold), lty = 2, lwd = 0.1) +
  geom_vline(xintercept = -log10(threshold), lty = 2, lwd = 0.1) +
  geom_abline(slope = 1, intercept = 0, lty = 2, lwd = 0.1) + themes +
  scale_x_continuous(trans = locusviz::trans_loglog_p(), labels=comma, breaks = c(0, 5, 10, 30, 100, 300, 500)) +
  scale_y_continuous(trans = locusviz::trans_loglog_p(), labels=comma, breaks = c(0, 5, 10, 30, 100, 300, 500)) +
  disease_color_scale + disease_fill_scale +
  labs(x = expression(Self-reported~-log[10](p)), y = expression(PhecodeX~-log[10](p))) +
  guides(color = guide_legend(ncol = 4, byrow = TRUE, override.aes = list(size = 3)),
         size = 'none') + axa_themes +
  theme(plot.margin = unit(c(0.3, 0.2, 0, 0), 'cm'),
        legend.position = 'top',
        legend.key = element_blank(),
        legend.key.size = unit(4.5, 'mm'),
        legend.key.spacing.x = unit(2.5, 'mm'),
        legend.key.spacing.y = unit(0.5, 'mm'),
        legend.text = element_text(size = 11, margin = margin(l = 3)),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, 'mm'))
if (!main_only) output_figure(pfhh1, folder = 'phenotype', name = 'pfhh_phecode_pvalue_new', 3, 4)


pfhh_phecodex_p <- pfhh_phecodex_p %>%
  dplyr::mutate(pfhh_yes_phecodex_no = META_Pvalue_Burden_1 < threshold & META_Pvalue_Burden > threshold,
         pfhh_no_phecodex_yes = META_Pvalue_Burden_1 > threshold & META_Pvalue_Burden < threshold) %>%
  dplyr::mutate(disease_category = factor(disease_category, levels = names(icd_colors)))
sum(pfhh_phecodex_p$META_Pvalue_Burden_1 < threshold & pfhh_phecodex_p$META_Pvalue_Burden > threshold, na.rm = T)
sum(pfhh_phecodex_p$META_Pvalue_Burden_1 > threshold & pfhh_phecodex_p$META_Pvalue_Burden < threshold, na.rm = T)
table(pfhh_phecodex_p %>% dplyr::filter(pfhh_yes_phecodex_no) %>% dplyr::select(description.phecodex, disease_category) %>% dplyr::distinct() %$% disease_category)
table(pfhh_phecodex_p %>% dplyr::filter(pfhh_no_phecodex_yes)  %>% dplyr::select(description.phecodex, disease_category) %>% dplyr::distinct()  %$% disease_category)
table(pfhh_phecodex_p %>% dplyr::filter(pfhh_yes_phecodex_no) %$% disease_category)
table(pfhh_phecodex_p %>% dplyr::filter(pfhh_no_phecodex_yes)  %$% disease_category)

# Compute both legend totals and absent category combinations from this release.
pfhh_phecodex_p_count <- pfhh_phecodex_p %>%
  dplyr::filter(pfhh_no_phecodex_yes | pfhh_yes_phecodex_no) %>%
  dplyr::mutate(label = if_else(pfhh_no_phecodex_yes, 'PhecodeX only', 'Self-reported only')) %>%
  dplyr::count(disease_category, label, name = 'n_assoc') %>%
  tidyr::complete(disease_category = unique(disease_category),
                  label = c('PhecodeX only', 'Self-reported only'), fill = list(n_assoc = 0L)) %>%
  dplyr::group_by(label) %>%
  dplyr::mutate(label = sprintf('%s (N = %d)', label, sum(n_assoc))) %>%
  dplyr::ungroup()

pfhh2 <- pfhh_phecodex_p_count %>%
  dplyr::mutate(disease_category = factor(disease_category, levels = rev(names(icd_colors))))%>%
  # Offset equal counts horizontally so paired zeros remain distinct.
  dplyr::group_by(disease_category) %>%
  dplyr::mutate(count_hjust = if_else(duplicated(n_assoc), -1.6, -0.25)) %>%
  dplyr::ungroup() %>%
  ggplot + aes(x = disease_category, y = n_assoc, color = disease_category,
               fill = disease_category, alpha = label, group = interaction(label, disease_category)) +
  geom_col(position = position_dodge(width = 0.94), linewidth = 0.2, width = 0.78) +
  geom_text(aes(label = n_assoc, hjust = count_hjust), alpha = 1, position = position_dodge(width = 0.94),
            size = 3.7, show.legend = FALSE) +
  scale_alpha_discrete(name = NULL, range = c(0.4, 1)) +
  disease_color_scale + disease_fill_scale +
  labs(x = NULL, y = 'Number of associations') + themes +
  guides(alpha = guide_legend(nrow = 1), color = 'none', fill = 'none') +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  coord_flip() + axa_themes +
  theme(axis.text.y = element_text(size = 12),
        plot.margin = margin(8, 6, 2, 12),
        legend.position = 'bottom',
        legend.key.size = unit(4, 'mm'),
        legend.margin = margin(2, 0, 2, 0),
        legend.box.spacing = unit(1, 'mm'))
pfhh2
if (!main_only) output_figure(pfhh2, folder = 'phenotype', name = 'pfhh_phecode_association_comparison_new', 3, 4)



############################################
# Opposite phenotype correlation analysis: #
############################################
pheno_list <- c(meta_detail_filtered  %>%
                  dplyr::select(phenoname) %>%
                  dplyr::distinct() %$%
                  phenoname)

pheno_corr <- read_gcs_fast('gs://aou_wlu/v8_analysis/pheno_corr.txt.bgz')
sub_pheno_corr <- pheno_corr %>%
  dplyr::filter(i_pheno %in% pheno_list & j_pheno %in% pheno_list)

result_list <- list()
for(gene in c(pleiotropic_genes %>% dplyr::filter(n_pos > 0 & n_neg > 0) %$% gene_symbol)){
  print(paste0('--------------------', gene, '---------------'))
  sub_meta_detail <- meta_detail_filtered %>% dplyr::filter(gene_symbol == gene) %>% dplyr::select(gene_symbol, phenoname, description, annotation, BETA_Burden)
  pheno_list <- c(meta_detail %>% dplyr::filter(gene_symbol == gene) %$% phenoname)
  tmp <- sub_pheno_corr %>%
    dplyr::filter(i_pheno %in% pheno_list & j_pheno %in% pheno_list)%>%
    merge(., sub_meta_detail, by.x = 'i_pheno', by.y = 'phenoname', all.x = T)  %>%
    merge(., sub_meta_detail, by.x = c('gene_symbol',  'annotation', 'j_pheno'), by.y = c('gene_symbol',  'annotation', 'phenoname'), all.x = T, suffixes=c('.i', '.j')) %>%
    dplyr::mutate(corr_sign = sign(entry) > 0, beta_sign = sign(BETA_Burden.i) == sign(BETA_Burden.j))
  filtered <- tmp %>% dplyr::ungroup() %>% dplyr::filter(corr_sign != beta_sign & entry^2 > 0.005) %>%
    dplyr::select(gene_symbol, annotation, description.i, description.j, corr=entry, BETA_Burden.i, BETA_Burden.j)
  result_list[[gene]] <- filtered
  print(filtered)
}
result_df <- dplyr::bind_rows(result_list)
if (!main_only) write_tsv(result_df, '~/Dropbox (Partners HealthCare)/aou_v8/tables/supplementary_data6.tsv')

##################################################################
# Trait correlation range for the concordant pleiotropy examples #
# highlighted in the text (PCSK9, TSHR):                         #
##################################################################
# Unlike the opposite-direction analysis above, PCSK9/TSHR are cited as *concordant*
# (same-direction) pleiotropy examples. Reporting the min/max pairwise phenotype correlation
# among each gene's associated phenotypes shows whether that "multiple phenotypes" claim
# reflects genuinely distinct traits, or is largely driven by traits already highly
# correlated with one another (e.g. LDL and total cholesterol).
# sub_pheno_corr (built earlier in this script) is filtered against whatever `pheno_list`
# happened to be bound to at the time -- and pheno_list is a reused variable name, reassigned
# by the gene loop above and elsewhere in this file. By the time this block ran, sub_pheno_corr
# had silently drifted stale (confirmed: 87 rows / 174 phenotypes vs. the full 424-phenotype
# pleiotropic universe, with only 1/7 of PCSK9's phenotypes present -- that's what produced the
# near-empty results, not a merge bug). Rebuild the correlation subset fresh, under its own
# name, so this block doesn't depend on leftover state from earlier in the script.
all_pleiotropic_phenos <- meta_detail_filtered %>% dplyr::ungroup() %>% dplyr::select(phenoname) %>% dplyr::distinct() %$% phenoname
pleiotropy_highlight_corr_pool <- pheno_corr %>%
  dplyr::filter(i_pheno %in% all_pleiotropic_phenos & j_pheno %in% all_pleiotropic_phenos)

highlighted_pleiotropy_corr <- list()
for(gene in c('PCSK9', 'TSHR')){
  # Trait correlation is a property of the phenotype PAIR, not of which annotation triggered
  # the gene association -- so use the full phenotype set across all of the gene's annotations
  # (TSHR has 9 distinct phenotypes but 15 gene/annotation/phenotype rows: several phenotypes
  # are significant under >1 annotation, e.g. both pLoF and missense|LC). Joining descriptions
  # from the per-annotation meta_detail_filtered fanned out on every multi-annotation phenotype
  # in the very first merge (annotation isn't yet a column on the correlation table to join on),
  # which is what produced the earlier Cartesian blow-up. Using pheno_info_full (one row per
  # phenotype) for descriptions instead avoids the fan-out at its source.
  pheno_list_gene <- meta_detail_filtered %>% dplyr::ungroup() %>% dplyr::filter(gene_symbol == gene) %$% unique(phenoname)
  pheno_lookup <- pheno_info_full %>% dplyr::select(phenoname, description) %>% dplyr::distinct()
  tmp <- pleiotropy_highlight_corr_pool %>%
    dplyr::filter(i_pheno %in% pheno_list_gene & j_pheno %in% pheno_list_gene & i_pheno != j_pheno) %>%
    merge(., pheno_lookup, by.x = 'i_pheno', by.y = 'phenoname', all.x = T) %>%
    merge(., pheno_lookup, by.x = 'j_pheno', by.y = 'phenoname', all.x = T, suffixes = c('.i', '.j')) %>%
    dplyr::mutate(gene_symbol = gene) %>%
    dplyr::select(gene_symbol, description.i, description.j, corr = entry)
  highlighted_pleiotropy_corr[[gene]] <- tmp
  print(paste0('--------------------', gene, '---------------'))
  print(tmp %>% dplyr::arrange(corr))
}
highlighted_pleiotropy_corr_df <- dplyr::bind_rows(highlighted_pleiotropy_corr)

highlighted_pleiotropy_corr_range <- highlighted_pleiotropy_corr_df %>%
  dplyr::group_by(gene_symbol) %>%
  dplyr::summarize(
    n_pairs = dplyr::n(),
    min_corr = min(corr, na.rm = TRUE),
    max_corr = max(corr, na.rm = TRUE),
    .groups = 'drop'
  )
highlighted_pleiotropy_corr_range

##########################
# Pleiotropy upset plot: #
##########################
format_entries <- function(x) {
  x <- as.numeric(x)
  x[is.na(x)] <- 0
  as.integer(x > 0)
}

categories <- c('Lab measurements', 'Physical measurements', 'Phecode', 'PhecodeX', 'Prescriptions', 'Self-reported')
names(categories) <- c('lab_measurement', 'physical_measurement', 'mcc2_phecode', 'mcc2_phecodex', 'r_drug', 'self-reported')

gene_upset <- meta_detail_filtered %>%
  dplyr::mutate(category = if_else(category %in% c('pfhh_survey', 'mhwb_survey'), 'self-reported', category))%>%
  dplyr::mutate(category = factor(category, levels = names(categories), labels = categories)) %>%
  dplyr::group_by(gene_id, gene_symbol, annotation, max_MAF, category) %>%
  dplyr::summarize(
    n_sig_per_domain = dplyr::n()
  ) %>%
  dplyr::mutate(presence = if_else(n_sig_per_domain > 0, 1, 0)) %>%
  pivot_wider(., id_cols = 1:4, names_from = 'category', values_from = 'presence') %>%
  dplyr::ungroup(.) %>%
  dplyr::mutate(across(5:last_col(), format_entries))  %>%
  dplyr::mutate(n_domains = `Lab measurements` +
                  `Physical measurements` + PhecodeX + Prescriptions+
                  `Self-reported`) %>%
  dplyr::filter(n_domains > 1) %>%
  dplyr::select(-n_domains)


gene_upset_detail <- gene_upset %>%
  dplyr::select(1:4) %>%
  merge(., meta_detail_filtered, by = c('gene_id', 'gene_symbol', 'annotation', 'max_MAF'), all.x = T)

if (!main_only) write_tsv(gene_upset_detail, '~/Dropbox (Partners HealthCare)/aou_v8/tables/supplementary_data5.tsv')
length(table(gene_upset_detail %>% dplyr::mutate(label = paste0(gene_id, '-', annotation)) %$% label))

p_pleiotropy <- upset(
  gene_upset ,
  intersect = categories[c(1:2,4:6)],
  name = '',
  # queries = list(
  #   upset_query(set = categories['lab_measurement'], fill = category_colors[categories['lab_measurement']]),
  #   upset_query(set = categories['physical_measurement'], fill = category_colors[categories['physical_measurement']]),
  #   # upset_query(set = categories['mhwb_survey'], fill = category_colors[categories['mhwb_survey']]),
  #   upset_query(set = categories['pfhh_survey'], fill = category_colors[categories['pfhh_survey']]),
  #   upset_query(set = categories['mcc2_phecodex'], fill = category_colors[categories['mcc2_phecodex']]),
  #   upset_query(set = categories['r_drug'], fill = category_colors[categories['r_drug']])
  # ),
  queries = list(
    upset_query(set = categories['lab_measurement'], fill = 'white'),
    upset_query(set = categories['physical_measurement'], fill = 'white'),
    upset_query(set = categories['mhwb_survey'], fill = 'white'),
    upset_query(set = categories['pfhh_survey'], fill = 'white'),
    upset_query(set = categories['mcc2_phecodex'], fill = 'white'),
    upset_query(set = categories['r_drug'], fill = 'white')
  ),
  base_annotations=list(
    ' '=(
      intersection_size(
        text=list(
          vjust=-0.1,
          size = 5
        ),
        mapping=aes(fill=annotation),
        bar_number_threshold=1,  # show all numbers on top of bars
        width=0.5,   # reduce width of the bars
      )
      # add some space on the top of the bars
      + scale_y_continuous(expand=expansion(mult=c(0, 0.18)), limits = c(0, NA))
      + annotation_fill_scale
      +labs(x=NULL, y=NULL, color = NULL, fill=NULL)
      + theme(
        # hide grid lines
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        # show axis lines
        axis.line.x=element_line(colour='black', linewidth = 0.1),
        axis.line.y=element_blank(),
        axis.text.y=element_blank(),
        legend.text = element_text(size=11, color = 'black'),
        legend.position = 'inside',
        legend.position.inside = c(0.97, 0.98),
        legend.justification = c(1, 1),
        legend.direction = 'vertical',
        legend.title = element_blank()
      )+
        guides(
          fill = guide_legend(keywidth = 0.8, keyheight = 0.5)
        )
    )
  ),
  stripes=upset_stripes(
    geom=geom_segment(size=5),  # make the stripes larger
    colors=c('grey95', 'white')
  ),
  matrix=intersection_matrix(
    geom=geom_point(
      shape='circle filled',
      size=1.5,
      stroke=0.45
    ),
  )+ labs(x=NULL, y=NULL),
  height_ratio = 1.15,
  set_sizes = FALSE,
  themes=upset_modify_themes(
    list(
      'intersections_matrix'=theme(text=element_text(size=15, color='black')),
      'overall_sizes'=theme(axis.text.x=element_text(size=15, vjust = 1))
    )
  )
) + labs(x='Phenotypic domain combinations', y = NULL) + axa_themes +
  theme(axis.text.y = element_text(size = 14, colour = 'black'))

if (!main_only) output_figure(p_pleiotropy, 'main', 'figure3_pleiotropy_new', height =4, width =7.5)

p_pfhh_phecodex = ggpubr::ggarrange(
  pfhh1 ,
  pfhh2,
  labels = c('c', 'd'),
  # common.legend=T here would keep only one legend (pfhh1's disease-category color scale),
  # dropping pfhh2's alpha (self-reported vs. PhecodeX) legend since it's a different scale
  ncol =1, heights = c(1, 1.03), hjust=0, vjust = 1, common.legend = F,
  font.label = list(size = 20, color = "black", face = "bold", family = 'Arial'))

# The TIMD4 companion panel is retired; retain the two Manhattan panels,
# the self-report/PhecodeX comparison, and the pleiotropy panel.
figure3 <- ggpubr::ggarrange(
  p_GIGYF1,
  p_TIMD4,
  p_pfhh_phecodex + theme(plot.margin = unit(c(0.2,0,0,0), 'cm')),
  p_pleiotropy,
  labels = c('a', 'b', '', 'e'), hjust = 0, vjust = 1,
  heights = c(1.1, 1.1, 3, 1.3),
  font.label = list(size = 20, color = "black", face = "bold", family = 'Arial'),
  ncol = 1
)
output_figure(figure3, 'main', 'figure3_new',
              height = 405*figure_scale/25.4, width = 89*2*figure_scale/25.4)
