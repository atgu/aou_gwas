# Extended Data Figure 2. Sex-stratified association analysis of GLP-1 analogue prescriptions
# (A10BJ), type 2 diabetes (EM_202.2), and obesity (EM_236.1).
# a, Number of cases and controls (with prevalence, %) for each of the three phenotypes, in the
#    combined-sex, female-only, and male-only cohorts.
# b, Manhattan plot of genome-wide common-variant (ACAF) association results for A10BJ in the
#    combined-sex meta-analysis (META).
# c, Overlap in case sets between type 2 diabetes, obesity, and A10BJ prescriptions, combined-sex.
# d, Manhattan plot of A10BJ association results in the female-only meta-analysis.
# e, Overlap in case sets between type 2 diabetes, obesity, and A10BJ prescriptions, females only.
# f, Manhattan plot of A10BJ association results in the male-only meta-analysis.
# g, Overlap in case sets between type 2 diabetes, obesity, and A10BJ prescriptions, males only.
# h, Sex-specific single-variant effect estimates with 95% intervals.
# i, Sex-specific -log10(P) for the same variants. The diagonal denotes equality.
#    Variants with P < 5e-8 in at least one scan (both sexes, male or female)
#    are grouped by nearest protein-coding gene, without LD pruning.
source(if (file.exists('R/constants.R')) 'R/constants.R' else '~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')
library(magick)
ext_figure2_path <- '~/Dropbox (Partners HealthCare)/aou_v8/figures/main/ext_figure2/'


sub_pheno_info <- read_tsv('~/Dropbox (Partners HealthCare)/aou_v8/data/phenotype/aou_v8_phenotype_info_qced_with_meta.tsv') %>%
  filter(ancestry == 'META' & phenoname %in% c('EM_202.2', 'EM_236.1', 'A10BJ')) %>%
  select(phenoname, category, description, n_cases, n_controls, pheno_sex) %>%
  distinct() %>%
  mutate(prevalence = n_cases/(n_cases + n_controls)) %>%
  mutate(label = paste0(phenoname, ': ', str_to_sentence(description)),
         Ntotal = n_cases + n_controls,
         pheno_sex = factor(str_to_sentence(pheno_sex), levels = c('Both', 'Female', 'Male'))) %>%
  mutate(label = str_replace_all(label, 'glp', 'GLP'))

# sub_pheno_info %>%
#   ggplot + aes(x = pheno_sex, y = prevalence, color = pheno_sex) +
#   geom_point(position = position_jitterdodge()) +
#   labs(x = NULL) + scale_y_continuous(label = percent, breaks = c(0, 0.05, 0.1, 0.15 ,0.2, 0.25)) +
#   facet_wrap(~label, strip.position = "bottom") +
#   themes +
#   theme(
#     strip.placement = "inside", # Places labels outside the plot area
#     axis.ticks.x = element_blank(),
#     axis.text.x = element_blank(),
#     legend.direction = 'vertical',
#     legend.position = 'right'
#   ) +
#   scale_color_manual(name = NULL, values = c('#757575', '#CC3333', '#0088DE'), breaks = c('Both', 'Female', 'Male'))

extfigure2_top <- sub_pheno_info %>%
  pivot_longer(., names_to = 'Case/Control', values_to = 'N', cols = c('n_cases', 'n_controls')) %>%
  mutate(`Case/Control` = factor(str_to_sentence(str_replace(`Case/Control`, 'n_', '')), levels = c('Controls', 'Cases'))) %>%
  ggplot + aes(x = pheno_sex, y = N, color = pheno_sex, fill = pheno_sex) +
  geom_col(aes(alpha = `Case/Control`)) +
  labs(x = NULL) + scale_y_continuous(label = comma, limits = c(0, 350000)) +
  facet_wrap(~label, strip.position = "bottom", labeller = label_wrap_gen(width = 25)) +
  themes +
  theme(
    strip.placement = "inside", # Places labels outside the plot area
    axis.ticks.x = element_blank(),
    axis.text.x = element_blank(),
    legend.direction = 'vertical',
    legend.position = 'right'
  ) +
  scale_alpha_discrete(name = NULL, range = c(0.2, 1)) +
  scale_fill_manual(name = NULL, values = c('#757575', '#CC3333', '#0088DE'), breaks = c('Both', 'Female', 'Male')) +
  scale_color_manual(name = NULL, values = c('#757575', '#CC3333', '#0088DE'), breaks = c('Both', 'Female', 'Male')) +
  geom_text(data = sub_pheno_info, aes(label = percent(prevalence), y = Ntotal), size = 3.5, vjust = -1, show.legend = F)
extfigure2_top


# Regenerated variant plots retain the two original labels in each stratum.
drug_panel <- function(suffix) {
  path <- file.path(ext_figure2_path, paste0('v8_analysis_A10BJ_sex_comparison_phenotype_A10BJ',
                                            suffix, '.META.Pvalue_log10.variant.manhattan_new.png'))
  if (!file.exists(path)) stop('Missing enlarged Manhattan plot: ', path)
  ggdraw() + draw_image(image_read(path)) +
    theme(plot.margin = unit(c(0.5, 0, 0, 0), 'cm'))
}
p_drug <- drug_panel('')
p_drug_male <- drug_panel('_male')
p_drug_female <- drug_panel('_female')

p_venn <- ggdraw() +
  draw_image(image_read(paste0(ext_figure2_path, 'ext_figure2c.png')))+
  theme(plot.margin = unit(c(0.5, 0, 0, 0), "cm"))

p_venn_male <- ggdraw() +
  draw_image(image_read(paste0(ext_figure2_path, 'ext_figure2g.png')))+
  theme(plot.margin = unit(c(0.5, 0, 0, 0), "cm"))

p_venn_female <- ggdraw() +
  draw_image(image_read(paste0(ext_figure2_path, 'ext_figure2e.png')))+
  theme(plot.margin = unit(c(0.5, 0, 0, 0), "cm"))

#################################################################
# A10BJ significant-hit BETA and P-value comparison, male vs.   #
# female, one point per significant locus (row of 2 panels).    #
#################################################################
# Source: A10BJ_sex_comparison.py -- outer-joins META/MALE/FEMALE-only SAIGE results and keeps
# every locus significant (P < 5e-8) in at least one of the three, with BETA/SE/Pvalue from each.
a10bj_sex_hits <- read_gcs_fast('gs://aou_wlu/v8_analysis/A10BJ_sex_comparison/A10BJ_significant_hits_meta_male_female.tsv')

# Restrict to the two loci of interest (by nearest_gene, not the "GENE:rsID" label) and color
# by gene rather than the full label.
a10bj_sex_hits_2gene <- a10bj_sex_hits %>%
  filter(nearest_gene %in% c('TCF7L2', 'FTO'))

library(rcartocolor)
clrs <- carto_pal(12, "Bold")
gene_colors <- c('TCF7L2' = clrs[6], 'FTO' = clrs[7])
scale_gene_color <- scale_color_manual(name = 'Nearest gene', values = gene_colors)

source('v8/figures/check_extfigure2_variants.R')
check_extfigure2_variants(a10bj_sex_hits_2gene)

p_a10bj_beta_sex <- a10bj_sex_hits_2gene %>%
  ggplot + aes(x = BETA_male, y = BETA_female, color = nearest_gene) +
  geom_abline(intercept = 0, slope = 1, lty = 2, lwd = 0.3, color = 'grey40') +
  geom_errorbarh(aes(xmin = BETA_male - 1.96*SE_male, xmax = BETA_male + 1.96*SE_male), height = 0, alpha = 0.2) +
  geom_errorbar(aes(ymin = BETA_female - 1.96*SE_female, ymax = BETA_female + 1.96*SE_female), width = 0, alpha = 0.2) +
  geom_point() +
  labs(x = 'BETA (male)', y = 'BETA (female)') +
  scale_gene_color +
  themes

p_a10bj_pvalue_sex <- a10bj_sex_hits_2gene %>%
  ggplot + aes(x = -log10(Pvalue_male), y = -log10(Pvalue_female), color = nearest_gene) +
  geom_abline(intercept = 0, slope = 1, lty = 2, lwd = 0.3, color = 'grey40') +
  geom_point() +
  labs(x = expression(-log[10]~italic(P)~'(male)'), y = expression(-log[10]~italic(P)~'(female)')) +
  scale_gene_color +
  themes

p_a10bj_sex_comparison <- ggpubr::ggarrange(p_a10bj_beta_sex, p_a10bj_pvalue_sex, ncol = 2, labels = c('h', 'i'),
                                            font.label = list(size = 10, color = "black", face = "bold", family = 'Arial'),
                                            common.legend = TRUE, legend = 'right')
p_a10bj_sex_comparison
output_figure(p_a10bj_sex_comparison, 'main/ext_figure2', 'extfigure2_a10bj_sex_comparison_new', height = 3, width = 7)

# Export panels h and i separately, retaining their panel labels and individual legends.
extfigure2_h <- ggpubr::ggarrange(
  p_a10bj_beta_sex,
  labels = 'h',
  font.label = list(size = 10, color = 'black', face = 'bold', family = 'Arial'),
  legend = 'right'
)
extfigure2_i <- ggpubr::ggarrange(
  p_a10bj_pvalue_sex,
  labels = 'i',
  font.label = list(size = 10, color = 'black', face = 'bold', family = 'Arial'),
  legend = 'right'
)
output_figure(extfigure2_h, 'main/ext_figure2', 'extfigure2_h_new', height = 3, width = 4)
output_figure(extfigure2_i, 'main/ext_figure2', 'extfigure2_i_new', height = 3, width = 4)


extfigure2_both = ggpubr::ggarrange(p_drug, p_venn + theme(plot.margin = unit(c(0,0.5,0,0), 'cm')),
                                    labels = c('b',
                                               'c'

                                    ), hjust=0, vjust = 1, widths = c(1.7,1.2),
                                    font.label = list(size = 10, color = "black", face = "bold", family = 'Arial'),
                                    nrow=1)
extfigure2_both

output_figure(extfigure2_both, 'main/ext_figure2', 'extfigure2_both_new', height =2, width = 8)

extfigure2_female = ggpubr::ggarrange(p_drug_female, p_venn_female + theme(plot.margin = unit(c(0,0.5,0,0), 'cm')),
                                      labels = c('d',
                                                 'e'
                                      ), hjust=0, vjust = 1, widths = c(1.7,1.2),
                                      font.label = list(size = 10, color = "black", face = "bold", family = 'Arial'),
                                      nrow=1)
extfigure2_female

output_figure(extfigure2_female, 'main/ext_figure2', 'extfigure2_female_new', height =2, width = 8)

extfigure2_male = ggpubr::ggarrange(p_drug_male, p_venn_male + theme(plot.margin = unit(c(0,0.5,0,0), 'cm')),
                                    labels = c('f',
                                               'g'
                                    ), hjust=0, vjust = 1, widths = c(1.7,1.2),
                                    font.label = list(size = 10, color = "black", face = "bold", family = 'Arial'),
                                    nrow=1)
extfigure2_male

output_figure(extfigure2_male, 'main/ext_figure2', 'extfigure2_male_new', height =2, width = 8)

extfigure2 = ggpubr::ggarrange(extfigure2_top+ theme(plot.margin = unit(c(0.6,0,0,0), 'cm')),
                               extfigure2_both + theme(plot.margin = unit(c(0,0,0,0), 'cm')),
                               extfigure2_female + theme(plot.margin = unit(c(0,0,0,0), 'cm')),
                               extfigure2_male + theme(plot.margin = unit(c(0,0,0,0), 'cm')),
                               p_a10bj_sex_comparison + theme(plot.margin = unit(c(0.2,0,0,0), 'cm')),
                               labels = c('a',
                                          '', '', '', ''
                               ), hjust=0, vjust = 1.2, heights = c(1.3,1.2,1.2, 1.2, 1.5),
                               font.label = list(size = 10, color = "black", face = "bold", family = 'Arial'),
                               ncol=1)
output_figure(extfigure2, 'main', 'extfigure2_new', height =8.5, width = 6)

############################################################################
# Archived: 3-way version of the above (META vs. MALE-only vs. FEMALE-only, #
# all 3 pairwise combinations, for both BETA and -log10(P), 6 panels total).#
# Was additive to p_a10bj_sex_comparison above (male vs. female only), not  #
# a replacement -- kept here, commented out, in case it's wanted again.     #
############################################################################
# # Generalizes the per-gene correlation + paired-test + "larger in" logic used for the male-vs-
# # female panels above to whichever two groups a panel compares.
# make_comparison_panel <- function(data, metric, group1, group2) {
#   x_col <- paste0(metric, '_', group1)
#   y_col <- paste0(metric, '_', group2)
#
#   if (metric == 'BETA') {
#     xse_col <- paste0('SE_', group1); yse_col <- paste0('SE_', group2)
#     plot_data <- data %>%
#       mutate(x = .data[[x_col]], y = .data[[y_col]],
#              xmin = x - 1.96 * .data[[xse_col]], xmax = x + 1.96 * .data[[xse_col]],
#              ymin = y - 1.96 * .data[[yse_col]], ymax = y + 1.96 * .data[[yse_col]])
#   } else {
#     plot_data <- data %>% mutate(x = -log10(.data[[x_col]]), y = -log10(.data[[y_col]]))
#   }
#
#   gene_summary <- plot_data %>%
#     group_by(nearest_gene) %>%
#     dplyr::summarize(r = safe_cor(x, y), paired_p = safe_paired_p(x, y),
#                      mean_x = mean(abs(x), na.rm = TRUE), mean_y = mean(abs(y), na.rm = TRUE),
#                      .groups = 'drop') %>%
#     mutate(larger_group = if_else(mean_x > mean_y, group1, group2))
#
#   label <- gene_summary %>%
#     mutate(line = paste0(nearest_gene, ': r = ', fmt_stat(r), ', larger in ', larger_group,
#                          ' (paired P = ', fmt_stat(paired_p), ')')) %>%
#     pull(line) %>% paste(collapse = '\n')
#
#   if (metric == 'BETA') {
#     xlab_txt <- paste0('BETA (', group1, ')'); ylab_txt <- paste0('BETA (', group2, ')')
#   } else {
#     xlab_txt <- bquote(-log[10]~italic(P)~'('*.(group1)*')')
#     ylab_txt <- bquote(-log[10]~italic(P)~'('*.(group2)*')')
#   }
#
#   p <- plot_data %>%
#     ggplot() + aes(x = x, y = y, color = nearest_gene) +
#     geom_abline(intercept = 0, slope = 1, lty = 2, lwd = 0.3, color = 'grey40')
#
#   if (metric == 'BETA') {
#     p <- p +
#       geom_errorbarh(aes(xmin = xmin, xmax = xmax), height = 0) +
#       geom_errorbar(aes(ymin = ymin, ymax = ymax), width = 0)
#   }
#
#   p +
#     geom_point(size = 2.5) +
#     annotate('text', x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3, size = 2.6, label = label) +
#     labs(x = xlab_txt, y = ylab_txt) +
#     scale_gene_color +
#     themes
# }
#
# group_pairs <- list(c('male', 'female'), c('male', 'meta'), c('female', 'meta'))
# beta_panels_3way <- lapply(group_pairs, function(gp) make_comparison_panel(a10bj_sex_hits_2gene, 'BETA', gp[1], gp[2]))
# pvalue_panels_3way <- lapply(group_pairs, function(gp) make_comparison_panel(a10bj_sex_hits_2gene, 'Pvalue', gp[1], gp[2]))
#
# p_a10bj_sex_comparison_3way <- ggpubr::ggarrange(
#   plotlist = c(beta_panels_3way, pvalue_panels_3way), ncol = 3, nrow = 2,
#   common.legend = TRUE, legend = 'right'
# )
# p_a10bj_sex_comparison_3way
# output_figure(p_a10bj_sex_comparison_3way, 'main', 'extfigure2_a10bj_sex_comparison_3way', height = 5.5, width = 9)

# library(ggVennDiagram)
#
# load_venn_data <- function(sex){
#   if(sex == 'male'){
#     T2D_only   <- 8593
#     Obesity_only <- 9605
#     A10BJ_only <- 224
#
#     T2D_Obesity   <- 7309
#     T2D_A10BJ     <- 944
#     Obesity_A10BJ <- 470
#
#     T2D_Obesity_A10BJ <- 2882
#   }else if(sex == 'female'){
#     T2D_only   <- 7640
#     Obesity_only <- 25877
#     A10BJ_only <- 740
#
#     T2D_Obesity   <- 11284
#     T2D_A10BJ     <- 945
#     Obesity_A10BJ <- 2326
#
#     T2D_Obesity_A10BJ <- 4968
#   }else{
#     T2D_only   <- 16233
#     Obesity_only <- 35482
#     A10BJ_only <- 964
#
#     T2D_Obesity   <- 18593
#     T2D_A10BJ     <- 1889
#     Obesity_A10BJ <- 2796
#
#     T2D_Obesity_A10BJ <- 7850
#
#   }
#   # Triple-overlap items
#   items_ABC <- paste0("T2D_Obesity_A10BJ_", seq_len(T2D_Obesity_A10BJ))
#
#   # Pairwise-only regions
#   items_AB  <- paste0("T2D_Obesity_", seq_len(T2D_Obesity))
#   items_AC  <- paste0("T2D_A10BJ_",   seq_len(T2D_A10BJ))
#   items_BC  <- paste0("Obesity_A10BJ_", seq_len(Obesity_A10BJ))
#
#   # Singleton regions
#   items_A <- paste0("T2D_",    seq_len(T2D_only))
#   items_B <- paste0("Obesity_", seq_len(Obesity_only))
#   items_C <- paste0("A10BJ_",   seq_len(A10BJ_only))
#
#   setT2D    <- c(items_A, items_AB, items_AC, items_ABC)
#   setObesity <- c(items_B, items_AB, items_BC, items_ABC)
#   setA10BJ  <- c(items_C, items_AC, items_BC, items_ABC)
#
#   venn_list <- list(
#     T2D     = setT2D,
#     Obesity = setObesity,
#     A10BJ   = setA10BJ
#   )
#
#   return(venn_list)
# }
#
#
#
# myPalette <- colorRampPalette(rev(brewer.pal(11, "YlGnBu")))
#
# plot_venn_diagram <- function(data){
#   venn <- ggVennDiagram(data, set_color = c("#92c5de","#f4a582","#b2abd2"),
#                              label = "both",          # "count", "percent", "both", "none"
#                              label_alpha = 0.5,          # 0 = no white boxes behind numbers
#                              label_font  = "Arial",# font family for region labels
#                              label_color = "black",
#                              label_size  = 2, hjust = 0,
#                              set_size  = 3,    # size of set names
#
#                              edge_lty   = "solid",     # circle line type
#                              edge_size  = 1) +         # circle line width) +
#     # scale_fill_gradientn(colors = c('#887a7e', '#8f89bb', '#bea0b6')) +
#     scale_fill_gradientn(
#       colours = c('white')
#     )+
#     coord_sf(clip = "off") +
#     theme(legend.position = "none")
#   venn$data$region$label <- scales::comma(venn$data$region$count)
#
#   return(venn)
# }
#
#
#
#
# venn_male <- plot_venn_diagram(load_venn_data('male'))
# venn_female <- plot_venn_diagram(load_venn_data('female'))
# venn_both <- plot_venn_diagram(load_venn_data('both'))
