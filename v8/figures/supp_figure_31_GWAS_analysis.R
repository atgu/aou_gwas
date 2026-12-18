# Supplementary Figure 31.
source(if (file.exists('R/constants.R')) 'R/constants.R' else '~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')
library(ComplexUpset)
supp_only <- identical(Sys.getenv('AOU_SUPP_ONLY'), '1')

axa_themes <- theme(
  axis.title = element_text(face = 'plain', size = 15),
  axis.text =  element_text(size = 14),
  legend.text = element_text(size = 13),
)

format_entries <- function(x) {
  x <- as.numeric(x)
  x[is.na(x)] <- 0
  as.integer(x > 0)
}

categories <- c('Lab measurements', 'Physical measurements', 'Phecode', 'PhecodeX', 'Prescriptions', 'Self-reported')
names(categories) <- c('lab_measurement', 'physical_measurement', 'mcc2_phecode', 'mcc2_phecodex', 'r_drug', 'self-reported')

annotate_snp_field <- function(data) {
  data %>%
    separate(locus, into = c("chr", "pos"), sep = ":", remove = FALSE) %>%
    mutate(
      alleles = str_remove_all(alleles, '\\[|\\]|"'),
      ref = str_split_fixed(alleles, ",", 2)[, 1],
      alt = str_split_fixed(alleles, ",", 2)[, 2],
      SNP = paste(chr, pos, ref, alt, sep = ":")
    ) %>%
    select(-ref, -alt)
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

cap_neglog10_p <- function(p, cap = 300) {
  p <- suppressWarnings(as.numeric(p))
  p <- if_else(is.na(p), NA_real_, pmax(p, 10^(-cap)))
  pmin(-log10(p), cap)
}

min_positive_or_na <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x) & x > 0]
  if(length(x) == 0) return(NA_real_)
  min(x)
}

add_variant_id <- function(data) {
  if('variant_id' %in% colnames(data)) {
    data
  } else if('SNP' %in% colnames(data)) {
    data %>% mutate(variant_id = SNP)
  } else if(all(c('locus', 'alleles') %in% colnames(data))) {
    data %>%
      separate(locus, into = c('variant_chr', 'variant_pos'), sep = ':', remove = FALSE) %>%
      mutate(
        variant_alleles = str_remove_all(alleles, '\\[|\\]|"'),
        variant_ref = str_split_fixed(variant_alleles, ",", 2)[, 1],
        variant_alt = str_split_fixed(variant_alleles, ",", 2)[, 2],
        variant_id = paste(variant_chr, variant_pos, variant_ref, variant_alt, sep = ':')
      ) %>%
      select(-variant_chr, -variant_pos, -variant_alleles, -variant_ref, -variant_alt)
  } else {
    data %>% mutate(variant_id = NA_character_)
  }
}

recover_panukb_genome_pvalue <- function(pvalue, test_type) {
  pvalue <- suppressWarnings(as.numeric(pvalue))
  # Temporary compatibility fix for genome rows already present in exports created when Pan-UKB
  # -log10(P) values were converted with exp(x). If exported_p = exp(-log10(P)), then
  # P = 10^(-log(exported_p)). This cannot recover UKB-only rows that were never exported.
  if_else(test_type == 'genome_variant' & !is.na(pvalue) & pvalue > 1,
          exp(-log(10) * log(pvalue)),
          pvalue)
}

REFRESH_GWAS_SUPP_CACHE <- isTRUE(get0('REFRESH_GWAS_SUPP_CACHE', ifnotfound = FALSE, inherits = TRUE)) ||
  tolower(Sys.getenv('REFRESH_GWAS_SUPP_CACHE', unset = 'false')) %in% c('true', 't', '1', 'yes', 'y')
GWAS_SUPP_CACHE_DIR <- '~/Dropbox (Partners HealthCare)/aou_v8/data/cache/supp_figure_x_GWAS_analysis/'

cache_path <- function(cache_name) {
  file.path(path.expand(GWAS_SUPP_CACHE_DIR), paste0(cache_name, '.rds'))
}

read_or_create_cache <- function(cache_name, expr, refresh = REFRESH_GWAS_SUPP_CACHE) {
  path <- cache_path(cache_name)
  if(!refresh && file.exists(path)) {
    message('Reading cached ', cache_name, ': ', path)
    return(readRDS(path))
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  message('Creating cached ', cache_name, ': ', path)
  value <- force(expr)
  if (!supp_only) saveRDS(value, path)
  value
}

read_gcs_cached <- function(gcs_uri, cache_name, refresh = REFRESH_GWAS_SUPP_CACHE) {
  read_or_create_cache(cache_name, read_gcs_fast(gcs_uri), refresh = refresh)
}

# Shared GWAS signal definition: LD-independent lead SNPs from PLINK clumping (gwas_clumping.py ->
# gwas_clumping.R; see manuscript_and_supp_data_numbers.R:3-12 for provenance/regeneration
# commands), with a 500kb bin_start added up front. Clumping runs PER (ancestry, phenotype), so
# the "same" true locus can land at a slightly different lead-SNP position in different runs;
# binning by position merges those before either panel asks "is this locus present in X."
GWAS_LOCUS_WINDOW_BP <- 500000  # matches --clump-kb 500 used to build all_clumped_annotated.tsv
GWAS_PVALUE_THRESHOLD <- 5e-8

gwas_ld_pruned <- read_tsv('~/Dropbox (Partners HealthCare)/aou_v8/data/all_clumped_annotated.tsv') %>%
  filter(!startsWith(Phenotype, 'random') & !(Phenotype %in% c('PP_928.1', 'PP_932.11'))) %>%
  mutate(bin_start = (BP %/% GWAS_LOCUS_WINDOW_BP) * GWAS_LOCUS_WINDOW_BP)

##########################################################################
# Panel A: GWAS (ACAF/common-variant) sharing across AoU groups.          #
##########################################################################
# Panel A association definition: one association is a phenotype x 500kb locus bin. The input is
# all_clumped_annotated.tsv, i.e. PLINK-clumped lead variants with P < 5e-8 from the AoU GWAS
# summary pipeline. We deliberately do NOT use all raw significant variants, because many
# correlated variants at one true locus would otherwise inflate the overlap counts. Clumping was
# run separately within each ancestry/phenotype result, so the lead SNP position can differ
# across ancestries for the same locus; after clumping, this code bins by
# (Phenotype, chromosome, 500kb bin_start) before asking whether the association is present in
# each AoU similarity group. META is not included as an upset set because the reviewer's question
# is about sharing across the similarity groups themselves; MID/SAS are kept visible even if
# they contribute few qualifying loci.
aou_info_wide <- read_tsv('~/Dropbox (Partners HealthCare)/aou_v8/data/phenotype/aou_v8_phenotype_info_qced_with_meta.tsv') %>%
  filter(pheno_sex == 'both') %>%
  mutate(presence = 1, ancestry = tolower(ancestry)) %>%
  select(-n_cases, -n_controls) %>%
  pivot_wider(names_from = ancestry, values_from = presence, values_fill = 0) %>%
  mutate(all_6 = (afr+amr+eas+eur+mid+sas == 6),
         big_3_only = (afr+amr+eur == 3) & (afr+amr+eas+eur+mid+sas == 3),
         big_3_at_least = (afr+amr+eur == 3)) %>%
  select(phenoname, all_6, big_3_only, big_3_at_least)

# ancestry values in all_clumped_annotated.tsv are 'AFR'/'AMR'/.../'META' (uppercase, from
# gwas_clumping.R:8's directory-name parsing). Relabel to the same 'AFR-like'/.../'META' set
# figure2_supp_figure32_33.R's upset uses (constants.R:12: pops), for visual consistency with
# the gene-level panel rather than leaving the raw ancestry codes as column names.
ancestry_code_to_label <- c(AFR = 'AFR-like', AMR = 'AMR-like', EAS = 'EAS-like',
                            EUR = 'EUR-like', MID = 'MID-like', SAS = 'SAS-like', META = 'META')
variant_locus_presence <- gwas_ld_pruned %>%
  select(Phenotype, ancestry, chromosome, bin_start) %>%
  distinct() %>%
  mutate(ancestry = ancestry_code_to_label[ancestry], presence = 1) %>%
  pivot_wider(id_cols = c(Phenotype, chromosome, bin_start), names_from = ancestry, values_from = presence, values_fill = 0)

aou_similarity_groups <- c('AFR-like', 'AMR-like', 'EAS-like', 'EUR-like', 'MID-like', 'SAS-like')
for(pop in aou_similarity_groups) {
  if(!pop %in% colnames(variant_locus_presence)) variant_locus_presence[[pop]] <- 0
}

make_sharing_pattern <- function(group_matrix) {
  apply(group_matrix, 1, function(x) {
    present_groups <- aou_similarity_groups[as.logical(x)]
    if(length(present_groups) == 0) 'None' else paste(present_groups, collapse = ' + ')
  })
}

variant_data_wide <- variant_locus_presence %>%
  merge(., pheno_info_full %>% select(phenoname, category) %>% distinct(), by.x = 'Phenotype', by.y = 'phenoname', all.x = TRUE) %>%
  mutate(category = if_else(category %in% c('pfhh_survey', 'mhwb_survey'), 'self-reported', category)) %>%
  mutate(category = factor(category, levels = c('lab_measurement', 'physical_measurement', 'mcc2_phecodex', 'r_drug', 'self-reported'),
                           labels = c("Lab\nmeasurements", "Physical\nmeasurements", "PhecodeX", "Prescriptions", 'Self-reported'))) %>%
  merge(., aou_info_wide, by.x = 'Phenotype', by.y = 'phenoname')

variant_data_wide_for_sharing <- variant_data_wide %>%
  dplyr::filter(big_3_at_least)
sharing_group_matrix <- as.matrix(variant_data_wide_for_sharing[, aou_similarity_groups])
gwas_sharing_counts <- variant_data_wide_for_sharing %>%
  dplyr::mutate(
    n_aou_groups = rowSums(sharing_group_matrix),
    sharing_pattern = make_sharing_pattern(sharing_group_matrix)
  ) %>%
  dplyr::count(sharing_pattern, n_aou_groups, category, name = 'n_locus_phenotype_associations') %>%
  dplyr::arrange(desc(n_locus_phenotype_associations), sharing_pattern, category)

category_colors <- c('#334195', '#d56f3e', '#7e57c2', '#4f345a','#880d1e', '#43aa8b')
category_labels <- c('Lab\nmeasurements', 'Physical\nmeasurements', 'Phecode', 'PhecodeX', 'Prescriptions', 'Self-reported')
names(category_colors) <- category_labels
high_col <- '#008080'
low_col <- 'black'

p_acaf_upset <- upset(
  variant_data_wide %>% dplyr::filter(big_3_at_least),
  intersect = aou_similarity_groups,
  name = '',
  queries = list(
    upset_query(set = 'AFR-like', fill = pop_colors["afr"]),
    upset_query(set = 'AMR-like', fill = pop_colors["amr"]),
    upset_query(set = 'EAS-like', fill = pop_colors["eas"]),
    upset_query(set = 'EUR-like', fill = pop_colors["eur"]),
    upset_query(set = 'MID-like', fill = pop_colors["mid"]),
    upset_query(set = 'SAS-like', fill = pop_colors["sas"])
  ),
  base_annotations = list(
    ' ' = (
      intersection_size(
        text = list(vjust = -0.05, size = 3.6),
        mapping = aes(fill = category),
        bar_number_threshold = 1,
        width = 0.5
      )
      + scale_y_continuous(expand = expansion(mult = c(0, 0.18)))
      + scale_fill_manual(name = NULL, values = category_colors, breaks = names(category_colors), labels = gsub('\n', ' ', category_labels))
      + labs(x = NULL, y = NULL)
      + theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 0.1),
        axis.line.y = element_blank(),
        axis.text.y = element_blank(),
        legend.text = element_text(size = 16, color = 'black'),
        legend.position = 'inside',
        legend.position.inside = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.key.size = unit(6, 'mm'),
        legend.direction = 'vertical'
      )
      + guides(fill = guide_legend(ncol = 2, byrow = TRUE))
    )
  ),
  stripes = upset_stripes(geom = geom_segment(size = 5), colors = c('grey95', 'white')),
  matrix = intersection_matrix(geom = geom_point(shape = 'circle filled', size = 3.5, stroke = 0.45)) + labs(x = NULL, y = NULL),
  set_sizes = FALSE,
  themes = upset_modify_themes(list(
    'intersections_matrix' = theme(text = element_text(size = 15, color = 'black')),
    'overall_sizes' = theme(axis.text.x = element_text(size = 15, vjust = 1))
  ))
) + labs(x = NULL, y = NULL) + axa_themes
p_acaf_upset
if (!supp_only) output_figure(p_acaf_upset, 'supplement', 'supp_figure_31_gwas_acaf_upset_new', 4, 10)

# AF-across-cohorts comparison: all_clumped_annotated.tsv (the LD-pruned table used in Panel 2
# below) can't be reused for this -- gwas_clumping.py:334 builds it purely from AoU's own
# gs://aou_results/414k/ht_results/{ANC}/phenotype_{pheno}/genome_variant_results.ht (UKB is
# never involved), and even AoU's own AF_Allele2 is dropped before the PLINK .assoc export
# (gwas_clumping.py:101-104 keeps only SNP+P). Uses significant_in_any_genome_QC.txt.bgz from
# export_variant_meta_comparison.py instead, which carries aou_AF_Allele2/ukb_AF_Allele2 per
# variant (that script's own META_Pvalue log-scale bug is fixed and confirmed rerun clean).
af_comparison <- read_gcs_cached('gs://aou_wlu/v8_analysis/aou_ukb_meta/significant_in_any_genome_QC.txt.bgz',
                                 'significant_in_any_genome_QC')
p_af_comparison <- af_comparison %>%
  filter(aou_AF_Allele2 > 0, ukb_AF_Allele2 > 0) %>%
  mutate(meta_sig_calc = !is.na(META_Pvalue) & META_Pvalue <= GWAS_PVALUE_THRESHOLD,
         meta_significance = factor(if_else(meta_sig_calc,
                                            'META significant', 'META not significant'),
                                    levels = c('META significant', 'META not significant'))) %>%
  ggplot + aes(x = aou_AF_Allele2, y = ukb_AF_Allele2) +
  geom_hex(bins = 55) +
  geom_abline(slope = 1, intercept = 0, lty = 2, color = 'grey30', linewidth = 0.3) +
  facet_grid(~meta_significance) +
  scale_x_log10() + scale_y_log10() +
  scale_fill_gradient(low = '#E9F2F2', high = '#006D77', name = 'Count') +
  labs(x = 'AoU allele frequency', y = 'UKB allele frequency') +
  themes +
  theme(legend.position = 'right')
p_af_comparison
if (!supp_only) output_figure(p_af_comparison, 'supplement', 'supp_figure_31_gwas_af_comparison_new', 5, 6)

##########################################################################
# Panel D: AF_pop / AF_meta across AoU similarity groups.                 #
##########################################################################
# Uses existing AoU ACAF signal-summary exports. This is limited to ancestry-specific
# variant-phenotype signals that can be matched to a META signal for the same (phenotype, SNP);
# a fully general AF_pop/AF_meta panel for every variant in every AoU group would require a new
# Hail export of per-ancestry AFs for the full selected signal set.
meta_acaf_af <- read_gcs_cached('gs://aou_wlu/v8_analysis/paper_preparation/summary/aou_v8_META_ACAF_signals_qced.txt.bgz',
                                'aou_v8_META_ACAF_signals_qced') %>%
  annotate_snp_field() %>%
  select(SNP, phenoname, AF_meta = AF_Allele2)

ancestry_acaf_af <- bind_rows(
  read_gcs_cached('gs://aou_wlu/v8_analysis/paper_preparation/summary/aou_v8_AFR_ACAF_signals_qced.txt.bgz', 'aou_v8_AFR_ACAF_signals_qced') %>% mutate(ancestry = 'AFR'),
  read_gcs_cached('gs://aou_wlu/v8_analysis/paper_preparation/summary/aou_v8_AMR_ACAF_signals_qced.txt.bgz', 'aou_v8_AMR_ACAF_signals_qced') %>% mutate(ancestry = 'AMR'),
  read_gcs_cached('gs://aou_wlu/v8_analysis/paper_preparation/summary/aou_v8_EAS_ACAF_signals_qced.txt.bgz', 'aou_v8_EAS_ACAF_signals_qced') %>% mutate(ancestry = 'EAS'),
  read_gcs_cached('gs://aou_wlu/v8_analysis/paper_preparation/summary/aou_v8_EUR_ACAF_signals_qced.txt.bgz', 'aou_v8_EUR_ACAF_signals_qced') %>% mutate(ancestry = 'EUR'),
  read_gcs_cached('gs://aou_wlu/v8_analysis/paper_preparation/summary/aou_v8_MID_ACAF_signals_qced.txt.bgz', 'aou_v8_MID_ACAF_signals_qced') %>% mutate(ancestry = 'MID'),
  read_gcs_cached('gs://aou_wlu/v8_analysis/paper_preparation/summary/aou_v8_SAS_ACAF_signals_qced.txt.bgz', 'aou_v8_SAS_ACAF_signals_qced') %>% mutate(ancestry = 'SAS')
) %>%
  annotate_snp_field() %>%
  select(SNP, phenoname, description, ancestry, AF_pop = AF_Allele2, Pvalue)

af_pop_meta <- read_or_create_cache('af_pop_meta_signal_overlap_v2', {
  ancestry_acaf_af %>%
    merge(., meta_acaf_af, by = c('SNP', 'phenoname')) %>%
    filter(!is.na(AF_pop), !is.na(AF_meta), AF_pop > 0, AF_meta > 0) %>%
    mutate(
      ancestry_label = factor(ancestry_code_to_label[ancestry], levels = pops[c('afr', 'amr', 'eas', 'eur', 'mid', 'sas')]),
      log10_af_ratio = log10(AF_pop / AF_meta),
      abs_log10_af_ratio = abs(log10_af_ratio),
      variant_label = paste0(SNP, '\n', phenoname)
    )
})

pop_label_colors <- setNames(pop_colors[c('afr', 'amr', 'eas', 'eur', 'mid', 'sas')],
                             pops[c('afr', 'amr', 'eas', 'eur', 'mid', 'sas')])

p_af_pop_meta_distribution <- af_pop_meta %>%
  ggplot() +
  aes(x = ancestry_label, y = log10_af_ratio, color = ancestry_label, fill = ancestry_label) +
  geom_hline(yintercept = 0, linetype = 2, color = 'grey45', linewidth = 0.3) +
  geom_boxplot(width = 0.52, alpha = 0.45, linewidth = 0.35,
               outlier.alpha = 0.35, outlier.size = 0.65,
               show.legend = FALSE) +
  scale_color_manual(name = NULL, values = pop_label_colors) +
  scale_fill_manual(name = NULL, values = pop_label_colors) +
  labs(x = NULL, y = expression(log[10](AF[pop] / AF[META]))) +
  themes +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = 'none')
p_af_pop_meta_distribution
if (!supp_only) output_figure(p_af_pop_meta_distribution, 'supplement', 'supp_figure_31_gwas_af_pop_meta_distribution_new', 4, 7)

af_pop_meta_summary <- af_pop_meta %>%
  group_by(ancestry_label) %>%
  dplyr::summarize(
    n_signal_pairs = n(),
    median_log10_af_ratio = median(log10_af_ratio, na.rm = TRUE),
    q1_log10_af_ratio = quantile(log10_af_ratio, 0.25, na.rm = TRUE),
    q3_log10_af_ratio = quantile(log10_af_ratio, 0.75, na.rm = TRUE),
    min_log10_af_ratio = min(log10_af_ratio, na.rm = TRUE),
    max_log10_af_ratio = max(log10_af_ratio, na.rm = TRUE),
    .groups = 'drop'
  )


##################################################################################
# Panel B: GWAS (variant-level) cross-domain pleiotropy upset plot              #
# (moved here verbatim from aou_gwas/v8/figures/figure3.R -- previously its own #
# "GWAS (variant-level) pleiotropy upset plot" section, added then relocated on #
# request since it's GWAS-specific analysis, not part of the main gene-level    #
# Figure 3).                                                                    #
##################################################################################
# Pleiotropy-panel association definition: one association is again a phenotype x 500kb locus
# bin, but restricted to META GWAS results. Starting from the same PLINK-clumped AoU lead-variant
# table, the code keeps META rows, joins phenotype categories, then collapses across phenotypes
# within each locus bin to ask whether the locus has significant associations in more than one
# phenotype domain. This mirrors the gene-level pleiotropy logic, but uses locus bins instead of
# gene/annotation units because variant-level GWAS has no annotation-class unit.
#
# This block depends on meta_detail_filtered and pheno_info_full from figure3.R, since gene-level
# pleiotropy defines which phenotypes are "pleiotropic" in the first place. Run figure3.R's setup
# (through meta_detail_filtered's definition, figure3.R:43-46) before this block, or source it.
# GWAS_LOCUS_WINDOW_BP and gwas_ld_pruned (with bin_start already computed) come from the shared
# definition above Panel 1 -- reused here, not redefined.
gwas_ld_pruned_meta <- gwas_ld_pruned %>%
  filter(ancestry == 'META') %>%
  merge(., pheno_info_full %>% select(phenoname, category) %>% distinct(), by.x = 'Phenotype', by.y = 'phenoname', all.x = TRUE) %>%
  mutate(category = if_else(category %in% c('pfhh_survey', 'mhwb_survey'), 'self-reported', category)) %>%
  filter(category %in% names(categories)) %>%
  mutate(category = factor(category, levels = names(categories), labels = categories))

variant_upset <- gwas_ld_pruned_meta %>%
  group_by(chromosome, bin_start, category) %>%
  dplyr::summarize(n_sig_per_domain = n(), .groups = 'drop') %>%
  mutate(presence = if_else(n_sig_per_domain > 0, 1, 0)) %>%
  pivot_wider(id_cols = c(chromosome, bin_start), names_from = 'category', values_from = 'presence')
# pivot_wider only creates columns for categories that actually appear in the (much sparser,
# locus-level) data -- unlike the gene-level table, a domain can plausibly have zero pleiotropic
# loci here. Add any missing category column as all-0 before the hardcoded n_domains sum below,
# instead of erroring on a column that pivot_wider silently never created.
for(cat in categories[c(1:2,4:6)]){
  if(!cat %in% colnames(variant_upset)) variant_upset[[cat]] <- 0
}
variant_upset <- variant_upset %>%
  dplyr::mutate(dplyr::across(3:dplyr::last_col(), format_entries)) %>%
  dplyr::mutate(n_domains = `Lab measurements` +
                  `Physical measurements` + PhecodeX + Prescriptions +
                  `Self-reported`) %>%
  dplyr::filter(n_domains > 1) %>%
  dplyr::select(-n_domains)

variant_upset_detail <- variant_upset %>%
  dplyr::select(chromosome, bin_start) %>%
  merge(., gwas_ld_pruned_meta, by = c('chromosome', 'bin_start'), all.x = TRUE)
if (!supp_only) write_tsv(variant_upset_detail, '~/Dropbox (Partners HealthCare)/aou_v8/tables/supplementary_data5_gwas.tsv')
gwas_cross_domain_pleiotropy_n_loci <- length(unique(paste0(variant_upset_detail$chromosome, ':', variant_upset_detail$bin_start)))

gwas_cross_domain_pleiotropy_summary <- variant_upset_detail %>%
  group_by(chromosome, bin_start) %>%
  dplyr::summarize(
    n_phenotypes = n_distinct(Phenotype),
    n_domains = n_distinct(category),
    domains = paste(sort(unique(as.character(category))), collapse = '; '),
    .groups = 'drop'
  )

gwas_cross_domain_pleiotropy_n_phenotypes_summary <- gwas_cross_domain_pleiotropy_summary %>%
  dplyr::summarize(
    median_n_phenotypes = median(n_phenotypes, na.rm = TRUE),
    q1_n_phenotypes = quantile(n_phenotypes, 0.25, na.rm = TRUE),
    q3_n_phenotypes = quantile(n_phenotypes, 0.75, na.rm = TRUE),
    max_n_phenotypes = max(n_phenotypes, na.rm = TRUE),
    .groups = 'drop'
  )

# No annotation-class equivalent for variant-level tests (unlike gene pLoF/missense/synonymous),
# so intersection_size has no fill mapping/legend here -- otherwise identical to figure3.R's
# gene-level p_pleiotropy.
p_pleiotropy_gwas <- upset(
  variant_upset,
  intersect = categories[c(1:2,4:6)],
  name = '',
  base_annotations=list(
    ' '=(
      intersection_size(
        text=list(vjust=-0.12, size = 4.2),
        bar_number_threshold=1,
        width=0.62
      )
      + scale_y_continuous(expand=expansion(mult=c(0, 0.18)))
      + labs(x=NULL, y=NULL)
      + theme(
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        axis.line.x=element_line(colour='grey55', linewidth = 0.25),
        axis.line.y=element_blank(),
        axis.text.y=element_blank()
      )
    )
  ),
  stripes=upset_stripes(
    geom=geom_segment(linewidth=6),
    colors=c('#F3F4F6', 'white')
  ),
  matrix=intersection_matrix(
    geom=geom_point(shape='circle filled', size=2.0, stroke=0.55)
  ) + labs(x=NULL, y=NULL),
  set_sizes = FALSE,
  themes=upset_modify_themes(
    list(
      'intersections_matrix'=theme(
        text=element_text(size=14, color='#3F3F46'),
        panel.grid=element_blank()
      ),
      'overall_sizes'=theme(axis.text.x=element_text(size=14, vjust = 1))
    )
  )
) + labs(x='Phenotypic domain combinations', y = NULL) + axa_themes

if (!supp_only) output_figure(p_pleiotropy_gwas, 'main', 'figure3_pleiotropy_gwas', height =4, width =7.5)


##########################################################################
##########################################################################
# Panels C/E/F: cross-biobank AF and discovery comparisons.               #
##########################################################################
# The existing export_variant_meta_comparison.py outputs every variant-phenotype row
# significant in AoU, UKB, or AoU+UKB META. It is not PLINK-clumped. To avoid counting dense LD
# neighborhoods as many independent findings, the counts below collapse those rows into the same
# phenotype x chromosome x 500kb-bin unit used by Panels A/C. Strict PLINK clumping of UKB-only
# and cross-biobank-only signals would require a new data-generation step.
genome_any <- af_comparison %>% mutate(test_type = 'genome_variant', test_label = 'Genome variants')
exome_any <- read_gcs_cached('gs://aou_wlu/v8_analysis/aou_ukb_meta/significant_in_any_exome_QC.txt.bgz',
                             'significant_in_any_exome_QC') %>%
  mutate(test_type = 'exome_variant', test_label = 'Exome variants')

gwas_meta_comparison_any <- read_or_create_cache('gwas_meta_comparison_any_annotated_v2', {
  bind_rows(genome_any, exome_any) %>%
    add_variant_id() %>%
    annotate_variant_position() %>%
    filter(!startsWith(phenoname, 'random'), !(phenoname %in% c('PP_928.1', 'PP_932.11')))
}) %>%
  add_variant_id() %>%
  mutate(
    ukb_Pvalue_export = ukb_Pvalue,
    ukb_Pvalue = recover_panukb_genome_pvalue(ukb_Pvalue_export, test_type),
    ukb_Pvalue_recovered_from_export = test_type == 'genome_variant' & !is.na(ukb_Pvalue_export) & ukb_Pvalue_export > 1,
    sig_aou_export = sig_aou,
    sig_ukb_export = sig_ukb,
    sig_meta_export = sig_meta,
    aou_sig_calc = !is.na(aou_Pvalue) & aou_Pvalue <= GWAS_PVALUE_THRESHOLD,
    ukb_sig_calc = !is.na(ukb_Pvalue) & ukb_Pvalue <= GWAS_PVALUE_THRESHOLD,
    meta_sig_calc = !is.na(META_Pvalue) & META_Pvalue <= GWAS_PVALUE_THRESHOLD,
    sig_in_meta_only_calc = meta_sig_calc & !aou_sig_calc & !ukb_sig_calc,
    sig_in_any_calc = aou_sig_calc | ukb_sig_calc | meta_sig_calc
  ) %>%
  filter(sig_in_any_calc)

gwas_meta_comparison_flag_export_diagnostic <- gwas_meta_comparison_any %>%
  group_by(test_label) %>%
  dplyr::summarize(
    n_rows = n(),
    n_sig_aou_export = sum(sig_aou_export, na.rm = TRUE),
    n_sig_ukb_export = sum(sig_ukb_export, na.rm = TRUE),
    n_sig_meta_export = sum(sig_meta_export, na.rm = TRUE),
    n_ukb_p_recovered_from_export = sum(ukb_Pvalue_recovered_from_export, na.rm = TRUE),
    n_sig_aou_recomputed = sum(aou_sig_calc, na.rm = TRUE),
    n_sig_ukb_recomputed = sum(ukb_sig_calc, na.rm = TRUE),
    n_sig_meta_recomputed = sum(meta_sig_calc, na.rm = TRUE),
    .groups = 'drop'
  )

pvalue_zero_diagnostic <- gwas_meta_comparison_any %>%
  group_by(test_label) %>%
  dplyr::summarize(
    n_rows = n(),
    n_ukb_p_recovered_from_export = sum(ukb_Pvalue_recovered_from_export, na.rm = TRUE),
    min_ukb_p_export = min(ukb_Pvalue_export, na.rm = TRUE),
    min_positive_ukb_p_export = min_positive_or_na(ukb_Pvalue_export),
    n_ukb_p_zero = sum(ukb_Pvalue == 0, na.rm = TRUE),
    pct_ukb_p_zero = 100 * n_ukb_p_zero / n_rows,
    n_ukb_p_lt_threshold = sum(!is.na(ukb_Pvalue) & ukb_Pvalue <= GWAS_PVALUE_THRESHOLD),
    min_ukb_p = min(ukb_Pvalue, na.rm = TRUE),
    n_meta_p_zero = sum(META_Pvalue == 0, na.rm = TRUE),
    pct_meta_p_zero = 100 * n_meta_p_zero / n_rows,
    n_meta_p_lt_threshold = sum(!is.na(META_Pvalue) & META_Pvalue <= GWAS_PVALUE_THRESHOLD),
    min_meta_p = min(META_Pvalue, na.rm = TRUE),
    min_positive_ukb_p = min_positive_or_na(ukb_Pvalue),
    min_positive_meta_p = min_positive_or_na(META_Pvalue),
    .groups = 'drop'
  )

gwas_meta_comparison_flag_diagnostic <- gwas_meta_comparison_any %>%
  group_by(test_label) %>%
  dplyr::summarize(
    n_rows = n(),
    n_sig_aou = sum(aou_sig_calc, na.rm = TRUE),
    n_sig_ukb = sum(ukb_sig_calc, na.rm = TRUE),
    n_sig_meta = sum(meta_sig_calc, na.rm = TRUE),
    n_aou_only_variant_rows = sum(aou_sig_calc & !ukb_sig_calc & !meta_sig_calc, na.rm = TRUE),
    n_ukb_only_variant_rows = sum(!aou_sig_calc & ukb_sig_calc & !meta_sig_calc, na.rm = TRUE),
    n_cross_biobank_only_variant_rows = sum(!aou_sig_calc & !ukb_sig_calc & meta_sig_calc, na.rm = TRUE),
    .groups = 'drop'
  )

gwas_meta_comparison_loci <- read_or_create_cache('gwas_meta_comparison_loci_500kb_v7', {
  gwas_meta_comparison_any %>%
    group_by(test_type, test_label, phenoname, chromosome, bin_start) %>%
    dplyr::summarize(
      sig_aou = any(aou_sig_calc, na.rm = TRUE),
      sig_ukb = any(ukb_sig_calc, na.rm = TRUE),
      sig_meta = any(meta_sig_calc, na.rm = TRUE),
      n_variant_rows = n(),
      n_ukb_p_zero_rows = sum(ukb_Pvalue == 0, na.rm = TRUE),
      n_meta_p_zero_rows = sum(META_Pvalue == 0, na.rm = TRUE),
      min_aou_Pvalue = min(aou_Pvalue, na.rm = TRUE),
      min_ukb_Pvalue = min(ukb_Pvalue, na.rm = TRUE),
      min_META_Pvalue = min(META_Pvalue, na.rm = TRUE),
      representative_variant = variant_id[order(META_Pvalue, na.last = TRUE)][1],
      aou_AF_Allele2 = aou_AF_Allele2[order(META_Pvalue, na.last = TRUE)][1],
      ukb_AF_Allele2 = ukb_AF_Allele2[order(META_Pvalue, na.last = TRUE)][1],
      META_AF_Allele2 = META_AF_Allele2[order(META_Pvalue, na.last = TRUE)][1],
      .groups = 'drop'
    ) %>%
    mutate(
      signal_class = case_when(
        sig_aou & !sig_ukb & !sig_meta ~ 'AoU alone',
        !sig_aou & sig_ukb & !sig_meta ~ 'UKB alone',
        !sig_aou & !sig_ukb & sig_meta ~ 'Cross-biobank only',
        TRUE ~ 'Overlapping'
      ),
      signal_class = factor(signal_class, levels = c('AoU alone', 'UKB alone', 'Cross-biobank only', 'Overlapping'))
    )
})

if(!'representative_variant' %in% colnames(gwas_meta_comparison_loci)) {
  gwas_meta_comparison_loci <- gwas_meta_comparison_loci %>%
    left_join(
      gwas_meta_comparison_any %>%
        group_by(test_type, test_label, phenoname, chromosome, bin_start) %>%
        dplyr::summarize(
          representative_variant = variant_id[order(META_Pvalue, na.last = TRUE)][1],
          .groups = 'drop'
        ),
      by = c('test_type', 'test_label', 'phenoname', 'chromosome', 'bin_start')
    )
}

gwas_meta_comparison_counts <- gwas_meta_comparison_loci %>%
  dplyr::filter(signal_class %in% c('AoU alone', 'UKB alone', 'Cross-biobank only')) %>%
  dplyr::count(test_label, signal_class, name = 'n_locus_phenotype_associations')
gwas_meta_comparison_count_grid <- tidyr::expand_grid(
  test_label = unique(gwas_meta_comparison_loci$test_label),
  signal_class = factor(c('AoU alone', 'UKB alone', 'Cross-biobank only'),
                        levels = c('AoU alone', 'UKB alone', 'Cross-biobank only', 'Overlapping'))
)
gwas_meta_comparison_counts <- gwas_meta_comparison_count_grid %>%
  dplyr::left_join(gwas_meta_comparison_counts, by = c('test_label', 'signal_class')) %>%
  dplyr::mutate(n_locus_phenotype_associations = tidyr::replace_na(n_locus_phenotype_associations, 0L))

p_gwas_meta_comparison_counts <- gwas_meta_comparison_counts %>%
  ggplot() +
  aes(x = signal_class, y = n_locus_phenotype_associations, fill = signal_class) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = comma(n_locus_phenotype_associations)), vjust = -0.2, size = 4) +
  facet_grid(~test_label) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = c('AoU alone' = '#1E275C', 'UKB alone' = '#007FA3', 'Cross-biobank only' = color_oth)) +
  labs(x = NULL, y = 'Number of locus-phenotype associations') +
  themes +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = 'none')
p_gwas_meta_comparison_counts
if (!supp_only) output_figure(p_gwas_meta_comparison_counts, 'supplement', 'supp_figure_31_gwas_cross_biobank_counts_new', 3.5, 7)

pvalue_plot_cap <- 50
ukb_pvalue_zero_label <- paste0('UKB P = 0, capped at ', pvalue_plot_cap)

gwas_pvalue_scatter_data <- gwas_meta_comparison_loci %>%
  filter(sig_ukb | sig_meta) %>%
  mutate(
    ukb_pvalue_underflow = min_ukb_Pvalue == 0,
    meta_pvalue_underflow = min_META_Pvalue == 0,
    ukb_neglog10p = cap_neglog10_p(min_ukb_Pvalue, cap = pvalue_plot_cap),
    meta_neglog10p = cap_neglog10_p(min_META_Pvalue, cap = pvalue_plot_cap),
    af_ratio_log10 = log10(aou_AF_Allele2 / ukb_AF_Allele2),
    ukb_pvalue_status = factor(
      if_else(ukb_pvalue_underflow,
              ukb_pvalue_zero_label,
              'UKB P > 0'),
      levels = c('UKB P > 0', ukb_pvalue_zero_label)
    )
  ) %>%
  filter(!is.na(ukb_neglog10p), !is.na(meta_neglog10p), !is.na(af_ratio_log10), is.finite(af_ratio_log10))

gwas_pvalue_scatter_annotation <- gwas_pvalue_scatter_data %>%
  group_by(test_label) %>%
  dplyr::summarize(
    n_loci_plotted = n(),
    n_ukb_alone = sum(signal_class == 'UKB alone', na.rm = TRUE),
    n_cross_biobank_only = sum(signal_class == 'Cross-biobank only', na.rm = TRUE),
    n_overlapping = sum(signal_class == 'Overlapping', na.rm = TRUE),
    n_ukb_p_zero = sum(ukb_pvalue_underflow, na.rm = TRUE),
    n_meta_p_zero = sum(meta_pvalue_underflow, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  mutate(
    label = paste0('Loci: ', comma(n_loci_plotted),
                   '\nUKB only: ', comma(n_ukb_alone),
                   '; meta only: ', comma(n_cross_biobank_only),
                   '\nOverlap: ', comma(n_overlapping),
                   '\nUKB P=0 loci: ', comma(n_ukb_p_zero)),
    x = -log10(5e-8) + 1.5,
    y = pvalue_plot_cap - 3
  )

panel_f_pvalue_continuity_diagnostic <- gwas_pvalue_scatter_data %>%
  group_by(test_label) %>%
  dplyr::summarize(
    n_loci_plotted = n(),
    n_ukb_p_zero_loci = sum(min_ukb_Pvalue == 0, na.rm = TRUE),
    n_ukb_p_le_1e_20_loci = sum(min_ukb_Pvalue <= 1e-20, na.rm = TRUE),
    max_finite_positive_ukb_neglog10p = max(
      ukb_neglog10p[min_ukb_Pvalue > 0 & ukb_neglog10p < pvalue_plot_cap],
      na.rm = TRUE
    ),
    q95_ukb_neglog10p = quantile(ukb_neglog10p, 0.95, na.rm = TRUE),
    q99_ukb_neglog10p = quantile(ukb_neglog10p, 0.99, na.rm = TRUE),
    .groups = 'drop'
  )

if(any(
  panel_f_pvalue_continuity_diagnostic$test_label == 'Genome variants' &
    panel_f_pvalue_continuity_diagnostic$n_ukb_p_zero_loci > 0 &
    panel_f_pvalue_continuity_diagnostic$max_finite_positive_ukb_neglog10p < 20
)) {
  warning(
    paste(
      'Panel F genome UKB P values fail the continuity diagnostic:',
      'finite positive -log10(P) values stop below 20 while many loci have exact P=0.',
      'The clear vertical separation is present in the input cache/export, not introduced by ggplot.',
      'Regenerate the genome UKB/meta export from the raw Pan-UKB MT before interpreting panel F.'
    )
  )
}

p_gwas_ukb_meta_pvalue_scatter <- gwas_pvalue_scatter_data %>%
  ggplot() +
  aes(x = ukb_neglog10p, y = meta_neglog10p, color = af_ratio_log10, shape = ukb_pvalue_status) +
  geom_point(data = gwas_pvalue_scatter_data %>% filter(!ukb_pvalue_underflow),
             alpha = 0.45, size = 0.75) +
  geom_point(data = gwas_pvalue_scatter_data %>% filter(ukb_pvalue_underflow),
             alpha = 0.25, size = 0.55) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, linewidth = 0.3) +
  geom_vline(xintercept = -log10(5e-8), linetype = 2, linewidth = 0.25) +
  geom_hline(yintercept = -log10(5e-8), linetype = 2, linewidth = 0.25) +
  geom_text(data = gwas_pvalue_scatter_annotation,
            aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, vjust = 1,
            size = 2.6, color = 'grey25') +
  facet_grid(~test_label) +
  scale_color_gradient2(high = high_col, low = low_col, mid = 'gray90',
                        name = expression(log[10](AF[AoU] / AF[UKB]))) +
  scale_shape_manual(name = NULL,
                     values = setNames(c(16, 17),
                                       c('UKB P > 0', ukb_pvalue_zero_label))) +
  scale_x_continuous(limits = c(0, pvalue_plot_cap), expand = expansion(mult = c(0.02, 0.03))) +
  scale_y_continuous(limits = c(0, pvalue_plot_cap), expand = expansion(mult = c(0.02, 0.03))) +
  labs(x = expression(-log[10](UKB~italic(P))),
       y = expression(-log[10](AoU+UKB~META~italic(P)))) +
  themes +
  guides(color = guide_colorbar(direction = 'horizontal', title.position = 'left',
                                barwidth = unit(4, 'cm'), barheight = unit(0.4, 'cm'), order = 1),
         shape = guide_legend(nrow = 1, override.aes = list(size = 3, alpha = 1), order = 2)) +
  theme(legend.position = 'top', legend.box = 'vertical',
        legend.spacing.y = unit(0, 'mm'), legend.margin = margin(0, 0, 0, 0),
        legend.text = element_text(size = 11), legend.title = element_text(size = 12),
        axis.text = element_text(size = 11), axis.title = element_text(size = 14),
        strip.text = element_text(size = 13, face = 'bold'))
if (!supp_only) output_figure(p_gwas_ukb_meta_pvalue_scatter, 'supplement', 'supp_figure_31_gwas_ukb_meta_pvalue_scatter_new', 3.5, 7)


##########################################################################
# Combined GWAS-analysis supplementary figure.                            #
##########################################################################
panel_label_args <- list(
  label_size = 20,
  label_fontface = 'bold',
  label_fontfamily = 'Arial',
  label_colour = 'black',
  hjust = 0,
  vjust = 1
)

p_gwas_analysis_within_aou_row <- do.call(
  cowplot::plot_grid,
  c(
    list(
      p_acaf_upset + theme(plot.margin = unit(c(0.6, 0, 0, 0), 'cm')),
      labels = 'a',
      ncol = 1
    ),
    panel_label_args
  )
)

p_gwas_analysis_pleiotropy_row <- do.call(
  cowplot::plot_grid,
  c(
    list(
      p_pleiotropy_gwas + theme(plot.margin = unit(c(0.4, 0, 0, 0), 'cm')),
      labels = 'b',
      ncol = 1
    ),
    panel_label_args
  )
)

p_gwas_analysis_af_row <- do.call(
  cowplot::plot_grid,
  c(
    list(
      p_af_comparison + theme(plot.margin = unit(c(0.4, 0.2, 0, 0), 'cm')),
      p_af_pop_meta_distribution + theme(plot.margin = unit(c(0.4, 0, 0, 0.2), 'cm')),
      labels = c('c', 'd'),
      ncol = 2,
      rel_widths = c(1, 1)
    ),
    panel_label_args
  )
)

p_gwas_analysis_cross_biobank_row <- do.call(
  cowplot::plot_grid,
  c(
    list(
      p_gwas_meta_comparison_counts + theme(plot.margin = unit(c(0.4, 0.2, 0, 0), 'cm')),
      p_gwas_ukb_meta_pvalue_scatter + theme(plot.margin = unit(c(0.4, 0, 0, 0.2), 'cm')),
      labels = c('e', 'f'),
      ncol = 2,
      rel_widths = c(0.85, 1.15)
    ),
    panel_label_args
  )
)

supp_figure_31_gwas_analysis <- cowplot::plot_grid(
  p_gwas_analysis_within_aou_row,
  p_gwas_analysis_pleiotropy_row,
  p_gwas_analysis_af_row,
  p_gwas_analysis_cross_biobank_row,
  ncol = 1,
  rel_heights = c(1.05, 1.05, 1, 1)
)
# Do not auto-print this tall multi-row plot in the interactive IDE pane:
# small plot panes can give child grobs zero height and fail with
# "Viewport has zero dimension(s)". Export on the fixed-size PNG device below.
output_figure(supp_figure_31_gwas_analysis, 'supplement', 'supp_figure_31_gwas_analysis_new', height = 16, width = 12)


if (!supp_only) {
##########################################################################
# Supplementary data tables for the GWAS-analysis figure.                 #
##########################################################################
gwas_supp_table_dir <- path.expand('~/Dropbox (Partners HealthCare)/aou_v8/tables')
dir.create(gwas_supp_table_dir, recursive = TRUE, showWarnings = FALSE)

af_pop_meta_locus_table <- af_pop_meta %>%
  annotate_variant_position() %>%
  mutate(chromosome_id = str_remove(as.character(chromosome), '^chr')) %>%
  group_by(phenoname, chromosome_id, bin_start) %>%
  dplyr::summarize(
    n_af_pop_meta_rows = n(),
    max_abs_log10_af_pop_meta_ratio = max(abs_log10_af_ratio, na.rm = TRUE),
    af_pop_meta_details = paste(
      sprintf(
        '%s|%s|AF_group=%s|AF_META=%s|log10_AF_group_over_AF_META=%s',
        SNP,
        ancestry_label,
        signif(AF_pop, 4),
        signif(AF_meta, 4),
        signif(log10_af_ratio, 4)
      ),
      collapse = '; '
    ),
    .groups = 'drop'
  )

sharing_table_group_matrix <- as.matrix(variant_data_wide_for_sharing[, aou_similarity_groups])
supplementary_gwas_cross_group_sharing_pleiotropy <- variant_data_wide_for_sharing %>%
  mutate(
    chromosome_id = str_remove(as.character(chromosome), '^chr'),
    phenotype_category = str_replace_all(as.character(category), '\n', ' '),
    similarity_groups_with_signal = make_sharing_pattern(sharing_table_group_matrix),
    n_similarity_groups_with_signal = rowSums(sharing_table_group_matrix)
  ) %>%
  left_join(
    pheno_info_full %>%
      select(phenoname, description) %>%
      distinct(),
    by = c('Phenotype' = 'phenoname')
  ) %>%
  left_join(
    gwas_cross_domain_pleiotropy_summary %>%
      mutate(chromosome_id = str_remove(as.character(chromosome), '^chr')) %>%
      select(chromosome_id, bin_start,
             pleiotropic_locus_n_phenotypes = n_phenotypes,
             pleiotropic_locus_n_domains = n_domains,
             pleiotropic_locus_domain_list = domains),
    by = c('chromosome_id', 'bin_start')
  ) %>%
  left_join(
    af_pop_meta_locus_table,
    by = c('Phenotype' = 'phenoname', 'chromosome_id', 'bin_start')
  ) %>%
  mutate(
    is_cross_domain_pleiotropic_locus = !is.na(pleiotropic_locus_n_domains),
    pleiotropic_locus_n_phenotypes = replace_na(pleiotropic_locus_n_phenotypes, 0L),
    pleiotropic_locus_n_domains = replace_na(pleiotropic_locus_n_domains, 0L)
  ) %>%
  select(
    phenotype = Phenotype,
    phenotype_description = description,
    chromosome,
    bin_start,
    phenotype_category,
    all_of(aou_similarity_groups),
    similarity_groups_with_signal,
    n_similarity_groups_with_signal,
    is_cross_domain_pleiotropic_locus,
    pleiotropic_locus_n_phenotypes,
    pleiotropic_locus_n_domains,
    pleiotropic_locus_domain_list,
    n_af_pop_meta_rows,
    max_abs_log10_af_pop_meta_ratio,
    af_pop_meta_details
  ) %>%
  arrange(chromosome, bin_start, phenotype)

supplementary_gwas_cross_biobank_meta_analysis <- gwas_meta_comparison_loci %>%
  left_join(
    pheno_info_full %>%
      select(phenoname, description, category) %>%
      distinct(),
    by = 'phenoname'
  ) %>%
  mutate(
    phenotype_category = if_else(category %in% c('pfhh_survey', 'mhwb_survey'), 'self-reported', category),
    af_aou_over_ukb_log10 = log10(aou_AF_Allele2 / ukb_AF_Allele2)
  ) %>%
  select(
    phenotype = phenoname,
    phenotype_description = description,
    phenotype_category,
    chromosome,
    bin_start,
    test_type,
    test_label,
    sig_aou,
    sig_ukb,
    sig_meta,
    signal_class,
    min_aou_Pvalue,
    min_ukb_Pvalue,
    min_META_Pvalue,
    aou_AF_Allele2,
    ukb_AF_Allele2,
    META_AF_Allele2,
    af_aou_over_ukb_log10,
    representative_variant,
    n_variant_rows,
    n_ukb_p_zero_rows,
    n_meta_p_zero_rows
  ) %>%
  arrange(test_label, chromosome, bin_start, phenotype)

gwas_cross_group_sharing_pleiotropy_table_path <- file.path(
  gwas_supp_table_dir,
  'supplementary_data_gwas_cross_group_sharing_pleiotropy.tsv'
)
gwas_cross_biobank_meta_analysis_table_path <- file.path(
  gwas_supp_table_dir,
  'supplementary_data_gwas_cross_biobank_single_variant_meta_analysis.tsv'
)

write_tsv(supplementary_gwas_cross_group_sharing_pleiotropy,
          gwas_cross_group_sharing_pleiotropy_table_path)
write_tsv(supplementary_gwas_cross_biobank_meta_analysis,
          gwas_cross_biobank_meta_analysis_table_path)


##########################################################################
# Legacy meta-only TSV export.                                           #
##########################################################################
# Full Figure 4a (CAF-colored UKB-vs-META scatter) and 4b (obtain_novelty_data_for_plot() /
# plot_novelty()) are NOT built here. Both are hardcoded to gene-level burden results
# (obtain_novelty_data_for_plot() in aou_gwas/R/constants.R:404-473 has zero parameters and
# every path/column name inside it is burden/LoF-specific -- confirmed by reading it; it cannot
# be pointed at variant-level data without a rewrite). Per your instruction, only the meta-only
# table is built now.
#
# PENDING: requires running aou_gwas/v8/figure_prep/export_variant_meta_comparison.py first, which
# adds the significance-flagging/export step that aou_ukb_meta.py's genome/exome analysis-type
# stages never had (they stop at the merged META_genome_aou_ukb*.mt/META_exome_aou_ukb*.mt
# checkpoint -- confirmed by reading aou_ukb_meta.py:724-855). QC_TAG='_QC' verified against
# actual GCS checkpoints (gsutil stat swept every _SUCCESS marker across all tag combinations --
# both exome and genome pipelines were run with --qc-results), hence the _QC suffix below.
genome_meta_only <- read_gcs_cached('gs://aou_wlu/v8_analysis/aou_ukb_meta/significant_in_meta_only_genome_QC.txt.bgz',
                                    'significant_in_meta_only_genome_QC')
exome_meta_only <- read_gcs_cached('gs://aou_wlu/v8_analysis/aou_ukb_meta/significant_in_meta_only_exome_QC.txt.bgz',
                                   'significant_in_meta_only_exome_QC')

gwas_meta_only_table <- bind_rows(
  genome_meta_only %>% mutate(test_type = 'genome_variant'),
  exome_meta_only %>% mutate(test_type = 'exome_variant')
) %>%
  merge(., pheno_info_full %>% select(phenoname, description, category) %>% distinct(), by = 'phenoname', all.x = TRUE)
write_tsv(gwas_meta_only_table, '~/Dropbox (Partners HealthCare)/aou_v8/tables/supp_gwas_significant_in_meta_only.tsv')
gwas_meta_only_n_rows <- nrow(gwas_meta_only_table)


##########################################################################
# Final numerical outputs.                                                #
##########################################################################
cat('\n\n=== GWAS-analysis supplementary data tables ===\n')
cat(sprintf('%s rows written to %s\n',
            comma(nrow(supplementary_gwas_cross_group_sharing_pleiotropy)),
            gwas_cross_group_sharing_pleiotropy_table_path))
cat(sprintf('%s rows written to %s\n',
            comma(nrow(supplementary_gwas_cross_biobank_meta_analysis)),
            gwas_cross_biobank_meta_analysis_table_path))

cat('\n\n=== GWAS sharing counts across AoU similarity groups (Panel A) ===\n')
print(as_tibble(gwas_sharing_counts), n = Inf)

gwas_sharing_by_n_groups <- gwas_sharing_counts %>%
  dplyr::group_by(n_aou_groups) %>%
  dplyr::summarise(
    n = sum(n_locus_phenotype_associations),
    .groups = "drop"
  )

gwas_sharing_by_n_groups

# Associations detected in >=1 individual similarity group
n_detected_individual <- gwas_sharing_by_n_groups %>%
  dplyr::filter(n_aou_groups >= 1) %>%
  dplyr::summarise(n = sum(n)) %>%
  dplyr::pull(n)

# Summary used in the response
gwas_sharing_summary <- gwas_sharing_by_n_groups %>%
  dplyr::mutate(
    group_bin = dplyr::case_when(
      n_aou_groups == 0 ~ "META only",
      n_aou_groups == 1 ~ "1 group",
      n_aou_groups == 2 ~ "2 groups",
      n_aou_groups == 3 ~ "3 groups",
      n_aou_groups >= 4 ~ "4+ groups"
    )
  ) %>%
  dplyr::group_by(group_bin) %>%
  dplyr::summarise(
    n = sum(n),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    pct_among_individual = dplyr::if_else(
      group_bin != "META only",
      100 * n / n_detected_individual,
      NA_real_
    )
  )

gwas_sharing_summary

cat('\n\n=== AF_pop/AF_META heterogeneity summary for matched AoU ancestry-specific and META ACAF signals (Panel D) ===\n')
print(as_tibble(af_pop_meta_summary), n = Inf)

cat('\n\n=== GWAS cross-domain pleiotropic-locus summary (Panel B; META, PLINK-clumped 500kb locus bins) ===\n')
cat(sprintf('%s loci were associated with phenotypes spanning >=2 phenotype domains.\n',
            comma(gwas_cross_domain_pleiotropy_n_loci)))
print(as_tibble(gwas_cross_domain_pleiotropy_n_phenotypes_summary))

cat('\n\n=== Cross-biobank discovery counts (Panel E) ===\n')
cat(sprintf('Cross-biobank only is defined as significant in the AoU+UKB meta-analysis but not significant in AoU alone or UKB alone; all P thresholds use %s.\n',
            format(GWAS_PVALUE_THRESHOLD, scientific = TRUE)))
print(as_tibble(gwas_meta_comparison_counts), n = Inf)

cat('\n\n=== Panel F locus-level cross-check against Panel E ===\n')
print(
  as_tibble(gwas_pvalue_scatter_annotation) %>%
    select(test_label, n_loci_plotted, n_ukb_alone, n_cross_biobank_only,
           n_overlapping, n_ukb_p_zero),
  n = Inf
)

cat('\n\n=== Panel F UKB p-value continuity diagnostic ===\n')
print(as_tibble(panel_f_pvalue_continuity_diagnostic), n = Inf)
cat('A hard x-axis separation is expected if max_finite_positive_ukb_neglog10p is far below the plotting cap while n_ukb_p_zero_loci is large; that indicates a discontinuity in the input P values, not a plotting artifact.\n')

cat('\n\n=== UKB/META row-level p-value diagnostics for cross-biobank inputs (Panels E/F) ===\n')
print(as_tibble(pvalue_zero_diagnostic), n = Inf)
cat(sprintf('Panel F is locus-level and caps exact-zero display values at -log10(P)=%s; row-level zeros above are diagnostic only and should not be compared directly with Panel E counts.\n',
            pvalue_plot_cap))
cat('The R-side Pan-UKB p-value recovery only works for rows present in significant_in_any. If genome UKB-only rows were filtered out by the bad upstream sig_ukb flag, they are absent from the TSV/RDS and must be recovered by regenerating the export.\n')
cat('If genome UKB-significant rows remain absent, inspect n_ukb_p_recovered_from_export, n_ukb_p_lt_threshold, and min_ukb_p above; a minimum corrected UKB P value above the threshold means no currently exported genome row can be UKB-only regardless of the plotting code.\n')
print(as_tibble(gwas_meta_comparison_flag_export_diagnostic), n = Inf)

cat('\n\n=== Meta-only export table size ===\n')
cat(sprintf('%s rows written to supp_gwas_significant_in_meta_only.tsv.\n', comma(gwas_meta_only_n_rows)))
}
