# Supplementary Figures 16-18.
source('~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')

raw_qq_data <- function(max_MAF = 0.001, type = 'burden'){
  p_field = P_VALUE_FIELDS[type]
  is_variant_test = type %in% c('genome_variant', 'exome_variant')
  print(p_field)
  qq_data <- data.frame()
  for(anc in names(pops)){
    if(anc == 'meta') next
    for(prevalence in c('1e-04', '0.001', '0.01', '0.02', '0.05', '0.1', '0.2', '0.5', 'continuous')){
      print(paste0('Loading ', anc, ' random ', prevalence, ' ...'))
      # Variant-level (GWAS) results have no gene-level max_MAF stratification and are exported
      # as the downsampled 'approx_cdf' table rather than the gene-level 'exact' table.
      gcs_path <- if(is_variant_test){
        paste0('gs://aou_analysis/v8/ht_results/', toupper(anc),'/phenotype_random_0.5_', prevalence,'_3/', type, '_results_approx_cdf_expected_p.txt.bgz')
      }else{
        paste0('gs://aou_analysis/v8/ht_results/', toupper(anc),'/phenotype_random_0.5_', prevalence,'_3/gene_results_exact_expected_p_', max_MAF,'.txt.bgz')
      }
      # read_gcs_fast() throws a hard error on a missing object -- not every ancestry x
      # prevalence combination is guaranteed to have been generated, so skip rather than
      # aborting the whole loop and losing everything already loaded.
      tmp_qq <- tryCatch(read_gcs_fast(gcs_path), error = function(e){
        print(paste0('  Missing or failed to load (skipping): ', gcs_path))
        NULL
      })
      if(is.null(tmp_qq)) next
      tmp_qq <- tmp_qq %>%
        mutate(ancestry = anc,
               prevalence = if_else(prevalence == '1e-04', '0.0001', prevalence))
      tmp_qq$observed = tmp_qq[[paste0(p_field, '_log10')]]
      tmp_qq$expected = tmp_qq[[paste0(p_field, '_expected_log10')]]
      tmp_qq <- tmp_qq %>% select(ancestry, prevalence, observed, expected)
      qq_data <- rbind(qq_data, tmp_qq)
    }
  }
  qq_data <- qq_data %>%
    mutate(
      ancestry = factor(ancestry, levels = c( 'afr', 'amr', 'eas', 'eur', 'mid','sas')),
      prevalence = factor(prevalence, levels = c('0.0001', '0.001', '0.01', '0.02', '0.05', '0.1', '0.2', '0.5', 'continuous'))
    )
  return(qq_data)
}


prepare_qq_plot_data_v8 <- function(max_MAF = '0.001', type='burden'){
  ## Generated in aou_gwas/v8/figure_prep/generate_random_pheno_lambda_gc.py
  lambda_data <- read_gcs_fast(paste0('gs://aou_wlu/v8_analysis/random_phenotype_3_lambda_per_ancestry_max_MAF_1e_3_', type,'.tsv'))
  qq_path <- paste0(aou_qc_data_path, 'preliminary/random_phenotype_3_max_MAF_', max_MAF, '_', type, '_qq_data.tsv')
  if(!file.exists(qq_path)){
    qq_data <- raw_qq_data(max_MAF = max_MAF, type = type)
    write_tsv(qq_data, qq_path)
  }else{
    qq_data <- read_tsv(qq_path) %>%
      mutate(prevalence = if_else(is.na(prevalence), '0.0001', prevalence)) %>%
      mutate(prevalence = factor(prevalence, levels = rev(c('0.0001', '0.001', '0.01', '0.02', '0.05', '0.1', '0.2', '0.5', 'continuous'))))
  }

  max_data <- qq_data  %>%
    group_by(prevalence) %>%
    dplyr::summarize(max = max(observed, na.rm=T)) %>%
    dplyr::mutate(pheno_max = if_else(is.infinite(max), 300, max))
  lambda_data <- lambda_data %>%
    mutate(prevalence = if_else(prevalence == '1e-04', '0.0001', prevalence))%>%
    merge(., max_data, by = 'prevalence', all.x = T) %>%
    mutate(prevalence = factor(prevalence, levels = rev(c('0.0001', '0.001', '0.01', '0.02', '0.05', '0.1', '0.2', '0.5', 'continuous'))))
  return(list(lambda_data, qq_data))
}

make_qq_plot <- function(plot_data, type, fast_plot = TRUE){
  groups <- setdiff(names(pops), 'meta')
  if(fast_plot){
    figure <- ggplot() + scattermore::geom_scattermore(
      aes(x =expected, y=observed, color = ancestry),
      pointsize = 15, pixels = c(1024, 1024), alpha = 0.5,
      data = plot_data[[2]]
    )+
      geom_abline(intercept = 0, slope = 1, lty=2) +
      # geom_hline(yintercept = -log10(0.05), lty=2) +
      labs(x="Expected -log10(p)", y="Observed -log10(p)", color = 'Genetic similarity group') +
      scale_color_manual(values = pop_colors, breaks = groups, labels = pops[groups]) +
      scale_fill_manual(values = pop_colors, breaks = groups, labels = pops[groups])+
      themes +
      theme(plot.title = element_text(size = 13)) +
      geom_text(data = plot_data[[1]], aes(x = 0, y = -as.numeric(factor(ancestry))*pheno_max/15 + 16*pheno_max/15, label = paste0(as.character(round(lambda_gc, 3))), color = ancestry), hjust = -0.1, show.legend = F)

  }else{
    figure <- plot_data[[2]] %>%
      ggplot+ aes(y=observed,x=expected, color = ancestry) +
      geom_point(alpha = 0.5) +
      geom_abline(intercept = 0, slope = 1, lty=2) +
      geom_hline(yintercept = -log10(0.05), lty=2) +
      labs(x="Expected -log10(p)", y="Observed -log10(p)", color = 'Genetic similarity group') +
      scale_color_manual(values = pop_colors, breaks = groups, labels = pops[groups]) +
      scale_fill_manual(values = pop_colors, breaks = groups, labels = pops[groups]) +
      themes +
      theme(plot.title = element_text(size = 13)) +
      geom_text(data = plot_data[[1]], aes(x = 0, y = as.numeric(factor(ancestry))*(pheno_max-3.5)/4+3.5, label = paste0(as.character(round(lambda_gc, 3))), color = ancestry), hjust = -0.1, show.legend = F)
  }
  figure <- figure +
    theme(legend.position = 'top') +
    facet_wrap(~prevalence, scales = 'free', ncol = 3)  +
    guides(colour = guide_legend(nrow = 1, byrow = TRUE), label='none')
  is_variant_test <- type %in% c('genome_variant', 'exome_variant')
  file_tag <- if(is_variant_test) type else paste0('maxmaf_0.001_', type)
  supp_figure_number <- dplyr::recode(
    type,
    genome_variant = '16', burden = '17', exome_variant = '18'
  )
  output_figure(figure, 'supplement', paste0('supp_figure_', supp_figure_number, '_aou_v8_random_3_', file_tag), height = 8, width = 10)
  return(figure)
}

# Supplementary Figure 16. ACAF single variants.
plot_data <- prepare_qq_plot_data_v8(max_MAF = 'NA', type='genome_variant')
# EAS/MID/SAS have too few cases at these very low prevalences for common-variant GWAS
# to be well-powered/stable -- drop their points from just the 0.0001/0.001 panels, but
# keep the lambda_gc labels (plot_data[[1]]) for those ancestries.
drop_underpowered <- function(df) df %>% filter(!(ancestry %in% c('eas', 'mid', 'sas') & prevalence %in% c('0.0001', '0.001')))
plot_data[[2]] <- drop_underpowered(plot_data[[2]])
# pheno_max (used both for the panel's free y-scale and to position the stacked lambda
# labels) was computed from the pre-filter qq_data -- recompute from the filtered points
# so the axis actually tightens up, without dropping any ancestry's lambda_gc label.
new_max_data <- plot_data[[2]] %>%
  group_by(prevalence) %>%
  dplyr::summarize(max = max(observed, na.rm = TRUE)) %>%
  dplyr::mutate(pheno_max = if_else(is.infinite(max), 300, max))
plot_data[[1]] <- plot_data[[1]] %>%
  select(-max, -pheno_max) %>%
  merge(., new_max_data, by = 'prevalence', all.x = TRUE) %>%
  mutate(prevalence = factor(prevalence, levels = rev(c('0.0001', '0.001', '0.01', '0.02', '0.05', '0.1', '0.2', '0.5', 'continuous'))))
figure <- make_qq_plot(plot_data, 'genome_variant', fast_plot = T)

# Supplementary Figure 17. Gene burden at maxMAF 0.001.
plot_data <- prepare_qq_plot_data_v8(type='burden')
figure <- make_qq_plot(plot_data, 'burden', fast_plot = T)
# plot_data <- prepare_qq_plot_data_v8(type='skato')
# figure <- make_qq_plot(plot_data, 'skato', fast_plot = T)
# plot_data <- prepare_qq_plot_data_v8(type='skat')
# figure <- make_qq_plot(plot_data, 'skat', fast_plot = T)

# Supplementary Figure 18. Exome single variants.
plot_data <- prepare_qq_plot_data_v8(max_MAF = 'NA', type='exome_variant')
# EAS/MID/SAS have too few cases at these very low prevalences for exome single-variant tests
# to be well-powered/stable -- drop their points from just the 0.0001/0.001 panels, but
# keep the lambda_gc labels (plot_data[[1]]) for those ancestries.
drop_underpowered <- function(df) df %>% filter(!(ancestry %in% c('eas', 'mid', 'sas') & prevalence %in% c('0.0001', '0.001')))
plot_data[[2]] <- drop_underpowered(plot_data[[2]])
# pheno_max (used both for the panel's free y-scale and to position the stacked lambda
# labels) was computed from the pre-filter qq_data -- recompute from the filtered points
# so the axis actually tightens up, without dropping any ancestry's lambda_gc label.
new_max_data <- plot_data[[2]] %>%
  group_by(prevalence) %>%
  dplyr::summarize(max = max(observed, na.rm = TRUE)) %>%
  dplyr::mutate(pheno_max = if_else(is.infinite(max), 300, max))
plot_data[[1]] <- plot_data[[1]] %>%
  select(-max, -pheno_max) %>%
  merge(., new_max_data, by = 'prevalence', all.x = TRUE) %>%
  mutate(prevalence = factor(prevalence, levels = rev(c('0.0001', '0.001', '0.01', '0.02', '0.05', '0.1', '0.2', '0.5', 'continuous'))))
figure <- make_qq_plot(plot_data, 'exome_variant', fast_plot = T)
