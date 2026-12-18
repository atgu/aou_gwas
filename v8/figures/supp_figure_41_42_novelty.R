# Supplementary Figures 41-42.
source(if (file.exists('R/constants.R')) 'R/constants.R' else '~/Dropbox (Partners HealthCare)/github_repo/aou_gwas/R/constants.R')



pop_pattern = c('afr' = 'white',
                'amr' = 'grey90',
                'eas' = 'white',
                'eur' = 'grey90',
                'mid' = 'white',
                'sas'= 'grey90',
                'aou_meta'= 'white',
                'ukb_meta' = 'grey90',
                'all_meta'= 'white')

# Change only the printed phenotype after splitting and ordering the original associations.
short_lab_labels <- function(labels) {
  phenotype <- sub(' ~ .*$', '', labels)
  short <- dplyr::recode(phenotype,
    'Leukocytes [#/volume] in blood by automated count' = 'Leukocyte count',
    'Erythrocytes [#/volume] in blood by automated count' = 'Erythrocyte count',
    'Lymphocytes [#/volume] in blood by automated count' = 'Lymphocyte count',
    'Monocytes [#/volume] in blood by automated count' = 'Monocyte count',
    'Lymphocytes/100 leukocytes in blood by automated count' = 'Lymphocytes (%)',
    'Eosinophils/100 leukocytes in blood by automated count' = 'Eosinophils (%)',
    'Basophil percentage' = 'Basophils (%)',
    'Monocyte percentage' = 'Monocytes (%)',
    'Neutrophil percentage' = 'Neutrophils (%)',
    'Hemoglobin a1c/hemoglobin.total in blood' = 'HbA1c',
    'Hemoglobin [mass/volume] in blood' = 'Hemoglobin',
    'Creatinine [mass/volume] in serum or plasma' = 'Serum/plasma creatinine',
    'Calcium [mass/volume] in serum or plasma' = 'Serum/plasma calcium',
    'Bilirubin.total [mass/volume] in serum or plasma' = 'Total bilirubin (serum/plasma)',
    'High density lipoprotein' = 'HDL',
    'Low density lipoprotein' = 'LDL',
    'Red cell distribution width' = 'RDW',
    'Mean corpuscular hemoglobin concentration' = 'MCHC',
    'Mean corpuscular volume' = 'MCV',
    'Mean platelet volume' = 'MPV',
    'Aspartate aminotransferase' = 'AST',
    'Alkaline phosphatase' = 'ALP',
    'Gamma-glutamyl transferase' = 'GGT')
  paste0(short, substring(labels, nchar(phenotype) + 1L))
}

full_new_hits <- obtain_novelty_data_for_plot()
figure_numbers <- c(lab_measurement = 41, physical_measurement = 42)
if (identical(Sys.getenv('AOU_SUPP_41_ONLY'), '1')) figure_numbers <- figure_numbers['lab_measurement']
for (category_name in names(figure_numbers)) {
  if (category_name == 'lab_measurement') {
    # Reserve only the width of each facet's shortened labels.
    panel <- evidence_matrix(full_new_hits, category_name, pop_pattern, label_family = 'sans',
                             label_formatter = short_lab_labels, compact_labels = TRUE) +
      theme(panel.spacing.x = unit(0, 'mm'))
  } else {
    panel <- evidence_matrix(full_new_hits, category_name, pop_pattern)
  }
  # Narrow Figure 41 without reducing row height. Figure 42 keeps its 12:10 layout.
  row_span <- max(vapply(split(panel$data$assoc, panel$data$panel),
                         function(x) diff(range(x)), numeric(1)))
  height <- max(11.5, (70 + 5.6 * row_span) / 25.4)
  width <- if (category_name == 'lab_measurement') 0.9 * height else 1.2 * height
  output_figure(panel, 'supplement',
                paste0('supp_figure_', figure_numbers[[category_name]], '_', category_name, '_revision_v1_new'),
                width = width, height = height)
}
