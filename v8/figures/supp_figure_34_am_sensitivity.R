# AlphaMissense sensitivity analysis across 300 real AxA phenotypes.
suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

script_path <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE))
if (!file.exists(script_path)) script_path <- gsub('~+~', ' ', script_path, fixed = TRUE)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop('Usage: Rscript supp_figure_34_am_sensitivity.R [summary-directory]')
workspace <- normalizePath(file.path(dirname(normalizePath(script_path, mustWork = TRUE)),
                                     '..', '..', '..'), mustWork = TRUE)
figure_dir <- if (length(args)) normalizePath(args[1], mustWork = TRUE) else
  file.path(workspace, 'rvas_am_validation', 'discovery_weighted_pilot', 'check_300_meta_p6.7e-7')
supplement_dir <- file.path(dirname(workspace), 'aou_v8', 'figures', 'supplement')
if (!dir.exists(supplement_dir)) stop('Supplementary figure directory not found: ', supplement_dir)
output <- file.path(supplement_dir, 'supp_figure_34_am_sensitivity')
overlap <- read_tsv(file.path(figure_dir, 'overlap_summary.tsv'), show_col_types = FALSE)
concordance <- read_tsv(file.path(figure_dir, 'concordance.tsv'),
                        col_types = cols(phenotype = col_character()), show_col_types = FALSE)

mask_labels <- c(
  'production/pLoF' = 'Original\npLoF',
  'production/missenseLC' = 'Original\nmissense',
  'production/pLoF;missenseLC' = 'Original\npLoF + missense',
  'am/missenseLC' = 'AM-weighted\nmissense',
  'am/pLoF;missenseLC' = 'AM-weighted\npLoF + missense'
)
tests <- names(mask_labels)
count_columns <- c('n_matched', 'left_hits_matched', 'right_hits_matched',
                   'shared', 'left_only', 'right_only')
pair_keys <- c('left', 'right')
concordance <- concordance |>
  dplyr::mutate(left = paste(left_method, left_mask, sep = '/'),
         right = paste(right_method, right_mask, sep = '/')) |>
  dplyr::filter(left %in% tests, right %in% tests)
pairs <- concordance |>
  dplyr::group_by(left, right) |>
  dplyr::summarise(n_phenotypes = dplyr::n_distinct(phenotype), dplyr::across(dplyr::all_of(count_columns), sum),
            .groups = 'drop')
source_pairs <- overlap |>
  dplyr::transmute(left = paste(left_method, left_mask, sep = '/'),
            right = paste(right_method, right_mask, sep = '/'),
            n_phenotypes, dplyr::across(dplyr::all_of(count_columns))) |>
  dplyr::filter(left %in% tests, right %in% tests)
stopifnot(dplyr::n_distinct(concordance$phenotype) == 300L,
          !anyNA(concordance[c('phenotype', count_columns)]),
          !anyDuplicated(concordance[c('phenotype', pair_keys)]),
          nrow(pairs) == choose(length(tests), 2),
          !anyDuplicated(with(pairs, paste(pmin(left, right), pmax(left, right)))),
          all(pairs$n_phenotypes == 300L), setequal(pairs, source_pairs),
          all(pairs$shared + pairs$left_only == pairs$left_hits_matched),
          all(pairs$shared + pairs$right_only == pairs$right_hits_matched))

hit_totals <- dplyr::bind_rows(
  dplyr::transmute(concordance, phenotype, test = left, hits = left_hits_total),
  dplyr::transmute(concordance, phenotype, test = right, hits = right_hits_total)
) |> distinct()
stopifnot(!anyNA(hit_totals$hits), !anyDuplicated(hit_totals[c('phenotype', 'test')]),
          setequal(hit_totals$test, tests), all(dplyr::count(hit_totals, test)$n == 300L))
totals <- hit_totals |>
  dplyr::group_by(test) |>
  dplyr::summarise(total = sum(hits), .groups = 'drop')

method_levels <- c('Original', 'AM-weighted')
method_colors <- setNames(c('#4D4D4D', '#4C78A8'), method_levels)
discovery <- pairs |>
  dplyr::filter(left %in% tests[2:3], right == sub('^production/', 'am/', left)) |>
  dplyr::mutate(mask = factor(dplyr::if_else(left == tests[2], 'Missense', 'pLoF + missense'),
                       levels = c('Missense', 'pLoF + missense')))
stopifnot(nrow(discovery) == 2L)
panel_a_data <- dplyr::bind_rows(
  dplyr::transmute(discovery, mask, method = 'Original', category = 'Shared', n = shared),
  dplyr::transmute(discovery, mask, method = 'Original', category = 'Original only', n = left_only),
  dplyr::transmute(discovery, mask, method = 'AM-weighted', category = 'Shared', n = shared),
  dplyr::transmute(discovery, mask, method = 'AM-weighted', category = 'AM only', n = right_only)
) |>
  dplyr::mutate(method = factor(method, levels = method_levels),
         category = factor(category, levels = c('Shared', 'Original only', 'AM only')))
panel_a_totals <- panel_a_data |>
  dplyr::group_by(mask, method) |>
  dplyr::summarise(total = sum(n), .groups = 'drop')
panel_b_data <- pairs |>
  dplyr::filter(left == 'production/pLoF', right %in% c('production/missenseLC', 'am/missenseLC')) |>
  dplyr::mutate(method = factor(dplyr::if_else(right == tests[2], method_levels[1], method_levels[2]),
                         levels = method_levels),
         fraction = shared / left_hits_matched,
         label = paste0(shared, '/', left_hits_matched, '\n',
                        scales::percent(fraction, accuracy = 0.1)))
stopifnot(nrow(panel_b_data) == 2L, all(panel_b_data$left_hits_matched > 0))

figure_font <- 'Arial'
# Match the shared AxA theme and the faceted bars in Supplementary Figs. 29 and 35.
base_theme <- theme_classic(base_size = 11, base_family = figure_font) +
  theme(
    axis.title = element_text(size = 12, color = 'black', face = 'plain', lineheight = 1.05),
    axis.text = element_text(size = 11, color = 'black'),
    axis.line = element_line(color = 'black', linewidth = 0.4),
    axis.ticks = element_line(color = 'black', linewidth = 0.4),
    strip.text = element_text(size = 11, face = 'bold', color = 'black',
                              margin = margin(3, 4, 3, 4)),
    strip.background = element_rect(fill = 'white', color = 'black', linewidth = 0.4),
    legend.text = element_text(size = 10, color = 'black'),
    legend.title = element_blank(),
    legend.position = 'top',
    legend.key.size = grid::unit(9, 'pt'),
    legend.margin = margin(),
    legend.box.spacing = grid::unit(3, 'pt'),
    plot.margin = margin(5, 6, 5, 6)
  )

panel_a <- ggplot(panel_a_data, aes(method, n, fill = category)) +
  geom_col(width = 0.65, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = n, color = category), size = 3.3, family = figure_font,
            position = position_stack(vjust = 0.5, reverse = TRUE), show.legend = FALSE) +
  geom_text(data = panel_a_totals, aes(method, total, label = total),
            inherit.aes = FALSE, vjust = -0.45, size = 4, family = figure_font) +
  facet_wrap(vars(mask), nrow = 1) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  scale_fill_manual(values = c('Shared' = '#D2D9E0', 'Original only' = method_colors[[1]],
                               'AM only' = method_colors[[2]])) +
  scale_color_manual(values = c('Shared' = 'black', 'Original only' = 'white', 'AM only' = 'white')) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = 'Significant associations') +
  base_theme

panel_b <- ggplot(panel_b_data, aes(method, fraction, fill = method)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_text(aes(label = label), vjust = -0.35, size = 4, family = figure_font) +
  scale_fill_manual(values = method_colors) +
  scale_x_discrete(labels = setNames(c('Original\nmissense', 'AM-weighted\nmissense'), method_levels)) +
  scale_y_continuous(labels = scales::label_percent(), expand = expansion(mult = c(0, 0.27))) +
  labs(x = NULL, y = 'Original pLoF hits also\nsignificant in missense (%)') +
  base_theme

panel_c_data <- dplyr::bind_rows(
  dplyr::select(pairs, left, right, hits = shared),
  dplyr::rename(dplyr::select(pairs, left, right, hits = shared), left = right, right = left),
  dplyr::transmute(totals, left = test, right = test, hits = total)
) |>
  dplyr::mutate(diagonal = left == right, overlap_hits = dplyr::if_else(diagonal, NA_real_, hits),
         left = factor(left, levels = rev(tests)), right = factor(right, levels = tests))
panel_c <- ggplot(panel_c_data, aes(right, left, fill = overlap_hits)) +
  geom_tile(color = 'white', linewidth = 0.6) +
  geom_text(aes(label = hits, color = !diagonal & hits >= 260,
                fontface = dplyr::if_else(diagonal, 'bold', 'plain')),
            family = figure_font, size = 3.6, show.legend = FALSE) +
  scale_x_discrete(labels = mask_labels, expand = expansion(add = 0)) +
  scale_y_discrete(labels = mask_labels, expand = expansion(add = 0)) +
  scale_fill_gradient(low = '#EBF4FF', high = '#083478', na.value = '#D9D9D9',
                      name = 'Shared hits') +
  scale_color_manual(values = c('FALSE' = 'black', 'TRUE' = 'white')) +
  guides(fill = guide_colourbar(direction = 'horizontal', title.position = 'left',
                                barwidth = grid::unit(45, 'mm'), barheight = grid::unit(3, 'mm'))) +
  labs(x = NULL, y = NULL) +
  base_theme +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text = element_text(size = 10, lineheight = 0.95),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        legend.title = element_text(size = 10, face = 'plain'))

figure <- (panel_a | panel_b | panel_c) +
  plot_layout(widths = c(1.55, 1, 1.55)) +
  plot_annotation(tag_levels = 'a', theme = theme(
    plot.tag = element_text(family = figure_font, size = 12, face = 'bold', color = 'black')
  ))

# Panel A/B comparisons also supply cells in C, so store each comparison once.
plotted_stats <- dplyr::bind_rows(
  dplyr::mutate(pairs, statistic = 'pairwise', panels = dplyr::case_when(
    left %in% discovery$left & right == sub('^production/', 'am/', left) ~ 'A,C',
    left == 'production/pLoF' & right %in% c('production/missenseLC', 'am/missenseLC') ~ 'B,C',
    TRUE ~ 'C'
  ), fraction = dplyr::if_else(panels == 'B,C', shared / left_hits_matched, NA_real_)),
  dplyr::transmute(totals, statistic = 'test_total', panels = 'C', left = test, right = test,
            n_phenotypes = 300L, total)
) |>
  dplyr::select(statistic, panels, left, right, n_phenotypes, dplyr::all_of(count_columns), fraction, total)
write_tsv(plotted_stats, file.path(figure_dir, 'axa_300_meta_am_vs_original_supplement_stats.tsv'))
ggsave(paste0(output, '.pdf'), figure, device = grDevices::cairo_pdf,
       width = 16, height = 5.8, bg = 'white')
ggsave(paste0(output, '.png'), figure, width = 16, height = 5.8, dpi = 350, bg = 'white')
