"""Run PCA plots and sample selection in cloud workers; write outputs to GCS."""

import argparse
import base64
import shlex


ANCESTRIES = ('afr', 'amr', 'eas', 'eur', 'mid', 'sas')
FIGURES = dict(zip(ANCESTRIES, range(4, 10)))
INPUT_ROOT = 'gs://aou_analysis/v8/data/utils/pca/results'
OUTPUT_ROOT = 'gs://aou_wlu/v8_analysis/paper_preparation/pca_cloud'
IMAGE = 'us-central1-docker.pkg.dev/aou-neale-gwas/plot/aou_man_qq_with_python3.11:latest'


R_SCRIPT = r"""# Cloud worker for supp_figure_4_to_9_pca.py.
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(RColorBrewer)
  library(cowplot)
})
if (!requireNamespace('hexbin', quietly=TRUE)) stop('The worker image needs hexbin.')

figure_index <- c('afr'='4', 'amr'='5', 'eas'='6', 'eur'='7', 'mid'='8', 'sas'='9')

plot_pca_density <- function(dataset, first_pc, second_pc) {
  pc_biplot <- ggplot(dataset, aes_string(x=first_pc, y=second_pc)) +
    geom_hex(bins=50) +
    scale_fill_gradientn(trans = "log", breaks=c(1,20,400,8000,163000), name='Count',
                         colours = rev(brewer.pal(5,'Spectral'))) +
    theme_classic() +
    theme(text = element_text(size=16))
  return(pc_biplot)
}

pop_ellipse <- function(df, num_ellipses) {
  # get mean and SD of each PC among each pop
  pc_nams <- paste("PC",1:10,sep="")
  mean_pcs <- colMeans(df[,pc_nams])
  sd_pcs <- apply(df[,pc_nams],2,sd)
  # compute centroid distance for each individual
  centroid_dist <- rep(0,nrow(df))
  for(i in 1:num_ellipses) {
    centroid_dist <- centroid_dist + (df[,pc_nams[i]]-mean_pcs[i])^2/(sd_pcs[i]^2)
  }
  pop_dist <- df %>%
    dplyr::mutate(centroid_dist=centroid_dist)
  return(pop_dist)
}

pop_centroid <- function(ind_dist, cutpoint0, cutpoint1) {
  pop_cut <- subset(ind_dist, centroid_dist < cutpoint0)
  p_centroid <- ggplot(pop_cut, aes(x=centroid_dist)) +
    geom_histogram(bins=50) +
    labs(title=paste0('Sample size: ', nrow(subset(ind_dist, centroid_dist < cutpoint0)), ' -> ', nrow(subset(ind_dist, centroid_dist < cutpoint1)))) +
    xlab('Centroid distance') +
    ylab('Count') +
    geom_vline(xintercept=cutpoint1) +
    theme_bw() +
    theme(text = element_text(size=16))
  return(list(p=p_centroid, pop_cut=pop_cut))
}

save_filt_plots <- function(pop_name, pop_dist, cutpoint0, cutpoint1) {
  p_centroid0 = pop_centroid(pop_dist, cutpoint0, cutpoint1)
  ggsave(paste0(pca_figure_root, 'supp_figure_', figure_index[pop_name], '_aou_', pop_name, '_within_pop_centroid_nofilt.png'), p_centroid0$p, height=7, width=7, limitsize = FALSE)
  p2 <- plot_pca_density(subset(pop_dist, centroid_dist < cutpoint0), 'PC1', 'PC2')
  ggsave(paste0(pca_figure_root, 'supp_figure_', figure_index[pop_name], '_aou_',pop_name, '_within_pop_nofilt_pc1_2.png'), p2, limitsize = FALSE)
  p3 <- plot_pca_density(subset(pop_dist, centroid_dist < cutpoint0), 'PC3', 'PC4')
  ggsave(paste0(pca_figure_root, 'supp_figure_', figure_index[pop_name], '_aou_',pop_name, '_within_pop_nofilt_pc3_4.png'), p3, limitsize = FALSE)
  p4 <- plot_pca_density(subset(pop_dist, centroid_dist < cutpoint0), 'PC5', 'PC6')
  ggsave(paste0(pca_figure_root, 'supp_figure_', figure_index[pop_name], '_aou_',pop_name, '_within_pop_nofilt_pc5_6.png'), p4, limitsize = FALSE)
  p_centroid1 = pop_centroid(pop_dist, cutpoint1, cutpoint1)
  ggsave(paste0(pca_figure_root, 'supp_figure_', figure_index[pop_name], '_aou_',pop_name, '_within_pop_centroid_filt.png'), p_centroid1$p, height=7, width=7, limitsize = FALSE)
  p6 <- plot_pca_density(subset(pop_dist, centroid_dist < cutpoint1), 'PC1', 'PC2')
  ggsave(paste0(pca_figure_root, 'supp_figure_', figure_index[pop_name], '_aou_',pop_name, '_within_pop_filt_pc1_2.png'), p6, limitsize = FALSE)
  p7 <- plot_pca_density(subset(pop_dist, centroid_dist < cutpoint1), 'PC3', 'PC4')
  ggsave(paste0(pca_figure_root, 'supp_figure_', figure_index[pop_name], '_aou_',pop_name, '_within_pop_filt_pc3_4.png'), p7, limitsize = FALSE)
  p8 <- plot_pca_density(subset(pop_dist, centroid_dist < cutpoint1), 'PC5', 'PC6')
  ggsave(paste0(pca_figure_root, 'supp_figure_', figure_index[pop_name], '_aou_',pop_name, '_within_pop_filt_pc5_6.png'), p8, limitsize = FALSE)
  my_plot=plot_grid(p_centroid0$p, p2, p3, p4, p_centroid1$p, p6, p7, p8, nrow=2)
  save_plot(paste0(pca_figure_root, 'supp_figure_', figure_index[pop_name],'_aou_',pop_name, '_within_pop.png'), my_plot, base_height=10, base_width = 18, limitsize = FALSE)
  return(p_centroid1$pop_cut)
}

main <- function() {
  if (Sys.getenv('AOU_PCA_BATCH_WORKER') != '1') {
    stop('Launch with supp_figure_4_to_9_pca.py; do not load participant data locally.')
  }
  args <- commandArgs(trailingOnly=TRUE)
  if (length(args) != 3L) stop('Expected ancestry, worker input path, and worker output directory.')
  ancestry <- tolower(args[[1]])
  if (!ancestry %in% names(figure_index)) stop('Unknown ancestry.')
  output_dir <- args[[3]]
  dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
  pca_figure_root <<- paste0(output_dir, '/')

  # Read only the columns used by the original plots; preserve IDs as strings.
  column_types <- do.call(readr::cols, c(
    list(.default=readr::col_skip(), s=readr::col_character()),
    setNames(rep(list(readr::col_double()), 10), paste0('PC', 1:10))
  ))
  scores <- suppressWarnings(readr::read_delim(
    args[[2]], delim='\t', col_types=column_types,
    show_col_types=FALSE, progress=FALSE
  ))
  if (nrow(readr::problems(scores)) > 0L) stop('PCA input contains parsing errors.')
  if (!all(c('s', paste0('PC', 1:10)) %in% names(scores))) stop('Missing PCA columns.')
  scores <- scores %>%
    dplyr::filter(!is.na(PC1)) %>%
    dplyr::mutate(ancestry=toupper(ancestry), s=as.character(s))

  num_ellipses <- c(afr=3, amr=3, eas=3, eur=5, mid=5, sas=3)
  cutpoint0 <- c(afr=100, amr=100, eas=100, eur=100, mid=1000, sas=100)
  cutpoint1 <- c(afr=10, amr=7.5, eas=8.5, eur=26, mid=6, sas=6)
  selected <- save_filt_plots(
    ancestry, pop_ellipse(as.data.frame(scores), num_ellipses[[ancestry]]),
    cutpoint0[[ancestry]], cutpoint1[[ancestry]]
  )
  readr::write_tsv(dplyr::select(selected, s), file.path(output_dir, 'selected.tsv'))
  message(toupper(ancestry), ': input=', nrow(scores), ', selected=', nrow(selected))
}

main()
"""


def cloud_path(value):
    if not value.startswith('gs://') or not value[5:].split('/')[0]:
        raise argparse.ArgumentTypeError('Use a gs://bucket/path URI.')
    return value.rstrip('/')


def plot_names(ancestry):
    names = []
    for state in ('nofilt', 'filt'):
        names.append(f'supp_figure_{FIGURES[ancestry]}_aou_{ancestry}_within_pop_centroid_{state}.png')
        names.extend(f'supp_figure_{FIGURES[ancestry]}_aou_{ancestry}_within_pop_{state}_pc{pair}.png'
                     for pair in ('1_2', '3_4', '5_6'))
    names.append(f'supp_figure_{FIGURES[ancestry]}_aou_{ancestry}_within_pop.png')
    return names


def build_jobs(batch, args):
    script_b64 = base64.b64encode(R_SCRIPT.encode('utf-8')).decode('ascii')
    selections = {}
    for ancestry in ANCESTRIES:
        scores = batch.read_input(f'{args.input_root}/pca_{ancestry.upper()}_scores_full.txt.bgz')
        job = batch.new_job(name=f'PCA plots {ancestry.upper()}')
        job.image(args.image)
        job.cpu(2)
        job.memory('16Gi')
        job.storage('20Gi')
        job.env('AOU_PCA_BATCH_WORKER', '1')
        job.command(
            'set -euo pipefail\n'
            'mkdir -p plots\n'
            f'printf %s {shlex.quote(script_b64)} | base64 --decode > worker.R\n'
            f'Rscript --vanilla worker.R {ancestry} '
            f'{shlex.quote(str(scores))} plots\n'
            f'mv plots/selected.tsv {job.selected}'
        )
        selections[ancestry] = job.selected
        batch.write_output(job.selected, f'{args.samples_root}/aou_{ancestry}_centroid_pruned.tsv')
        for i, name in enumerate(plot_names(ancestry)):
            output = job[f'plot_{i}']
            job.command(f'mv plots/{name} {output}')
            batch.write_output(output, f'{args.figures_root}/{name}')

    combined = batch.new_job(name='Combine PCA selected IDs')
    combined.image(args.image)
    combined.cpu(1)
    combined.memory('2Gi')
    combined.storage('5Gi')
    # Preserve the original combined-file order; IDs stay inside cloud workers.
    inputs = ' '.join(str(selections[a]) for a in ('sas', 'afr', 'eas', 'amr', 'mid', 'eur'))
    combined.command(
        "set -euo pipefail\n"
        f"awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {inputs} > {combined.selected}"
    )
    batch.write_output(combined.selected, f'{args.samples_root}/aou_pops_centroid_pruned.tsv')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-root', type=cloud_path, default=INPUT_ROOT)
    parser.add_argument('--figures-root', type=cloud_path, default=f'{OUTPUT_ROOT}/figures')
    parser.add_argument('--samples-root', type=cloud_path, default=f'{OUTPUT_ROOT}/samples')
    parser.add_argument('--image', default=IMAGE,
                        help='R image with ggplot2, dplyr, readr, RColorBrewer, cowplot, hexbin.')
    args = parser.parse_args()

    import hailtop.batch as hb

    backend = hb.ServiceBackend()
    try:
        batch = hb.Batch(name='AoU supplementary PCA figures 4-9', backend=backend)
        build_jobs(batch, args)
        result = batch.run(wait=True, disable_progress_bar=False)
        if result.status()['state'] != 'success':
            raise RuntimeError('PCA Batch failed; cloud outputs may be incomplete.')
    finally:
        backend.close()


if __name__ == '__main__':
    main()
