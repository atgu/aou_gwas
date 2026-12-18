# All-by-All AoU

> [!CAUTION]
> The production scripts in this repository are **NOT directly applicable to
> All of Us Researcher Workbench users** and cannot be run there as provided.
> Users must implement or adapt the analysis in their own authorized
> workspace in the All of Us workbench.

For more information, see the [preprint and its supplementary materials](https://www.medrxiv.org/content/10.64898/2026.05.08.26350964v1).

Production code for the *All-by-All AoU* genome-wide and rare-variant
association analyses, with downstream meta-analysis and manuscript figures.

For an overall description of the project, available results, and data formats,
see the [official All by All overview](https://support.researchallofus.org/hc/en-us/articles/27049847988884-Overview-of-the-All-by-All-tables-available-on-the-All-of-Us-Researcher-Workbench).

## Summary statistics and interactive browser

Full summary statistics are available through the
[All by All browser](https://allbyall.researchallofus.org/).
Interactive Manhattan, quantile–quantile, and phenome-wide association plots
support exploration of genome-wide and phenome-wide association patterns.
Clickable plot points and table rows link to gene-, variant-, and
phenotype-specific views.

Phenotype-level burden results are searchable by gene symbol or Ensembl gene
identifier; stable Ensembl identifiers are displayed for genes lacking symbols.
Case and control minor-allele counts are reported separately for binary
phenotypes, and total minor-allele counts are reported for continuous phenotypes
across relevant displays and downloadable results. Transcript-aware annotations
support examination of variants within selected genes. Weighted Stouffer
statistics are distinguished from effect estimates.

Interactive filters, sortable tables, and tooltips support targeted exploration.
The default **Focused** mode provides a single-page view; **Side-by-side** mode
allows simultaneous exploration of complementary results.

## GitHub code and the Researcher Workbench

This repository records the authors' production implementation. Its paths,
cloud projects, container images, and intermediate files refer to the authors'
analysis environment. Cloning the repository does not provide that environment
or access to its inputs. Users must implement or adapt the analysis in their authorized All of Us
Researcher Workbench workspace.

Researcher Workbench resources:

- [Phenotype curation and results analysis tutorial](https://workbench.verily.com/workspaces/all-of-us-tutorial-workspace-all-by-all-v8).
- Single-phenotype GWAS and RVAS pipeline: **Coming in early 2027**.

The planned single-phenotype pipeline will be hosted in the Workbench and will
not be included in this repository.

The Workbench tables require Controlled Tier access. See the [official overview](https://support.researchallofus.org/hc/en-us/articles/27049847988884-Overview-of-the-All-by-All-tables-available-on-the-All-of-Us-Researcher-Workbench) for data access instructions, release updates, and known issues.

## Repository layout

| Directory | Contents |
| --- | --- |
| [v8/data_prep/](v8/data_prep/) | Cohort, phenotype, genotype, and annotation preparation |
| [v8/vep/](v8/vep/) | Variant annotation |
| [v8/pipeline/](v8/pipeline/) | Association testing and meta-analysis |
| [v8/results/](v8/results/) | Result processing, QC, and plotting |
| [v8/analysis/](v8/analysis/) | Follow-up analyses |
| [v8/figure_prep/](v8/figure_prep/) | Figure-input exports, summaries, labels, and comparison tables |
| [v8/figures/](v8/figures/) | Manuscript figures |
| [R/](R/) and [utils/](utils/) | Shared analysis and plotting code |
| [scripts/](scripts/) | Earlier v7/pilot scripts; use v8 code for the v8 analyses |

## Production analyses

The production code covers phenotype and cohort preparation, genotype and
annotation-mask selection, association testing across phenotypes, meta-analysis,
and aggregate result processing for manuscript figures.

The association methods are described in the
[SAIGE paper](https://doi.org/10.1038/s41588-018-0184-y),
[SAIGE-GENE paper](https://doi.org/10.1038/s41588-020-0621-6), and
[SAIGE-GENE+ paper](https://doi.org/10.1038/s41588-022-01178-w).

## Software dependencies

The Python dependencies are listed in [requirements.txt](requirements.txt).
They are not a complete environment lock: Hail currently has a lower bound
(`hail>=0.2.135`), and several packages have no version constraint.

R plotting dependencies are imported in [R/constants.R](R/constants.R) and in
individual scripts.

## License

[MIT](LICENSE).
