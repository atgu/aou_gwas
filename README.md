# All-by-All AoU

> [!NOTE]
> This repository contains the production analysis and figure-generation code,
> which requires adaptation for use in the *All of Us* Researcher Workbench.
> Workbench tutorials are available, and a dedicated single-phenotype GWAS and
> RVAS pipeline is forthcoming.

For more information, see the [preprint and its supplementary materials](https://www.medrxiv.org/content/10.64898/2026.05.08.26350964v1).

## Results and access

The [All by All browser](https://allbyall.researchallofus.org/) provides full summary
statistics, interactive Manhattan/QQ/PheWAS plots, and linked gene, variant, and
phenotype views. Features include gene symbol/Ensembl searches, transcript
annotations, filters, and Focused/Side-by-side views. Minor-allele counts are
reported separately for cases and controls, or as totals for continuous traits;
weighted Stouffer statistics are distinguished from effect estimates.

The Workbench tables require Controlled Tier access. See the [official overview](https://support.researchallofus.org/hc/en-us/articles/27049847988884-Overview-of-the-All-by-All-tables-available-on-the-All-of-Us-Researcher-Workbench) for the project description, data access instructions, release updates, and known issues.

## Resources and tutorials

| Step | Implementation |
| --- | --- |
| Phenotype construction | [Workbench tutorial][tutorial] |
| Genotype and mask selection | Workbench pipeline: coming soon |
| Association testing | Workbench pipeline: coming soon |
| Meta-analysis | [Cross-ancestry meta-analysis](v8/pipeline/saige_aou_v8.py) (`--create-meta-analysis-ht`) |
| Output formatting | [Workbench tutorial][tutorial] |

## Code and dependencies

Individual-level data and production intermediate files are excluded from this repository. Resource definitions and environment-specific paths are provided in [resources.py](utils/resources.py) and individual scripts.

[v8/pipeline/](v8/pipeline/) contains association and meta-analysis code;
[v8/results/](v8/results/) contains result processing;
[v8/figure_prep/](v8/figure_prep/) and [v8/figures/](v8/figures/) contain figure preparation and plotting.

[requirements.txt](requirements.txt) lists Python dependencies, not a complete
production environment. R packages, command-line tools, and container requirements
are specified in [R/constants.R](R/constants.R) and individual scripts.

Methods: [SAIGE](https://doi.org/10.1038/s41588-018-0184-y),
[SAIGE-GENE](https://doi.org/10.1038/s41588-020-0621-6),
[SAIGE-GENE+](https://doi.org/10.1038/s41588-022-01178-w).
License: [MIT](LICENSE).

[tutorial]: https://workbench.verily.com/workspaces/all-of-us-tutorial-workspace-all-by-all-v8
