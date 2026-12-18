#!/usr/bin/env python3

__author__ = "Wenhan Lu"

import hail as hl
import hailtop.batch as hb
import argparse
import pandas as pd
import pickle
import hailtop.fs as hfs
import logging
from typing import List
from tqdm import tqdm
import sys
from pathlib import Path
import shlex
import math

TRANCHE = "v8"
MY_BUCKET = 'gs://aou_wlu'
ANALYSIS_BUCKET = "gs://aou_analysis/v8"
RESULT_BUCKET = "gs://aou_results/414k"
DATA_PATH = f'{ANALYSIS_BUCKET}/data'
TMP_BUCKET = 'gs://aou_tmp/v8'
BINARY_CATEGORIES = ['r_drug', 'pfhh_survey', 'mcc2_phecode', 'mcc2_phecodex', 'mhwb_survey']
QUANTITATIVE_CATEGORIES = ['physical_measurement', 'lab_measurement']


def read_pickle_dict(dict_path: str):
    dict = pd.read_pickle(dict_path)
    return dict


def write_pickle_dict(output: str, lst: list):
    with hfs.open(output, "wb") as f:
        pickle.dump(lst, f)
    f.close()


def copy_files(original_path, target_path):
    """Copy files from requester-pays bucket to non-requester-pays bucket"""
    hl.init(
        gcs_requester_pays_configuration='aou-neale-gwas'
    )
    hl.hadoop_copy(original_path, target_path)


def add_liftover_rg37_to_rg38_ht(ht: hl.Table):
    """
    Add liftover to Hail Table from rg37 to rg38
    :param Table ht: Hail Table to add liftover on
    :return: Hail Table
    :rtype: hl.Table
    """
    rg37 = hl.get_reference("GRCh37")
    rg38 = hl.get_reference("GRCh38")
    if not rg37.has_liftover("GRCh38"):
        rg37.add_liftover(
            "gs://hail-common/references/grch37_to_grch38.over.chain.gz", rg38
        )
    ht = ht.annotate(new_locus=hl.liftover(ht.locus, "GRCh38"))
    ht = ht.filter(hl.is_defined(ht.new_locus))
    ht = ht.key_by(locus=ht.new_locus, alleles=ht.alleles)
    ht = ht.drop('new_locus')
    return ht


def produce_assoc_file_plink_ld_clump(gwas_path, pheno, ancestry, output_path,
                                      p1=5e-8, p2=5e-8, chromosomes=None, overwrite=False):
    """Rebuild unclumped significant candidates; write completion manifest last."""
    import csv
    from uuid import uuid4
    import hail as hl
    import hailtop.fs as hfs
    hl.init(default_reference='GRCh38', tmp_dir='gs://aou_tmp/v8', quiet=True)
    chroms = chromosomes or [str(i) for i in range(1, 23)] + ['X', 'Y']
    tables = []
    for path in (gwas_path, gwas_path.replace('genome_variant_results.ht', 'exome_variant_results.ht')):
        ht = hl.read_table(path)
        case_field = 'N_cases' if ancestry.upper() == 'META' else 'n_cases'
        ht = ht.filter(hl.is_defined(ht.Pvalue) & (ht.AF_Allele2 > 0.001) &
                       (ht.AF_Allele2 * ht[case_field] >= 5))
        # Select the same schema before union; no BETA/SE or unrelated fields needed.
        # Preserve textual tiny P values when the source provides them.
        ht = ht.select(P=hl.str(ht.Pvalue))
        ht = ht.filter((hl.float64(ht.P) >= 0) & (hl.float64(ht.P) <= p2))
        tables.append(ht)
    # Preserve the original union/distinct logic, then materialize only candidates once.
    gwas = tables[0].union(tables[1]).distinct()
    gwas = gwas.annotate(SNP=hl.variant_str(gwas.locus, gwas.alleles))
    # Hail persist()/unpersist() uses a temporary checkpoint and deletes it on
    # unpersist in this version. Use an explicit retained checkpoint instead.
    # Unique paths protect prior attempts, including incomplete checkpoints.
    candidate_checkpoint = (f'{output_path}/_candidate_checkpoints/'
                            f'{ancestry}_{pheno}.{uuid4().hex}.ht')
    gwas = gwas.checkpoint(candidate_checkpoint, overwrite=False)
    print(f'Retained candidate checkpoint: {candidate_checkpoint}')
    manifest_rows = []
    for chrom in chroms:
        sub = gwas.filter(gwas.locus.contig == f'chr{chrom}')
        counts = sub.aggregate(hl.struct(candidates=hl.agg.count(),
                                        leads=hl.agg.count_where(hl.float64(sub.P) <= p1),
                                        zero_p=hl.agg.count_where(hl.float64(sub.P.split('[eE]')[0]) == 0)))
        path = f'{output_path}/{ancestry}_{pheno}_chr{chrom}.assoc'
        if overwrite or not hfs.exists(path):
            # Export a header-only file for empty chromosomes: missing is not zero hits.
            sub.key_by('SNP').select('P').export(path)
        manifest_rows.append(dict(chromosome=chrom, assoc_path=path,
                                  n_candidates=counts.candidates, n_leads=counts.leads,
                                  n_zero_p=counts.zero_p, p1=p1, p2=p2))
    with hfs.open(f'{output_path}/{ancestry}_{pheno}.prep.tsv', 'w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(manifest_rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(manifest_rows)
    print(f'{ancestry}/{pheno}: prepared {sum(r["n_leads"] for r in manifest_rows)} '
          f'unclumped candidates at p1; {sum(r["n_zero_p"] for r in manifest_rows)} have P=0.')


def preparation_paths(root, ancestry, phenotype, chromosomes):
    folder = f"{root.rstrip('/')}/{ancestry}/assoc_files"
    return ([f'{folder}/{ancestry}_{phenotype}_chr{chrom}.assoc' for chrom in chromosomes] +
            [f'{folder}/{ancestry}_{phenotype}.prep.tsv'])


def build_clumped_index(records):
    """Index existing hits without treating pruned leads as original candidates."""
    index = {}
    for ancestry, phenotype, chromosome in records:
        ancestry, phenotype, chromosome = str(ancestry).upper(), str(phenotype), str(chromosome)
        chromosome = chromosome.removeprefix('chr')
        chromosome = {'23': 'X', '24': 'Y'}.get(chromosome, chromosome)
        if phenotype.startswith('random') or phenotype in ('PP_928.1', 'PP_932.11'):
            continue
        if ancestry not in ('AFR','AMR','EAS','EUR','MID','SAS','META'):
            raise ValueError(f'Unexpected ancestry in clumped index: {ancestry}')
        if chromosome not in {str(i) for i in range(1,23)} | {'X','Y'}:
            raise ValueError(f'Unexpected chromosome in clumped index: {chromosome}')
        index.setdefault(ancestry, {}).setdefault(phenotype, set()).add(chromosome)
    return index


def load_clumped_index(path):
    ht = hl.read_table(path)
    fields = set(ht.row.dtype.fields)
    ancestry = next((field for field in ('ancestry','POP','pop') if field in fields), None)
    phenotype = next((field for field in ('Phenotype','phenoname') if field in fields), None)
    if not ancestry or not phenotype:
        raise ValueError(f'Clumped index requires ancestry and phenotype fields; found {sorted(fields)}')
    if 'chromosome' in fields:
        chrom = hl.str(ht.chromosome)
    elif 'CHR' in fields:
        chrom = hl.str(ht.CHR)
    elif 'locus' in fields:
        chrom = ht.locus.contig
    elif 'SNP' in fields:
        chrom = ht.SNP.split(':')[0]
    else:
        raise ValueError('Clumped index requires chromosome, CHR, locus, or SNP.')
    # Aggregate only distinct trait/chromosome identities, not millions of lead rows.
    records = ht.aggregate(hl.agg.collect_as_set(hl.tuple([
        hl.str(ht[ancestry]), hl.str(ht[phenotype]), chrom])))
    return build_clumped_index(records)


def association_input_path(root, ancestry, phenotype, chromosome):
    return f"{root.rstrip('/')}/{ancestry}/assoc_files/{ancestry}_{phenotype}_chr{chromosome}.assoc"


def preflight_scoped_dynamic_inputs(args, exists):
    """Validate an explicitly scoped pilot before creating a service backend."""
    if args.clump_method != 'finngen' or args.skip_clumping:
        return
    if not all((args.ancestries, args.phenotypes, args.chromosomes)):
        return
    missing = []
    for ancestry in args.ancestries.split(','):
        for phenotype in args.phenotypes.split(','):
            for chromosome in args.chromosomes.split(','):
                path = association_input_path(args.assoc_input_path, ancestry.upper(), phenotype, chromosome)
                if not exists(path):
                    missing.append(path)
    if missing:
        raise FileNotFoundError(
            'Original association input missing; no batch was submitted. This does not establish '
            'that there are no significant signals. Expected:\n' + '\n'.join(missing) +
            '\nLocate the original assoc_files or regenerate them from the GWAS results. '
            'Run --prepare-assoc-only to rebuild candidates; use --assoc-input-path for a different root. Do not substitute clumped lead files.'
        )


def submit_nonempty_batch(batch):
    """Do not contact the submission endpoint when every job was skipped."""
    if not batch.select_jobs('.*'):
        print('No jobs to submit (no eligible inputs, all outputs complete, or stages skipped).')
        return False
    batch.run()
    return True


def job_limit_reached(batch, limit):
    return limit is not None and len(batch.select_jobs('.*')) >= limit


def main(args):
    dynamic = args.clump_method == 'finngen'
    if args.prepare_assoc_only:
        args.skip_clumping = args.skip_data_prep = args.skip_merge = True
        args.skip_pheno_prep = False
    max_jobs = getattr(args, 'max_jobs', None)
    if max_jobs is not None and (max_jobs < 1 or not (args.skip_data_prep and args.skip_merge)):
        raise ValueError('--max-jobs requires a positive limit and --skip-data-prep --skip-merge (set automatically by --prepare-assoc-only).')
    if dynamic and args.dataproc and not args.skip_clumping:
        raise ValueError('FinnGen mode submits Hail Batch jobs; do not combine with --dataproc.')
    if dynamic and not args.skip_clumping and not (args.skip_data_prep and args.skip_merge and args.skip_pheno_prep):
        raise ValueError('First run --prepare-assoc-only; then clump with --skip-data-prep --skip-merge --skip-pheno-prep.')
    if (not (0 < args.clump_p1 <= args.clump_p2 < 1) or args.clump_kb <= 0
            or not math.isfinite(args.dynamic_chisq) or args.dynamic_chisq <= 0):
        raise ValueError('Require 0 < p1 <= p2 < 1, positive kb and dynamic chisq.')
    if args.dynamic_zero_p_floor is not None and not (0 < args.dynamic_zero_p_floor <= args.clump_p1):
        raise ValueError('--dynamic-zero-p-floor must be > 0 and <= clump-p1.')
    original_root = 'gs://aou_wlu/v8_analysis/clumped_results'
    result_root = (args.output_path or (original_root + '_finngen' if dynamic else original_root)).rstrip('/')
    if dynamic and result_root in (original_root, args.assoc_input_path.rstrip('/')):
        raise ValueError('Use a separate --output-path for dynamic results; preserve fixed-r2 checkpoints.')
    worker_code = (Path(__file__).resolve().parents[1] / 'figure_prep' / 'gwas_clumping.R').read_text() if dynamic else None
    chromosomes = set(args.chromosomes.split(',')) if args.chromosomes else None
    if chromosomes and not chromosomes <= {str(i) for i in range(1, 23)} | {'X', 'Y'}:
        raise ValueError('--chromosomes must contain 1..22,X,Y without chr prefixes.')
    preflight_scoped_dynamic_inputs(args, hfs.exists)
    logging.basicConfig(
        format="%(levelname)s (%(name)s %(lineno)s): %(message)s",
        level="INFO",
        filename="gwas_clumping.log",
    )
    logger = logging.getLogger("AoU_GWAS_Clumping")
    logger.setLevel(logging.INFO)

    backend = hb.ServiceBackend(
        billing_project=args.billing_project,
        remote_tmpdir=args.tmp_bucket
    )
    b = hb.Batch(
        name='AoU GWAS Clumping V8',
        backend=backend,
    )

    # The pruned table selects trait/chromosome scope only; candidate variants
    # are still rebuilt from the original genome + exome association tables.
    clumped_index = load_clumped_index(args.clumped_index) if args.clumped_index else None
    phenos_to_run_by_ancestry = ({anc.lower(): sorted(traits) for anc, traits in clumped_index.items()}
                                if clumped_index is not None else read_pickle_dict(
                                    f'{DATA_PATH}/phenotype/summary/pheno_by_ancestry_dict_both.dict'))


    # Loop through ancestries
    ancestries = args.ancestries.split(',') if args.ancestries else ['AFR', 'AMR', 'EAS', 'EUR', 'MID', 'SAS', 'META']
    
    for anc in ancestries:
        if job_limit_reached(b, max_jobs):
            break
        anc = anc.upper()
        print(f'--- Processing ancestry: {anc}---')
        
        # Use 'ALL' for META ancestry, otherwise use the ancestry code
        plink_ancestry = 'ALL' if anc == 'META' else anc
        output_prefix = f'{result_root}/{anc}'
        
        copy_plink_jobs = {}
        filter_plink_jobs = {}
        if not args.skip_data_prep:
            # Step 1: Create sample keep file for this ancestry
            fid_iid_job = None
            if not hfs.exists(f"gs://aou_wlu/v8_analysis/ACAF_plink/{plink_ancestry}.samples"):
                fid_iid_job = b.new_job(name=f"Make keep file for {anc}")
                fid_iid_job.declare_resource_group(ofile={"keep": "samples_to_keep.txt"})
                
                if anc == 'META':
                    # For META, concatenate sample IDs from all six ancestry groups
                    ancestry_groups = ['AFR', 'AMR', 'EAS', 'EUR', 'MID', 'SAS']
                    sample_files = [b.read_input(f"gs://aou_analysis/v8/data/utils/grm/{anc_group}_grm_plink.samples") 
                                    for anc_group in ancestry_groups]
                    
                    # Concatenate all sample files
                    cat_command = f"cat {' '.join([str(f) for f in sample_files])}"
                    fid_iid_job.command(f"""
                        {cat_command} | awk '{{print 0, $1}}' > {fid_iid_job.ofile['keep']}
                    """)
                else:
                    # For other ancestries, use the ancestry-specific sample file
                    iid_list_gcs = f"gs://aou_analysis/v8/data/utils/grm/{plink_ancestry}_grm_plink.samples"
                    iid_list = b.read_input(iid_list_gcs)
                    fid_iid_job.command(f"""
                        awk '{{print 0, $1}}' {iid_list} > {fid_iid_job.ofile['keep']}
                    """)
                
                b.write_output(fid_iid_job.ofile['keep'], f"gs://aou_wlu/v8_analysis/ACAF_plink/{plink_ancestry}.samples")
            
            # Step 2: Copy and filter chromosome-specific PLINK files from requester-pays bucket
            for chrom in range(1, 25):
                chrom = 'X' if chrom == 23 else chrom
                chrom = 'Y' if chrom == 24 else chrom
                if args.test:
                    chrom = 22
                if hfs.exists(f'gs://aou_wlu/v8_analysis/combined_plink/{plink_ancestry}_merged.chr{chrom}.bed'):
                    continue
                # Copy chromosome PLINK files
                copy_plink_job = None
                if not hfs.exists(f"gs://aou_wlu/v8_analysis/ACAF_plink/ACAF.chr{chrom}.bed"):
                    copy_plink_job = b.new_python_job(name=f"Copy ACAF PLINK chr{chrom}")
                    copy_plink_job.call(copy_files, 
                        f"gs://fc-aou-datasets-controlled/v8/wgs/short_read/snpindel/acaf_threshold/plink_bed/chr{chrom}.bed", 
                        f"gs://aou_wlu/v8_analysis/ACAF_plink/ACAF.chr{chrom}.bed")
                    copy_plink_job.call(copy_files, 
                        f"gs://fc-aou-datasets-controlled/v8/wgs/short_read/snpindel/acaf_threshold/plink_bed/chr{chrom}.bim", 
                        f"gs://aou_wlu/v8_analysis/ACAF_plink/ACAF.chr{chrom}.bim")
                    copy_plink_job.call(copy_files, 
                        f"gs://fc-aou-datasets-controlled/v8/wgs/short_read/snpindel/acaf_threshold/plink_bed/chr{chrom}.fam", 
                        f"gs://aou_wlu/v8_analysis/ACAF_plink/ACAF.chr{chrom}.fam")
                    copy_plink_jobs[chrom] = copy_plink_job
                
                # Filter chromosome PLINK files to this ancestry
                filter_plink_job = None
                if not hfs.exists(f"gs://aou_wlu/v8_analysis/ACAF_plink/{plink_ancestry}_filtered.chr{chrom}.bed"):
                    plink_prefix = f"gs://aou_wlu/v8_analysis/ACAF_plink/ACAF.chr{chrom}"
                    
                    filter_plink_job = b.new_job(name=f"Filter chr{chrom} PLINK to {anc}")
                    if fid_iid_job is not None:
                        filter_plink_job.depends_on(fid_iid_job)
                    if chrom in copy_plink_jobs:
                        filter_plink_job.depends_on(copy_plink_jobs[chrom])
                    fid_iid_file = b.read_input(f"gs://aou_wlu/v8_analysis/ACAF_plink/{plink_ancestry}.samples")
                    storage = '2000G' if chrom == 1 or chrom == 2 else '1000G'
                    if anc=='EUR' and chrom in [3, 4, 5, 6, 7, 8]:
                        storage = '2000G'
                    if anc=='META' and chrom in [3, 4, 5, 6, 7, 8, 9, 10, 11, 12]:
                        storage = '2000G'
                    filter_plink_job.storage(storage)
                    filter_plink_job._machine_type = "n1-highmem-16"
                    filter_plink_job.declare_resource_group(ofile={"bed": "filtered.bed", "bim": "filtered.bim", "fam": "filtered.fam"})
                    filter_plink_job.image('us-central1-docker.pkg.dev/aou-neale-gwas/saige/saige_google_plink:0.4')
                    filter_plink_job.command(f"gcloud storage cp {plink_prefix}.bed /io/original.bed")
                    filter_plink_job.command(f"gcloud storage cp {plink_prefix}.bim /io/original.bim")
                    filter_plink_job.command(f"gcloud storage cp {plink_prefix}.fam /io/original.fam")
                    filter_plink_job.command(f"""
                        cd /io
                        plink2 --bfile original \\
                            --keep {fid_iid_file} \\
                            --make-bed \\
                            --out /io/filtered
                    """)
                    filter_plink_job.command('ls')
                    filter_plink_job.command(f'mv /io/filtered.bed {filter_plink_job.ofile["bed"]}')
                    filter_plink_job.command(f'mv /io/filtered.bim {filter_plink_job.ofile["bim"]}')
                    filter_plink_job.command(f'mv /io/filtered.fam {filter_plink_job.ofile["fam"]}')
                    b.write_output(filter_plink_job.ofile['bed'], f"gs://aou_wlu/v8_analysis/ACAF_plink/{plink_ancestry}_filtered.chr{chrom}.bed")
                    b.write_output(filter_plink_job.ofile['bim'], f"gs://aou_wlu/v8_analysis/ACAF_plink/{plink_ancestry}_filtered.chr{chrom}.bim")
                    b.write_output(filter_plink_job.ofile['fam'], f"gs://aou_wlu/v8_analysis/ACAF_plink/{plink_ancestry}_filtered.chr{chrom}.fam")
                    filter_plink_jobs[chrom] = filter_plink_job
                
                if args.test:
                    break
        
        # Step 3: Merge ACAF and exome PLINK files per chromosome for this ancestry
        merge_acaf_exome_jobs = {}
        if not args.skip_merge:
            for chrom in range(1, 25):
                chrom_str = 'X' if chrom == 23 else ('Y' if chrom == 24 else str(chrom))
                if args.test:
                    chrom_str = '22'
                
                merge_job = None
                output_path = f"gs://aou_wlu/v8_analysis/combined_plink/{plink_ancestry}_merged.chr{chrom_str}.bed"
                if not hfs.exists(output_path):
                    acaf_exists = hfs.exists(f"gs://aou_wlu/v8_analysis/ACAF_plink/{plink_ancestry}_filtered.chr{chrom_str}.bed")
                    exome_exists = hfs.exists(f"gs://aou_wlu/v8_within_gene_LD/{plink_ancestry}/{plink_ancestry}_filtered.chrom{chrom_str}.bed")
                    
                    if acaf_exists and exome_exists:
                        merge_job = b.new_job(name=f"Merge ACAF+Exome chr{chrom_str} for {anc}")
                        storage = '1000G'
                        if anc == 'META':
                            if chrom in range(1,13):
                                storage = '4000G'
                            elif chrom in range(13,20):
                                storage = '2000G'
                            elif chrom == 23:
                                storage = '2000G'
                        if anc == 'EUR':
                            if chrom in range(1,3):
                                storage = '3000G'
                            elif chrom in range(3,13):
                                storage = '2000G'
                        merge_job.storage(storage)
                        merge_job._machine_type = "n1-highmem-16"
                        merge_job.image('us-central1-docker.pkg.dev/aou-neale-gwas/saige/saige_google_plink:0.5')
                        merge_job.declare_resource_group(ofile={"bed": "merged.bed", "bim": "merged.bim", "fam": "merged.fam"})
                        
                        # Depend on filter jobs if they exist
                        if chrom_str in filter_plink_jobs and filter_plink_jobs[chrom_str] is not None:
                            merge_job.depends_on(filter_plink_jobs[chrom_str])

                        if chrom == 1 and anc =='META':
                            merge_job.spot(True)
                        
                        # Copy ACAF PLINK files
                        merge_job.command(f'gsutil cp gs://aou_wlu/v8_analysis/ACAF_plink/{plink_ancestry}_filtered.chr{chrom_str}.bed acaf.bed')
                        merge_job.command(f'gsutil cp gs://aou_wlu/v8_analysis/ACAF_plink/{plink_ancestry}_filtered.chr{chrom_str}.bim acaf.bim')
                        merge_job.command(f'gsutil cp gs://aou_wlu/v8_analysis/ACAF_plink/{plink_ancestry}_filtered.chr{chrom_str}.fam acaf.fam')
                        
                        # Copy exome PLINK files
                        merge_job.command(f'gsutil cp gs://aou_wlu/v8_within_gene_LD/{plink_ancestry}/{plink_ancestry}_filtered.chrom{chrom_str}.bed exome.bed')
                        merge_job.command(f'gsutil cp gs://aou_wlu/v8_within_gene_LD/{plink_ancestry}/{plink_ancestry}_filtered.chrom{chrom_str}.bim exome.bim')
                        merge_job.command(f'gsutil cp gs://aou_wlu/v8_within_gene_LD/{plink_ancestry}/{plink_ancestry}_filtered.chrom{chrom_str}.fam exome.fam')
                        
                        # Merge with PLINK 1.9 (--bmerge is stable in PLINK 1.9)
                        merge_job.command(f"""
                            plink --bfile acaf \\
                                --bmerge exome \\
                                --make-bed \\
                                --out /io/merged_temp
                        """)
                        
                        # Remove duplicate variants (keep first occurrence) using PLINK2
                        merge_job.command(f"""
                            plink2 --bfile /io/merged_temp \\
                                --rm-dup force-first \\
                                --make-bed \\
                                --out /io/merged
                        """)
                        
                        merge_job.command(f'mv /io/merged.bed {merge_job.ofile["bed"]}')
                        merge_job.command(f'mv /io/merged.bim {merge_job.ofile["bim"]}')
                        merge_job.command(f'mv /io/merged.fam {merge_job.ofile["fam"]}')
                        
                        b.write_output(merge_job.ofile['bed'], f"gs://aou_wlu/v8_analysis/combined_plink/{plink_ancestry}_merged.chr{chrom_str}.bed")
                        b.write_output(merge_job.ofile['bim'], f"gs://aou_wlu/v8_analysis/combined_plink/{plink_ancestry}_merged.chr{chrom_str}.bim")
                        b.write_output(merge_job.ofile['fam'], f"gs://aou_wlu/v8_analysis/combined_plink/{plink_ancestry}_merged.chr{chrom_str}.fam")
                        
                        merge_acaf_exome_jobs[chrom_str] = merge_job
                
                if args.test:
                    break
        
        # Step 4: Process phenotypes for this ancestry
        phenos_to_run = phenos_to_run_by_ancestry.get(anc.lower(), [])
        if args.phenotypes:
            requested = args.phenotypes.split(',')
            unknown = set(requested) - set(phenos_to_run)
            if unknown:
                raise ValueError(f'Unknown phenotypes for {anc}: {sorted(unknown)}')
            phenos_to_run = requested
        if dynamic:
            phenos_to_run = [p for p in phenos_to_run if not p.startswith('random') and p not in ('PP_928.1', 'PP_932.11')]
        print(f'Number of phenotypes: {len(phenos_to_run)}')
        print(f'First 5 phenotypes: {phenos_to_run[0:5]}')
        pheno_prep_depend_on = None
        if not args.skip_pheno_prep:
            if not args.skip_clumping:
                raise ValueError('Run association preparation separately with --prepare-assoc-only before clumping.')
            if args.pheno_idx is not None:
                phenos_to_run = phenos_to_run[args.pheno_idx*300:(args.pheno_idx+1)*300]
            prep_chroms = sorted(chromosomes, key=lambda c: (c in ('X', 'Y'), int(c) if c.isdigit() else c)) if chromosomes else [str(i) for i in range(1,23)] + ['X','Y']
            prep_root = args.assoc_input_path if dynamic else result_root
            for pheno in tqdm(phenos_to_run):
                if job_limit_reached(b, max_jobs):
                    break
                if '_to_' in pheno:
                    continue
                trait_chroms = [c for c in prep_chroms if clumped_index is None or
                                c in clumped_index.get(anc, {}).get(pheno, set())]
                if not trait_chroms:
                    continue
                paths = preparation_paths(prep_root, anc, pheno, trait_chroms)
                if not args.overwrite and all(hfs.exists(path) for path in paths):
                    with hfs.open(paths[-1]) as handle:
                        manifest = pd.read_csv(handle, sep='\t')
                    if not ((manifest.p1 == args.clump_p1).all() and (manifest.p2 == args.clump_p2).all()):
                        raise ValueError(f'Preparation thresholds changed: {paths[-1]}. Use a new input root.')
                    print(f'Preserving completed association preparation: {anc}/{pheno}')
                    continue
                input_ht_path = f'{args.results_root.rstrip("/")}/ht_results/{anc}/phenotype_{pheno}/genome_variant_results.ht'
                exome_path = input_ht_path.replace('genome_variant_results.ht','exome_variant_results.ht')
                missing = [path for path in (input_ht_path, exome_path) if not hfs.exists(path + '/_SUCCESS')]
                if missing:
                    raise FileNotFoundError('Source GWAS table missing; batch not submitted: ' + ', '.join(missing))
                # Preparation consumes GWAS tables only. Genotype-panel validation
                # belongs to clumping; missing historical PLINK files must not block export.
                call_args = (input_ht_path, pheno, anc, f'{prep_root.rstrip("/")}/{anc}/assoc_files',
                             args.clump_p1, args.clump_p2, trait_chroms, args.overwrite)
                if args.dataproc:
                    produce_assoc_file_plink_ld_clump(*call_args)
                else:
                    j_assoc = b.new_python_job(name=f'assoc_{anc}_{pheno}')
                    j_assoc.image('hailgenetics/hail:0.2.133-py3.11')
                    j_assoc.cpu(8)
                    j_assoc.memory('32Gi')
                    j_assoc.storage('50Gi')
                    j_assoc.env('PYSPARK_SUBMIT_ARGS', '--driver-memory 24g --executor-memory 24g pyspark-shell')
                    j_assoc.call(produce_assoc_file_plink_ld_clump, *call_args)
                if args.test:
                    break

        if not args.skip_clumping:
            for pheno in tqdm(phenos_to_run):
                if job_limit_reached(b, max_jobs):
                    break
                if args.test and not args.phenotypes:
                    pheno = 'CV_401'
                if '_to_' in pheno:
                    continue
                print(f'Clumping for {anc} - {pheno}...')
                manifest = None
                if dynamic:
                    manifest_path = f'{args.assoc_input_path.rstrip("/")}/{anc}/assoc_files/{anc}_{pheno}.prep.tsv'
                    if hfs.exists(manifest_path):
                        with hfs.open(manifest_path) as handle:
                            manifest = pd.read_csv(handle, sep='\t', dtype={'chromosome': str})
                        if not ((manifest.p1 == args.clump_p1).all() and (manifest.p2 == args.clump_p2).all()):
                            raise ValueError(f'Preparation thresholds differ: {manifest_path}')
                # Create clumping jobs by chromosome
                for chrom in range(1, 25):
                    if job_limit_reached(b, max_jobs):
                        break
                    chrom_str = 'X' if chrom == 23 else ('Y' if chrom == 24 else str(chrom))
                    if chromosomes and chrom_str not in chromosomes:
                        continue
                    if clumped_index is not None and chrom_str not in clumped_index.get(anc, {}).get(pheno, set()):
                        continue
                    if manifest is not None:
                        row = manifest[manifest.chromosome == chrom_str]
                        if len(row) != 1:
                            raise ValueError(f'Preparation incomplete for {anc}/{pheno}/chr{chrom_str}; run --prepare-assoc-only.')
                        if int(row.iloc[0].n_leads) == 0:
                            continue
                        if int(row.iloc[0].n_zero_p) and args.dynamic_zero_p_floor is None:
                            raise ValueError(f'{anc}/{pheno}/chr{chrom_str} has rounded-zero P values. Supply precise nonzero P values or explicitly choose --dynamic-zero-p-floor for an approximation. No batch submitted.')
                    assoc_path = association_input_path(args.assoc_input_path if dynamic else result_root, anc, pheno, chrom_str)
                    if not hfs.exists(assoc_path):
                        if dynamic:
                            raise FileNotFoundError(f'Missing original candidates: {assoc_path}. Run --prepare-assoc-only first; no batch submitted.')
                        print(f'Association input not found; skipping: {assoc_path}')
                        continue
                    input_assoc_file = b.read_input(assoc_path)

                    output_clumped_path = f'{output_prefix}/results/phenotype_{pheno}/{anc}_{pheno}_chr{chrom_str}.clumped'
                    if all(hfs.exists(output_clumped_path.removesuffix('.clumped') + suffix) for suffix in (['.clumped', '.assignments.tsv', '.settings.tsv'] if dynamic else ['.clumped'])) and not args.overwrite:
                        if dynamic:
                            settings_path = output_clumped_path.removesuffix('.clumped') + '.settings.tsv'
                            with hfs.open(settings_path) as handle:
                                settings = pd.read_csv(handle, sep='\t').iloc[0]
                            expected = {'chisq_constant': args.dynamic_chisq, 'kb': args.clump_kb,
                                        'p1': args.clump_p1, 'p2': args.clump_p2}
                            same_floor = (pd.isna(settings['zero_p_floor']) if args.dynamic_zero_p_floor is None
                                          else settings['zero_p_floor'] == args.dynamic_zero_p_floor)
                            if not same_floor or any(settings[k] != value for k, value in expected.items()):
                                raise ValueError(f'Existing dynamic settings differ: {settings_path}. Use a new --output-path.')
                        print(f'Clumped results already exist for {anc} - {pheno} - chr{chrom_str}, skipping...')
                        continue 
                    
                    if dynamic:
                        ld_prefix = f'gs://aou_wlu/v8_analysis/combined_plink/{plink_ancestry}_merged.chr{chrom_str}'
                        missing_ld = [ld_prefix + '.' + ext for ext in ('bed', 'bim', 'fam')
                                      if not hfs.exists(ld_prefix + '.' + ext)]
                        if missing_ld:
                            raise FileNotFoundError('LD panel missing; no batch submitted: ' + ', '.join(missing_ld))
                    j_clump = b.new_job(name=f'clump_{anc}_{pheno}_chr{chrom_str}')

                    # Use regular machines by default (cheapest), only highmem for largest files
                    # j_clump.memory('39GiB')
                    if anc in ['EUR']:
                        if chrom in [1, 2, 3, 4]:
                            j_clump.storage('800Gi')
                        else:
                            j_clump.storage('500Gi')
                    if anc in ['META']:
                        if chrom in [1, 2]:
                            j_clump.storage('1200Gi')
                            j_clump._machine_type = 'n1-highmem-8'  # Only large META files need highmem
                        elif chrom in [3, 4, 5, 6]:
                            j_clump.storage('1000Gi')
                            j_clump._machine_type = 'n1-highmem-8'  # Only large META files need highmem
                        elif chrom in [7, 8, 9, 10, 11, 12, 16, 17]:
                            j_clump.storage('800Gi')
                        else:
                            j_clump.storage('500Gi')
                    if anc in ['AFR', 'AMR']:
                        j_clump.storage('300Gi')
                    if anc in ['EAS', 'MID', 'SAS']:
                        j_clump.storage('50Gi')
                    # j_clump.image('us-docker.pkg.dev/ukbb-diversepops-neale/pan-ukbb-docker-repo/nbaya_plink:0.1')
                    j_clump.image('us-central1-docker.pkg.dev/aou-neale-gwas/saige/saige_google_plink:0.5')
                    if pheno_prep_depend_on is not None:
                        j_clump.depends_on(pheno_prep_depend_on)
                    
                    # Depend on merge job if it exists, otherwise on filter job
                    if chrom_str in merge_acaf_exome_jobs and merge_acaf_exome_jobs[chrom_str] is not None:
                        j_clump.depends_on(merge_acaf_exome_jobs[chrom_str])
                    elif chrom_str in filter_plink_jobs and filter_plink_jobs[chrom_str] is not None:
                        j_clump.depends_on(filter_plink_jobs[chrom_str])

                    j_clump.declare_resource_group(ofile=({'clumped': '{root}.clumped', 'assignments': '{root}.assignments.tsv', 'settings': '{root}.settings.tsv'} if dynamic else {'clumped': '{root}.clumped'}))
                    work_dir = f'/io'
                    
                    j_clump.command(f'mkdir -p {work_dir}')
                    # Upload settings
                    j_clump.command('gcloud config set storage/parallel_composite_upload_enabled True')
                    j_clump.command('gcloud config set storage/parallel_composite_upload_threshold 150MiB')
                    j_clump.command('gcloud config set storage/parallel_composite_upload_component_size 64MiB')
                    # Aggressive download settings for large files (500GB-1TB)
                    j_clump.command('gcloud config set storage/sliced_object_download_threshold 150MiB')
                    j_clump.command('gcloud config set storage/sliced_object_download_max_components 128')
                    j_clump.command('gcloud config set storage/sliced_object_download_component_size 64MiB')
                    # Aggressive parallelism settings
                    j_clump.command('gcloud config set storage/process_count 16')
                    j_clump.command('gcloud config set storage/thread_count 4')

                    j_clump.command(f'gcloud storage cp '
                                    f'gs://aou_wlu/v8_analysis/combined_plink/{plink_ancestry}_merged.chr{chrom_str}.bed '
                                    f'gs://aou_wlu/v8_analysis/combined_plink/{plink_ancestry}_merged.chr{chrom_str}.bim '
                                    f'gs://aou_wlu/v8_analysis/combined_plink/{plink_ancestry}_merged.chr{chrom_str}.fam '
                                    f'{work_dir}/')

                    if dynamic:
                        j_clump.command("cat > /io/gwas_clumping.R <<'AOU_DYNAMIC_R'\n" + worker_code + "\nAOU_DYNAMIC_R")
                        worker_args = [str(input_assoc_file), f'{work_dir}/{plink_ancestry}_merged.chr{chrom_str}',
                                       str(j_clump.ofile), str(args.dynamic_chisq), str(args.clump_kb),
                                       str(args.clump_p1), str(args.clump_p2),
                                       str(args.dynamic_zero_p_floor) if args.dynamic_zero_p_floor is not None else 'none']
                        j_clump.command('Rscript /io/gwas_clumping.R --dynamic-worker ' + ' '.join(shlex.quote(x) for x in worker_args))
                    else:
                        # Run PLINK clumping with the filtered files
                        j_clump.command(
                            f'''
                            cd {work_dir}
                            plink --bfile {plink_ancestry}_merged.chr{chrom_str} \\
                            --clump {input_assoc_file} \\
                            --clump-p1 {args.clump_p1} \\
                            --clump-p2 {args.clump_p2} \\
                            --clump-r2 {args.clump_r2} \\
                            --clump-kb {args.clump_kb} \\
                            --out {j_clump.ofile}
                            ''')

                    b.write_output(j_clump.ofile, f'{output_prefix}/results/phenotype_{pheno}/{anc}_{pheno}_chr{chrom_str}') 

                    if args.test:
                        break

                if args.test:
                    break
       
            if args.test:
                break
    
        if args.test:
            break
    
    if not args.dataproc:
        submit_nonempty_batch(b)

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--billing-project",
        help="Name of the billing project",
        nargs="?",
        default='all-by-aou-fy27'
    )
    parser.add_argument(
        "--tmp-bucket",
        help="Path to the temporary bucket",
        nargs="?",
        default='gs://aou_tmp/v8'
    )
    parser.add_argument(
        "--batch-name",
        help="Name of the batch",
        nargs="?",
        default='aou_gwas_clumping_v8'
    )
    parser.add_argument(
        "--docker-image",
        nargs="?",
        help="Docker image to use",
        default='hailgenetics/hail:0.2.136-py3.11',
    )
    parser.add_argument(
        "--bfile-path",
        help="Path to ancestry-specific sample lists (for --keep files)",
        nargs="?",
        default='gs://aou_analysis/v8/data/utils/grm'
    )

    parser.add_argument(
        "--output-path",
        help="Path to the output directory",
        nargs="?",
        default=None
    )
    parser.add_argument(
        "--test",
        help="Whether to run test on a subset of the data",
        action="store_true"
    )
    parser.add_argument(
        "--overwrite",
        help="Whether to overwrite existing files",
        action="store_true"
    )
    parser.add_argument(
        "--ancestries",
        help="Comma-separated list of ancestries to process (e.g., 'EUR,AFR')",
        nargs="?",
        default=None
    )
    parser.add_argument(
        "--clump-p1",
        help="P-value threshold for index SNPs",
        type=float,
        default=5e-8
    )
    parser.add_argument(
        "--clump-p2",
        help="P-value threshold for clumped SNPs",
        type=float,
        default=5e-8
    )
    parser.add_argument(
        "--clump-r2",
        help="LD r^2 threshold for clumping",
        type=float,
        default=0.1
    )
    parser.add_argument(
        "--clump-kb",
        help="Physical distance threshold for clumping (kb)",
        type=int,
        default=500
    )
    parser.add_argument(
        "--skip-data-prep",
        help="Whether to skip data preparation steps",
        action="store_true"
    )
    parser.add_argument(
        "--skip-clumping",
        help="Whether to skip the clumping step",
        action="store_true"
    )
    parser.add_argument(
        "--skip-pheno-prep",
        help="Whether to skip phenotype preparation steps",
        action="store_true"
    )
    parser.add_argument(
        "--skip-merge",
        help="Whether to skip merging ACAF and exome PLINK files",
        action="store_true"
    )
    parser.add_argument(
        "--dataproc",
        help="Whether to run on Dataproc instead of Hail Batch",
        action="store_true"
    )
    parser.add_argument(
        '--pheno-idx',
        help='Index of the phenotype to process (for Dataproc mode)',
        type=int,
        default=None
    )
    parser.add_argument('--clumped-index', help='Existing clumped Hail Table: selects trait/chromosome scope only, never substitutes pruned leads for original candidates.')
    parser.add_argument('--prepare-assoc-only', action='store_true',
                        help='Rebuild missing original candidate files across requested traits; does not submit clumping jobs.')
    parser.add_argument('--results-root', default=RESULT_BUCKET, help='Source GWAS root containing ht_results.')
    parser.add_argument('--clump-method', choices=['fixed', 'finngen'], default='fixed',
                        help='FinnGen: per-lead r2 = dynamic_chisq / chi2(P), with no fixed-r2 cap.')
    parser.add_argument('--dynamic-chisq', type=float, default=5.0)
    parser.add_argument('--dynamic-zero-p-floor', type=float, default=None,
                        help='Explicit approximation for P=0; otherwise fail rather than invent significance. Recorded in settings.')
    parser.add_argument('--assoc-input-path', default='gs://aou_wlu/v8_analysis/clumped_results',
                        help='Existing original assoc_files root for FinnGen mode (not clumped lead files).')
    parser.add_argument('--phenotypes', help='Comma-separated phenotype IDs for a scoped run.')
    parser.add_argument('--chromosomes', help='Comma-separated chromosomes (e.g. 22 or 1,2,X).')
    parser.add_argument('--max-jobs', type=int, default=None,
                        help='Maximum new preparation/clumping jobs per invocation, across all ancestries. Completed outputs do not count.')
    args = parser.parse_args()

    main(args)

# Example usage:
# python gwas_clumping.py --test --ancestries EUR
# python gwas_clumping.py --ancestries EUR,AFR --clump-p1 5e-8 --overwrite

# FinnGen pilot (run by user; submits one Hail Batch chromosome job):
# python gwas_clumping.py --billing-project all-by-aou-fy27 --clump-method finngen --dynamic-chisq 5 --clump-kb 500 \
#   --ancestries EUR --phenotypes height --chromosomes 22 \
#   --skip-data-prep --skip-merge --skip-pheno-prep
# Results default to gs://aou_wlu/v8_analysis/clumped_results_finngen.
# Original unpruned assoc_files and ancestry-specific merged PLINK data are reused;
# META retains the existing ALL pooled LD panel (not a FinnGen Finnish LD panel).
# After reviewing pilot logs/resources, omit --phenotypes/--chromosomes for expansion.
# P=0 is rejected by default. --dynamic-zero-p-floor 1e-300 is an explicit,
# recorded approximation only; positive textual P values such as 1e-500 work exactly.
# Aggregate completed results with:
# Rscript gwas_clumping.R gs://aou_wlu/v8_analysis/clumped_results_finngen \
#   all_finngen_clumped_annotated.tsv

# If assoc_files were not retained, rebuild the missing intermediates first:
# python gwas_clumping.py --billing-project all-by-aou-fy27 --clump-method finngen \
#   --prepare-assoc-only --clumped-index gs://aou_wlu/v8_analysis/all_clumped_variant_sig_annotated.ht \
#   --assoc-input-path gs://aou_wlu/v8_analysis/finngen_clumping_inputs
# Wait for that preparation batch to finish. Use the same --clumped-index and
# --assoc-input-path in the subsequent clumping command. The index selects scope,
# never substitutes LD-pruned leads for the original significant candidates.
