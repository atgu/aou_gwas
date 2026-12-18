import argparse
import shlex
import logging
import math
import hailtop.batch as hb
import pandas as pd
import hailtop.fs as hfs
# from aou_gwas import *  # for dataproc
from utils.utils import *  # for QoB
from utils.resources import *  # for QoB
from utils.results_loading import * # for QoB
from tqdm import tqdm


############################ functions copy-pasted from else where, double check for any updates ############################

TRANCHE = "v8"
MY_BUCKET = 'gs://aou_wlu'
ANALYSIS_BUCKET = "gs://aou_analysis/v8"
DATA_PATH = f'{ANALYSIS_BUCKET}/data'
TMP_BUCKET = 'gs://aou_tmp/v8'


PILOT_PHENOTYPES = ['heart-rate-mean', '3004501', '3022192', 'DE_688.1', 'EM_247']
PILOT_PHENOTYPES = ['EM_236.1', 'CV_401.1', 'A10BJ']
# PILOT_PHENOTYPES = ['EM_202.2', '3010457', 'DE_688.1', 'EM_247', 'weight', 'CV_401', 'EM_239', '3004501', 'blood-pressure-systolic-mean', "height", "heart-rate-mean", "A10BJ", "A10BJ06", "random_0.5_continuous_1", "random_0.5_0.01_1", "random_0.5_0.5_1", "random_0.5_0.2_1", 
#                      "random_0.5_0.1_1", "random_0.5_0.001_1", "3004410_median", "3028288_median", "411", "250.2", "CV_404.1", "836786"]
# PILOT_PHENOTYPES = ['EM_202.2', 'random_0.5_continuous_3', 'random_0.5_0.01_3', '3022192']
# PILOT_PHENOTYPES = ['204.1', '189.21', '195.1', '335', 'NS_326.1', '450', '384.4', 'SO_391.7', '425.1', '260', 
#                      'EM_230.1', '361', '244.1', 'EM_200.11', 'CV_416.2', '174.1', 'RE_469', 'RE_469.2', 'CM_761.13', 'BI_170', 'EM_202', 'GI_513.2', 'EM_256.72'] + ['427.2', '174', '497', '496.2', '427.4', '585.3', '751.21', '697', '288.1', '250', '703', '531.2', '276.5', '275', '560', '280']
# PILOT_PHENOTYPES = ['3010457', 'DE_688.1', 'EM_247', 'weight', 'CV_401', 'EM_239', '3004501', 'blood-pressure-systolic-mean', "height", "heart-rate-mean", "A10BJ", "A10BJ06", "3022192_median", "random_0.5_continuous_1", "random_0.5_0.01_1", "random_0.5_0.5_1", "random_0.5_0.2_1", 
#                      "random_0.5_0.1_1", "random_0.5_0.001_1", "3004410_median", "3028288_median", "411", "250.2", "CV_404.1", "836786"]
# PILOT_PHENOTYPES = ['3010457', 'DE_688.1', 'EM_247', 'weight']
# PILOT_PHENOTYPES = ['3010457_male', '3010457_female', 'DE_688.1_male', 'DE_688.1_female', 'EM_247_male', 'EM_247_female', 'weight_male', 'weight_female']
# PILOT_PHENOTYPES = ["height", "heart-rate-mean", "A10BJ", "A10BJ06", "3022192_median", "random_0.5_continuous_1", "random_0.5_0.01_1", "random_0.5_0.5_1", "random_0.5_0.2_1", 
#                     "random_0.5_0.1_1", "random_0.5_0.001_1", "3004410_median", "3028288_median", "411", "250.2", "CV_404.1", "836786"] 
# PILOT_PHENOTYPES = PILOT_PHENOTYPES + [f'{pheno}_male' for pheno in PILOT_PHENOTYPES] + [f'{pheno}_female' for pheno in PILOT_PHENOTYPES] + \
#                     ["Birth_to_PULMHEART_amr_ALL", "Birth_to_CAD_eas_ALL", "Birth_to_CAD_sas_ALL", "Birth_to_MI_eur_ALL", "Birth_to_DEMENTIA_eur_ALL",
#                     "Birth_to_ATHSCLE_eur_ALL", "HYPTENSESS_to_MI_eur_ALL", "PARKINSON_to_DEMENTIA_eur_ALL", "T2D_to_ATHSCLE_eur_ALL"]


def read_pickle_dict(dict_path: str):
    dict = pd.read_pickle(dict_path)
    return dict

def write_pickle_dict(output: str, dict: dict):
    with hfs.open(output, "wb") as f:
        pickle.dump(dict, f)
    f.close()


#############################################################################################################################

def export_multi_pop_txt_results(analysis_type:str, phenoname:str):
    all_path = f'{get_aou_saige_results_root(analysis_type=analysis_type, pop="all", name="result")}/phenotype_{phenoname}_{analysis_type}_results.ht'
    if not hfs.exists(f'{all_path}/_SUCCESS'):
        if analysis_type == 'variant':
            fields = ['pop', 'Pvalue']
        else:
            fields = ['pop', 'max_MAF', 'Pvalue', 'Pvalue_Burden', 'Pvalue_SKAT']
        for pop in POPS:
            eur_path = f'{get_aou_saige_results_root(analysis_type=analysis_type, pop="eur", name="result")}/phenotype_{phenoname}/{analysis_type}_results.ht'
            ht = hl.read_table(eur_path)
            ht = ht.annotate(pop = pop)
            ht = ht.select(**{field: ht[field] for field in fields})
            path = f'{get_aou_saige_results_root(analysis_type=analysis_type, pop=pop, name="result")}/phenotype_{phenoname}/{analysis_type}_results.ht'
            if not hfs.exists(f'{path}/_SUCCESS') or pop=='eur':
                continue
            tmp_ht = hl.read_table(path)
            tmp_ht = tmp_ht.annotate(pop = pop)
            tmp_ht = tmp_ht.select(**{field: tmp_ht[field] for field in fields})
            ht = ht.union(tmp_ht, unify=True)
        ht = ht.checkpoint(all_path, _read_if_exists=True)
    ht = hl.read_table(all_path)
    print(ht.count())
    ht.export(all_path.replace('.ht', '.txt.bgz'))
    return all_path.replace('.ht', '.txt.bgz')

def add_gene_label_job(b: hb.Batch, input_data, gene_label_file: str, job_name: str,
                       p_field: str, alpha: float, label_window: int, r_docker_image: str):
    """Append gene_symbol and is_lead columns in a streaming Batch job.

    Labels come from a two-column CHR:POS/label TSV, with CHR:POS as fallback.
    Lead selection uses greedy distance clumping of significant rows, not LD."""
    gene_input = b.read_input(gene_label_file)
    j = b.new_job(name=job_name)
    j.image(r_docker_image)
    j.storage('20Gi')
    labelp = -math.log10(alpha)
    j.command(
        f"zcat -f {input_data} > in.tsv; "
        f"HDR=$(head -1 in.tsv); "
        f"col_idx() {{ echo \"$HDR\" | awk -F'\\t' -v target=\"$1\" "
        "'{ for (i=1;i<=NF;i++) if ($i == target) { print i; exit } }'; }; "
        f"P_IDX=$(col_idx {p_field}); C_IDX=$(col_idx CHR); B_IDX=$(col_idx POS); "
        f'echo "[{job_name}] label indices: p=$P_IDX chr=$C_IDX pos=$B_IDX"; '
        # Pass 1: pull out genome-wide significant rows only (tiny) -- a cheap linear scan, no
        # sort of the full file. Emit p via printf %.6f, NOT print -- Hail exports floats like
        # Pvalue_log10 in scientific notation (e.g. "1.5231e+01"), and `sort -n` only reads the
        # digits before "e" (misreading 15.231 as 1.5231), which scrambles the "most significant
        # first" order Pass 2 depends on and lets multiple nearby SNPs each look like the first
        # lead in their peak. Fixed-point keeps sort -n (and thus the clumping) correct.
        f"tail -n +2 in.tsv | awk -F'\\t' -v OFS='\\t' -v p_idx=$P_IDX -v c_idx=$C_IDX -v b_idx=$B_IDX "
        f"    -v labelp={labelp} '($p_idx+0) >= labelp {{ printf \"%.6f\\t%s\\t%s\\n\", $p_idx+0, $c_idx, $b_idx }}' > sig.tsv; "
        f'echo "[{job_name}] $(wc -l < sig.tsv) genome-wide significant rows"; '
        # Pass 2: greedy distance clumping over the (small) significant set, most-significant
        # first -- one lead per +/- window bp per chromosome.
        f"LC_ALL=C sort -t$'\\t' -k1,1nr sig.tsv | awk -F'\\t' -v window={label_window} "
        "'{ cv=$2; pv=$3+0; isl=1; nn=leadn[cv]; "
        "   for (i=1;i<=nn;i++){ d=pv-leadp[cv SUBSEP i]; if(d<0) d=-d; if(d<=window){isl=0; break} } "
        "   if(isl){ leadn[cv]=nn+1; leadp[cv SUBSEP nn+1]=pv; print cv\":\"pv } }' > leads.tsv; "
        f'echo "[{job_name}] $(wc -l < leads.tsv) lead (one-per-peak) loci"; '
        # Pass 3: tag is_lead + gene_symbol over the full file. is_lead requires ALL of:
        # (a) the row's OWN p clears labelp -- matters for multi-allelic sites, where two
        #     different variant rows can share the exact same CHR:POS; without this, BOTH would
        #     inherit is_lead=1 (and the same gene_symbol text) once EITHER allele's row made
        #     that position a lead, mislabelling the non-significant allele's row too.
        # (b) the locus is present in gene_label_file -- so peaks outside the caller's chosen
        #     gene set (e.g. restricted to just the genes of interest) are left unlabeled
        #     entirely, rather than falling back to a raw chr:pos label.
        f"awk -F'\\t' -v OFS='\\t' -v GENEFILE={gene_input} -v LEADFILE=leads.tsv "
        f"    -v c_idx=$C_IDX -v b_idx=$B_IDX -v p_idx=$P_IDX -v labelp={labelp} '"
        "BEGIN { while ((getline gl < GENEFILE) > 0) { split(gl, ga, \"\\t\"); gmap[ga[1]] = ga[2] } "
        "        while ((getline ll < LEADFILE) > 0) { leadset[ll] = 1 } } "
        "NR==1 { print $0, \"gene_symbol\", \"is_lead\"; next } "
        "{ locus = $c_idx \":\" $b_idx; "
        "  is_lead = ((locus in leadset) && ($p_idx+0 >= labelp) && (locus in gmap)) ? 1 : 0; "
        "  sym = (locus in gmap) ? gmap[locus] : \"\"; gene = (sym != \"\") ? sym : locus; "
        "  print $0, gene, is_lead }' in.tsv | gzip > "
        f"{j.ofile}; "
    )
    return j


def get_lambda_gc(path, p_field, tag, fallback_path=None):
    tag = '_Cauchy' if tag == '_cauchy' else tag
    candidates = [path] + ([fallback_path] if fallback_path else [])
    for candidate in candidates:
        if hl.hadoop_exists(f'{candidate}/_SUCCESS'):
            path = candidate
            break
    else:
        raise FileNotFoundError(
            'No completed expected-P table for lambda GC. Checked: '
            + ', '.join(candidates)
        )
    print(f'Lambda GC source: {path}')
    ht = hl.read_table(path)
    if tag != '':
        lambda_gc = hl.eval(ht[f'lambda_gc_maxmaf{tag}'][f'lambda_gc_{p_field.replace("_log10", "")}'])
    else:
        lambda_gc = hl.eval(ht[f'lambda_gc_{p_field.replace("_log10", "")}'])
    return lambda_gc


def main(args):
    ancestries = args.ancestries.split(",")
    analysis_type = "variant" if args.single_variant_only else "gene"
    test_type = 'saige' if analysis_type == 'variant' else 'saige_gene'
    result_type = 'variant' if not args.plot_gene_result else 'gene'
    print(f'Analysis type: {analysis_type}')
    print(f'Result type: {result_type}')
    job_name = 'genome_variant' if analysis_type == 'variant' and result_type !='gene' else 'exome_variant'
    if result_type=='gene' and analysis_type == 'gene':
        job_name = 'gene'
    if args.phenos is None or args.category is not None:
        all_phenos_by_group = read_pickle_dict(f'{DATA_PATH}/phenotype/summary/pheno_by_ancestry_by_group_dict.dict')
        phenos_to_run_by_pop = read_pickle_dict(f'{DATA_PATH}/phenotype/summary/pheno_by_ancestry_dict_{args.sex}.dict')
        phenos_to_run_by_pop_by_group = read_pickle_dict(
            f'{DATA_PATH}/phenotype/summary/pheno_by_ancestry_by_group_dict_{args.sex}.dict')
        phenos_to_run_by_pop_by_group['meta'] = all_phenos_by_group

    backend = hb.ServiceBackend(
        billing_project="all-by-aou-fy27",
        remote_tmpdir=TMP_BUCKET
    )

    b = hb.Batch(
        name=f"aou_{job_name}{'_manhattan' if not args.skip_manhattan_plot else''}_{args.ancestries}",
        backend=backend,
        default_image=args.r_docker_image,
        default_storage="500Mi",
        default_cpu=8,
    )
    # Default is whatever /R/manhattan_and_qq_plot.R is baked into r_docker_image -- which may
    # predate the is_lead-aware peak-labelling branch. Pass a gs:// path (e.g. this repo's
    # current aou_gwas/R/manhattan_and_qq_plot.R, uploaded to GCS) to use that version instead.
    rscript = b.read_input(args.r_script) if args.r_script.startswith('gs://') else args.r_script

    if not args.skip_manhattan_plot:
        no_qqplot = 'TRUE' if not args.include_qq_plot else 'FALSE'
        label = ('gene_symbol' if args.gene_label_file
                 else 'gene_symbol' if analysis_type=='gene' and result_type == 'gene'
                 else 'locus')
        test_type = 'saige' if analysis_type == 'variant' else 'saige_gene'
        # Only gene-level tests use exact expected P values. Both genome and
        # exome single-variant exports use the approx_cdf filenames.
        p_method = 'exact' if result_type == 'gene' else 'approx_cdf'
        alpha = 6.7e-7 if result_type == 'gene' else 5e-8
        tags = args.tag.split(",") if analysis_type == 'gene' and result_type == 'gene' else ['']
        

        n_plot_inputs = 0
        for ancestry in ancestries:
            sex_tag = '' if args.sex == 'both' else f"_{args.sex}"
            software_type = 'gate_' if args.category == 'gate' else ''
            # Explicit roots select the requested release without an older-export fallback.
            root = (f'{args.input_root.rstrip("/")}/{ancestry.upper()}' if args.input_root
                    else f'{ANALYSIS_BUCKET}/{software_type}ht_results{sex_tag}/{ancestry.upper()}')
            # New expected-P tables live alongside the analysis exports. Some
            # older both-sex tables exist only in the legacy results bucket.
            legacy_ht_root = (
                f'gs://aou_results/414k/{software_type}ht_results/{ancestry.upper()}'
                if sex_tag == '' and not args.input_root else None
            )
            category = ''
            if args.category is not None:
                category = args.category
                if category == 'quantitative' or category == 'quantitative_traits':
                    phenos_to_run = set(
                        list(phenos_to_run_by_pop_by_group[ancestry]["lab_measurement"]) +
                        list(phenos_to_run_by_pop_by_group[ancestry]["physical_measurement"]))
                    print(list(phenos_to_run)[0:5])
                elif category == 'gate':
                    phenos_to_run = []
                    for sex_group in ['both', 'male', 'female']:
                        for category in ['onset', 'progression']:
                            phenos_to_run_by_ancestry_by_group = read_pickle_dict(f'{DATA_PATH}/phenotype/summary/pheno_by_ancestry_by_group_dict_{sex_group}.dict')
                            phenos_to_run = phenos_to_run + phenos_to_run_by_ancestry_by_group[ancestry][category]
                    print(list(phenos_to_run)[0:5])
                else: 
                    phenos_to_run = phenos_to_run_by_pop_by_group[ancestry][category]
                    print(phenos_to_run[0:5])
            elif args.phenos is not None:
                phenos_to_run = args.phenos.split(',')
            elif args.pilot:
                phenos_to_run = PILOT_PHENOTYPES
            else:
                phenos_to_run = phenos_to_run_by_pop[ancestry]
                print(f'N phenos: {len(phenos_to_run)}')
                print(phenos_to_run[0:5])

            for i in tqdm(range(len(phenos_to_run))):
                phenoname = list(phenos_to_run)[i]
                for tag in tags:
                    if tag == '_cauchy' and 'SKAT' not in args.p_field: continue
                    qc_suffix = '' if args.no_qc else '_QC'
                    input_path = f"{root}/phenotype_{phenoname}/{job_name}_results_{p_method}_expected_p{'_Cauchy' if tag == '_cauchy' else tag}{qc_suffix}.txt.bgz"
                    print(input_path)

                    if hl.hadoop_exists(input_path):
                        n_plot_inputs += 1
                        # lambda_gc = hl.eval(hl.read_table(input_path.replace('.txt.bgz', '.ht')).lambda_gc)
                        # print(f'Lambda GC: {lambda_gc}')
                        output_dir = (f'{args.output_dir.rstrip("/")}/phenotype_{phenoname}' if args.output_dir
                                     else f'{ANALYSIS_BUCKET}/{software_type}{analysis_type}_results/plot/{ancestry.upper()}/phenotype_{phenoname}')
                        print(f'INPUT PATH: {input_path}')
                        print(f'OUTPUT DIR: {output_dir}')

                        if not args.dataproc:
                            input_data = b.read_input(input_path)

                            if args.gene_label_file:
                                # --label-alpha lets you tighten which peaks get labeled
                                # (e.g. only p < 1e-15) without touching the plot's own
                                # significance line (still `alpha`) or regenerating the
                                # gene-label file -- as long as that file was built broad
                                # enough (e.g. at the standard 5e-8) to cover this threshold.
                                label_alpha = args.label_alpha if args.label_alpha is not None else alpha
                                j_label = add_gene_label_job(
                                    b, input_data, args.gene_label_file,
                                    job_name=f'gene_label_{ancestry}_{phenoname}_{analysis_type}',
                                    p_field=args.p_field, alpha=label_alpha,
                                    label_window=args.label_window,
                                    r_docker_image=args.r_docker_image,
                                )
                                plot_input = j_label.ofile
                            else:
                                j_label = None
                                plot_input = input_data

                            if args.include_qq_plot:
                                ht_relative_path = (
                                    f"phenotype_{phenoname}/{job_name}_results_{p_method}"
                                    f"_expected_p{'_Cauchy' if tag == '_cauchy' else tag}.ht"
                                )
                                ht_path = f'{root}/{ht_relative_path}'
                                fallback_ht_path = (
                                    f'{legacy_ht_root}/{ht_relative_path}'
                                    if legacy_ht_root else None
                                )
                                j_lambda = b.new_python_job(name=f'obtain_lambda_gc_{ancestry}_{phenoname}_{analysis_type}')
                                j_lambda.image("hailgenetics/hail:0.2.133-py3.11")
                                j_lambda.memory('lowmem')
                                lambda_gc = j_lambda.call(get_lambda_gc,
                                                        path=ht_path,
                                                        fallback_path=fallback_ht_path,
                                                        p_field = args.p_field,
                                                        tag = tag
                                    )
                            else:
                                j_lambda = None
                                lambda_gc = None
                            # b.write_output(lambda_gc.as_str(), f'gs://aou_tmp/lambda_gc/{pop}_{phenoname}_{analysis_type}_{result_type}.txt')

                            j_plot = b.new_job(name=f'create_manhattan_plot_{ancestry}_{phenoname}_{analysis_type}_results')
                            if j_lambda is not None:
                                j_plot.depends_on(j_lambda)
                            if j_label is not None:
                                j_plot.depends_on(j_label)
                            j_plot.image(args.r_docker_image)
                            j_plot.command('ls -lha /R')
                            j_plot.memory('highmem')
                            output_files = {}
                            if analysis_type == 'gene' and result_type == 'gene':
                                annotations = ['_pLoF', '_missenseLC', '_synonymous', '']
                                if tag == '_cauchy': annotations = ['']
                                if args.include_qq_plot:
                                    for annt in annotations:
                                        for p_type in ['qqplot', 'qq_and_manhattan']:
                                            output_files[f'{p_type}{annt}.png'] = f'{{root}}{annt}_{args.p_field}_{p_type}.png'
                                else:
                                    for annt in annotations:
                                            output_files[f'manhattan{annt}.png'] = f'{{root}}{annt}_{args.p_field}_manhattan.png'
                            else:
                                if args.include_qq_plot:
                                    for p_type in ['qqplot', 'qq_and_manhattan']:
                                        output_files[f'{p_type}.png'] = f'{{root}}_{args.p_field}_{p_type}.png'
                                else:
                                    output_files={'manhattan.png': f'{{root}}_{args.p_field}_manhattan.png',}
                            j_plot.declare_resource_group(result=output_files)
                            # -s/-t (siglim/top) only overridden when gene labels are in play --
                            # otherwise R keeps its own built-in defaults (20/3), unchanged.
                            siglim_flag = f'-s {args.label_n} -t {args.label_top} ' if args.gene_label_file else ''
                            if args.label_keep:
                                siglim_flag += f'--label-keep {shlex.quote(args.label_keep)} '
                            if args.two_peak_panel:
                                siglim_flag += '--two-peak-panel '
                            if args.label_size is not None:
                                siglim_flag += f'--label-size {args.label_size} '
                            if args.top_label_size is not None:
                                siglim_flag += f'--top-label-size {args.top_label_size} '
                            # Without --include-qq-plot there's no lambda job (and thus no
                            # resource to read a value from) -- fall back to g=1 in that case.
                            g_arg = f'$(<{lambda_gc.as_str()})' if lambda_gc is not None else '1'
                            if '_log10' in args.p_field:
                                R_command = f"Rscript {rscript} -a {alpha} -e {args.p_field.replace('_log10', '_expected_log10')} -f {plot_input} -g {g_arg} -q {no_qqplot} -n {label} {siglim_flag}-p {args.p_field} -w AC_bin -c CHR -b POS -o {j_plot.result}; "
                            else:
                                R_command = f"Rscript {rscript} -a {alpha} -f {plot_input} -g {g_arg} -q {no_qqplot} -n {label} {siglim_flag}-p {args.p_field} -w AC_bin -c CHR -b POS -o {j_plot.result}; "
                            j_plot.command(R_command)
                            # j_plot.command(f'find io/batch/ -type f')
                            b.write_output(j_plot.result, f'{output_dir}.{ancestry.upper()}.{args.p_field}{tag}.{result_type}')
                        if args.test:
                            break
                    else:
                        if args.input_root:
                            raise FileNotFoundError(f'Missing requested plot export: {input_path}')
                        print(f'MISSING PLOT INPUT: {input_path}')
                    if args.test:
                        break
                if args.test:
                    break

        if n_plot_inputs == 0:
            raise FileNotFoundError(
                'No plot input files were found for the requested phenotype(s), '
                'ancestry group(s), and result type.'
            )
        b.run()

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--single-variant-only", help="Make plot for single variant results", action="store_true"
    )
    parser.add_argument(
        "--plot-gene-result", help="Make plot for gene results", action="store_true"
    )
    parser.add_argument(
        "--meta-analysis", help="Make plot for meta-analysis", action="store_true"
    )
    parser.add_argument(
        "--overwrite", help="Overwrite the files for plotting", action="store_true"
    )
    parser.add_argument(
        "--no-qc",
        help="Plot the expected-p export without the _QC filename suffix",
        action="store_true",
    )
    parser.add_argument(
        "--dataproc", help="Run subsetting on dataproc", action="store_true"
    )
    parser.add_argument(
        "--category",
        help="phenotype category to export",
    )
    parser.add_argument(
        "--result-type", help="result type", default="gene", choices=['gene', 'variant']
    )
    parser.add_argument(
        "--test-type", help="gene test type", default="skato", choices=['skato', 'skat', 'burden']
    )
    parser.add_argument(
        "--ancestries", help="comma-separated list", default="afr,amr,eas,eur,mid,sas"
    )
    parser.add_argument(
        "--tag", help="gene-level results frequency group", default="_0.001,_0.01,_0.0001,_cauchy"
    )
    parser.add_argument(
        "--p-field", help="p value field", default="Pvalue_Burden_log10"
    )
    parser.add_argument(
        "--include-qq-plot", help="include the qqplot component in manhattan plot", action="store_true"
    )
    parser.add_argument(
        "--skip-pop-qq-plot", help="skip running population combined qq plot", action="store_true"
    )
    parser.add_argument(
        "--skip-manhattan-plot", help="skip running manhattan plot", action="store_true"
    )
    parser.add_argument(
        "--skip-phecode-mega-plot", help="skip running phecode mega manhattan plot", action="store_true"
    )
    parser.add_argument(
        "-r-docker-image", help="R docker image to use", action="store_true",
        # default='us-central1-docker.pkg.dev/aou-neale-gwas/plot/aou_man_qq:1.3'
        # default = 'us-central1-docker.pkg.dev/aou-neale-gwas/plot/aou_man_qq:1.6'
        default = 'us-central1-docker.pkg.dev/aou-neale-gwas/plot/aou_man_qq_with_python3.11:latest' # classic manhattan plot
        # default = 'us-central1-docker.pkg.dev/aou-neale-gwas/plot/aou_man_qq_with_python3.11:2.3' # color by AC bin
        # default = 'us-central1-docker.pkg.dev/aou-neale-gwas/plot/aou_man_qq_with_python3.11:2.4' # color by AC bin and stratify into panels
    )
    parser.add_argument(
        "--r-script", default='/R/manhattan_and_qq_plot.R',
        help="Manhattan/QQ R script. Default is whatever's baked into --r-docker-image, which "
             "may predate the is_lead one-label-per-peak branch; pass a gs:// path (e.g. this "
             "repo's current aou_gwas/R/manhattan_and_qq_plot.R, uploaded to GCS) to override."
    )
    parser.add_argument(
        "--test", help="Only run a few tests", action="store_true"
    )
    parser.add_argument(
        "--phenos",
        help="Comma-separated list of phenotype names"
    )
    parser.add_argument(
        "--pilot", help="run pilot phenos", action="store_true"
    )
    parser.add_argument(
        "--sex", help="run pilot phenos", default="both"
    )
    parser.add_argument("--input-root", help="HT/export root above ancestry directories; no fallback to older exports.")
    parser.add_argument(
        "--output-dir", default=None,
        help="Override the GCS directory to write plots into (a 'phenotype_<name>' subdir is "
             "still appended per phenotype). Default: derived from ANALYSIS_BUCKET/"
             "{analysis_type}_results/plot/{ANCESTRY}/phenotype_<name>."
    )
    parser.add_argument(
        "--gene-label-file",
        help="2-column TSV (gs:// or local), 'CHR:POS<TAB>label', e.g. from "
             "aou_gwas/v8/analysis/A10BJ_sex_comparison.py. When given, Manhattan peaks are "
             "labelled with 'label' (nearest gene:rsid) instead of the chr:pos locus, one label "
             "per peak (is_lead distance clumping -- see add_gene_label_job)."
    )
    parser.add_argument(
        "--label-window", type=int, default=1_000_000,
        help="distance (bp) for one-label-per-peak clumping when --gene-label-file is set: among "
             "genome-wide significant variants, a lead suppresses others within +/- this on the "
             "same chromosome (default 1e6)."
    )
    parser.add_argument(
        "--label-alpha", type=float, default=None,
        help="p-value threshold for which peaks get a gene label, independent of the plot's own "
             "significance line (still 5e-8/6.7e-7). Default: same as the plot's significance "
             "threshold. Use e.g. 1e-15 to only label the most extreme peaks -- no need to "
             "regenerate --gene-label-file for this, as long as it was built at a threshold at "
             "least this loose (e.g. the standard 5e-8)."
    )
    parser.add_argument(
        "--label-n", type=int, default=20,
        help="max number of peaks to label when --gene-label-file is set (R -s/siglim; default "
             "20, matching the R script's own default)."
    )
    parser.add_argument(
        "--label-top", type=int, default=3,
        help="number of top peaks to emphasise with larger labels when --gene-label-file is set "
             "(R -t; default 3, matching the R script's own default)."
    )
    parser.add_argument('--two-peak-panel', action='store_true',
                        help='Reserve a label row for two specified variant peaks in a small panel.')
    parser.add_argument('--label-size', type=float, help='Red label size in mm; requires updated --r-script.')
    parser.add_argument('--top-label-size', type=float, help='Top red label size in mm; requires updated --r-script.')
    parser.add_argument('--label-keep', help='Comma-separated exact original labels to retain.')
    args = parser.parse_args()

    main(args)






