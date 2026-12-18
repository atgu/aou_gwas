"""Plot existing aggregate results only; no cloud access or model fitting."""
import csv
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parents[3] / 'revision_knowledge/multi_ancestry_finemapping'
SOURCE = HERE.parents[1] / 'aou_gwas/v8/pipeline/finemapping/results/genome_finemap_v1'
TRAITS = ['RE_475', '3028615', 'EM_202.2', '3004501']
LABELS = ['Asthma', 'Eosinophil count', 'Type 2 diabetes', 'Glucose (serum/plasma)']
GROUPS = ['AFR', 'AMR', 'EAS', 'EUR', 'MID', 'SAS', 'META']
# Manuscript palette: aou_gwas/v8/figures/supp_figure_4_to_9_pca.py.
COLORS = ['#941494', '#ED1E24', '#108C44', '#6AA5CD', '#EEA9B8', '#FF9912', '#222222']

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def pip_value(value):
    """Missing is not zero; validate observed probabilities."""
    if value == '':
        return None
    number = float(value)
    assert np.isfinite(number) and 0 <= number <= 1
    return number


def panel_data(targets):
    results = read(HERE / 'multi_ancestry_finemapping_results.tsv')
    high = read(HERE / 'multi_ancestry_finemapping_high_pip.tsv')
    original_high = read(SOURCE / '3004501.reviewed_final.high_pip.tsv')
    audit = read(SOURCE / '3004501.reviewed_final.cs_audit.tsv')
    data = []
    expected = [(18,6,5,13,5), (72,17,41,60,5), (69,22,29,57,3), (110,29,71,94,14)]
    for trait, label, want in zip(TRAITS, LABELS, expected):
        rows = [r for r in results if r['trait'] == trait]
        fits = [r for r in rows if r['record_type'] == 'fit_summary']
        original = read(SOURCE / f'{trait}.reviewed_final.summary.tsv')
        assert {(r['region'],r['ancestry'],r['n_passed_cs']) for r in fits} == {
            (r['region'],r['ancestry'],r['n_passed_cs']) for r in original}
        reviewed = len({r['region'] for r in fits})
        held = sum(r['record_type'] == 'held_window' for r in rows)
        eur, joint = [sum(r['ancestry'] == group and int(r['n_passed_cs']) > 0 for r in fits)
                      for group in ['EUR', 'META']]
        candidates = len({r['variant_id'] for r in high if r['trait'] == trait
                          and r['classification'] == 'joint_only_high_PIP'})
        assert (reviewed,held,eur,joint,candidates) == want
        for panel, series, value in [('a','Reviewed',reviewed),('a','Held',held),
                                     ('b','EUR',eur),('b','META',joint),('c','Joint-only',candidates)]:
            data.append(dict(panel=panel,trait=trait,label=label,series=series,value=value,
                             denominator=reviewed+held if panel=='a' else reviewed,
                             unit='distinct phenotype–variant pairs' if panel=='c' else 'phenotype–windows'))
    for variant, label in targets:
        selected = [r for r in high if r['trait']=='3004501' and r['variant_id']==variant
                    and r['representative_joint_only']=='True']
        assert len(selected)==1
        row = selected[0]
        original = [r for r in original_high if r['region']==row['region'] and r['variant_id']==variant]
        assert len(original)==1 and all(row[k]==v for k,v in original[0].items())
        assert row['classification']=='joint_only_high_PIP' and int(row['n_observed_ancestries'])==6
        cs_ids = row['verified_joint_cs'].split(',')
        retained = [r for r in audit if r['region']==row['region'] and r['ancestry']=='META'
                    and r['cs_id'] in cs_ids and r['status']=='verified']
        assert len(retained)==len(cs_ids)==1
        values = [pip_value(row[g]) for g in GROUPS[:-1]] + [pip_value(row['joint_pip'])]
        assert all(v is not None for v in values)
        assert max(values[:-1]) == float(row['max_ancestry_pip']) < .9 <= values[-1]
        for group,value in zip(GROUPS,values):
            data.append(dict(panel='d',trait='3004501',label=label,series=group,
                value=row['joint_pip'] if group=='META' else row[group],unit='PIP',
                region=row['region'],variant_id=variant,verified_joint_cs=row['verified_joint_cs'],
                joint_cs_size=retained[0]['n_members'],joint_cs_purity=retained[0]['purity'],
                classification=row['classification'],missing=value is None,
                source_file=row['source_file']))
    return data
