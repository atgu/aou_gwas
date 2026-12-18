"""Aggregate-only LocusZoom input collection and validation."""
import csv
import io
import json
import math
import numpy as np
import finemapping_overview as overview

HERE = overview.HERE
ROOT = 'gs://aou_wlu/v8_analysis/finemapping/genome_5traits_3mb_ht_af_v2/traits/3004501'

def ld_row(payload, n, index):
    if len(payload)!=4*n:
        raise ValueError('Unexpected byte range length; refusing incorrect LD alignment')
    values=np.frombuffer(payload,dtype='<f4')
    if not np.isfinite(values).all() or np.max(np.abs(values))>1.0001 or not np.isclose(values[index],1,atol=1e-4):
        raise ValueError('Invalid LD reference row')
    return np.clip(values.astype(float)**2,0,1)


def p_display(p):
    p=float(p)
    if not math.isfinite(p) or not 0<=p<=1:
        raise ValueError('Invalid P value')
    return -math.log10(p) if p>0 else None


def collect(region, anchor, dest):
    # Imports are intentionally confined to the explicit user-run collection step.
    from google.cloud import storage
    client=storage.Client()
    provenance={}

    def blob(uri):
        bucket,key=uri.removeprefix('gs://').split('/',1)
        b=client.bucket(bucket).blob(key)
        b.reload()
        provenance[uri]={'generation':str(b.generation),'size':b.size}
        return b

    def small_text(uri, limit=50*1024**2):
        b=blob(uri)
        if b.size>limit: raise ValueError('Unexpectedly large aggregate text input: '+uri)
        return b.download_as_bytes(if_generation_match=b.generation).decode()

    prefix=f'{ROOT}/prepared/3004501/{region}/EUR'
    ids=small_text(prefix+'.variants').splitlines()
    if len(set(ids))!=len(ids) or anchor not in ids:
        raise ValueError('Duplicate LD IDs or reference absent')
    qc=json.loads(small_text(prefix+'.json'))
    n=len(ids); index=ids.index(anchor)
    b=blob(prefix+'.ld')
    if qc['n_variants']!=n or b.size!=4*n*n or qc['ld_matrix_bytes']!=b.size:
        raise ValueError('LD dimensions disagree')
    # A single contiguous little-endian float32 row, not the whole LD matrix.
    offset=index*n*4
    payload=b.download_as_bytes(start=offset,end=offset+4*n-1,
                               if_generation_match=b.generation,checksum=None)
    r2=dict(zip(ids,ld_row(payload,n,index)))
    ss=list(csv.DictReader(io.StringIO(small_text(prefix+'.sumstats')),delimiter='\t'))
    if [r['variant_id'] for r in ss]!=ids:
        raise ValueError('Prepared sumstats order differs from LD IDs')
    assoc={r['variant_id']:r['p'] for r in ss}
    cs=list(csv.DictReader(io.StringIO(small_text(
        f'{ROOT}/joint/3004501/{region}/multisusie/META.credible_sets')),delimiter='\t'))
    verified={r['cs_id'] for r in overview.read(HERE/'multi_ancestry_finemapping_credible_sets.tsv')
              if r['trait']=='3004501' and r['region']==region and r['ancestry']=='META' and r['status']=='verified'}
    memberships={}
    for r in cs:
        if r['cs_id'] in verified:
            memberships.setdefault(r['variant_id'],set()).add(r['cs_id'])
    # Stream the already available local aggregate PIPs, selecting exact windows.
    with (overview.SOURCE/'3004501.reviewed_final.pips.tsv').open() as f:
        pips={r['variant_id']:r['joint_pip'] for r in csv.DictReader(f,delimiter='\t') if r['region']==region}
    selected=[r for r in overview.read(HERE/'multi_ancestry_finemapping_high_pip.tsv')
              if r['trait']=='3004501' and r['region']==region and r['variant_id']==anchor]
    assert len(selected)==1 and pips[anchor]==selected[0]['joint_pip']
    assert selected[0]['verified_joint_cs'] in memberships.get(anchor,set())
    rows=[]
    for variant in sorted(set(assoc)|set(pips),key=lambda v:int(v.split(':')[1])):
        rows.append(dict(region=region,variant_id=variant,position=variant.split(':')[1],
            eur_p=assoc.get(variant,''),joint_pip=pips.get(variant,''),eur_r2=r2.get(variant,''),
            verified_joint_cs=','.join(sorted(memberships.get(variant,set()))),reference=anchor))
    with dest.open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    dest.with_suffix('.provenance.json').write_text(json.dumps(dict(inputs=provenance,
        ld_bytes_retrieved=len(payload),ld_reference=anchor,ld_group='EUR',
        association='EUR prepared/QC-matched P values, not META',
        pip_source=str(overview.SOURCE/'3004501.reviewed_final.pips.tsv')),indent=2))
    print(region,'retrieved LD bytes:',len(payload),'aggregate rows:',len(rows))
