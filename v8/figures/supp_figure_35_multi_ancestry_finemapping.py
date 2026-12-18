"""Six-panel figure from existing aggregate fits; no fitting or cloud jobs.

--collect: user-run aggregate GCS reads plus public Ensembl gene annotations.
Without these flags, build final figure only if all cached inputs are present.
"""
import argparse
import csv
import json
import time
from datetime import datetime, timezone
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'figure_prep'))
import finemapping_overview as ov
import finemapping_locuszoom as regional

HERE=ov.HERE
OUTPUT=Path(__file__).resolve().parents[4] / 'aou_v8/figures/supplement'
STEM='supp_figure_35_multi_ancestry_finemapping'
LOCI=[('chr2_26000001_29000000','chr2:27508073:T:C','GCKR (rs1260326)'),
      ('chr10_11000001_14000000','chr10:12265895:C:T','CDC123/CAMK1D (rs11257655)')]
HALF_WINDOW=250000  # Display crop only: PIPs remain from original 3-Mb fits.
LD_COLORS=['#2166AC','#67A9CF','#FDDC6C','#F4A340','#D73027']


def write_rows(path,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)


def fetch_genes(anchor,path):
    chrom,pos,*_=anchor.split(':');pos=int(pos)
    url=(f'https://rest.ensembl.org/overlap/region/human/{chrom.removeprefix("chr")}:'
         f'{pos-HALF_WINDOW}-{pos+HALF_WINDOW}?feature=gene;content-type=application/json')
    for attempt in range(5):
        try:
            with urlopen(Request(url,headers={'Accept':'application/json'}),timeout=60) as f:
                genes=json.load(f)
            break
        except (HTTPError, URLError, TimeoutError) as exc:
            if isinstance(exc,HTTPError) and exc.code not in (429,500,502,503,504):
                raise
            if attempt==4:
                raise RuntimeError('Public gene annotation service unavailable after 5 attempts. '
                                   'Cached aggregate inputs are preserved; rerun with --collect.') from exc
            delay=2**(attempt+1)
            print(f'Gene annotation request failed ({exc}); retrying in {delay}s '
                  f'({attempt+2}/5).',flush=True)
            time.sleep(delay)
    if not isinstance(genes,list):raise ValueError('Unexpected public gene annotation response')
    for g in genes:
        if g.get('assembly_name')!='GRCh38':raise ValueError('Gene annotation assembly mismatch')
    temporary=path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(dict(source=url,retrieved_utc=datetime.now(timezone.utc).isoformat(),
                                        assembly='GRCh38',genes=genes),indent=2))
    temporary.replace(path)


def gene_lanes(genes,start,end):
    """Protein-coding gene spans, with label space reserved to reduce collisions."""
    ends=[];output=[]
    for g in sorted(genes,key=lambda r:(r['start'],r['id'])):
        if g.get('biotype')!='protein_coding' or g['end']<start or g['start']>end:continue
        left=max(start,g['start']);right=min(end,g['end'])
        lane=next((i for i,e in enumerate(ends) if e<left),len(ends))
        if lane==len(ends):ends.append(0)
        ends[lane]=max(right,left+60000)
        output.append((g,left,right,lane))
    return output


def validate_region(rows,region,anchor,expected_pip,verified):
    if not rows or any(r['region']!=region or r['reference']!=anchor for r in rows):
        raise ValueError('Region/reference mismatch in cached plotting input')
    if len({r['variant_id'] for r in rows})!=len(rows):raise ValueError('Duplicate plotted variant')
    focal=[r for r in rows if r['variant_id']==anchor]
    if len(focal)!=1 or focal[0]['joint_pip']!=expected_pip:
        raise ValueError('Focal PIP differs from final reviewed glucose output')
    if 'L1' not in focal[0]['verified_joint_cs'].split(','):raise ValueError('Focal CS membership missing')
    if focal[0]['eur_p']=='':raise ValueError('Focal EUR association unavailable')
    for r in rows:
        ov.pip_value(r['joint_pip'])
        ov.pip_value(r['eur_r2'])
        if r['eur_p']!='':regional.p_display(r['eur_p'])
        if any(s not in verified for s in r['verified_joint_cs'].split(',') if s):
            raise ValueError('Unverified CS included in plotting input')


def draw_region(fig,cell,region,anchor,label,letter,rows,genes):
    pos=int(anchor.split(':')[1]);start=pos-HALF_WINDOW;end=pos+HALF_WINDOW
    rows=[r for r in rows if start<=int(r['position'])<=end]
    grid=cell.subgridspec(3,1,height_ratios=[2,2,1.5],hspace=.13)
    axes=[fig.add_subplot(grid[i]) for i in range(3)]
    cs=sorted({s for r in rows for s in r['verified_joint_cs'].split(',') if s})
    rings={s:plt.cm.tab10(i%10) for i,s in enumerate(cs)}
    finite=[regional.p_display(r['eur_p']) for r in rows if r['eur_p']!='' and float(r['eur_p'])>0]
    cap=max([1]+finite)*1.05
    exported=[]
    for panel,(axis,field) in enumerate(zip(axes[:2],['eur_p','joint_pip'])):
        observed=[r for r in rows if r[field]!='']
        values=[regional.p_display(r[field]) if panel==0 else float(r[field]) for r in observed]
        values=[cap if v is None else v for v in values]
        xs=[int(r['position'])/1e6 for r in observed]
        colors=['#999999' if r['eur_r2']=='' else LD_COLORS[min(4,int(float(r['eur_r2'])*5))] for r in observed]
        axis.scatter(xs,values,c=colors,s=7,linewidths=0,rasterized=True)
        for r,x,y,color in zip(observed,xs,values,colors):
            if panel==1:
                for i,s in enumerate(filter(None,r['verified_joint_cs'].split(','))):
                    axis.scatter(x,y,s=90+i*25,facecolors='none',edgecolors=rings[s],linewidths=1.5,zorder=4)
            if r['variant_id']==anchor:
                axis.scatter(x,y,s=36,marker='D',c=color,edgecolors='black',linewidths=1.2,zorder=5)
            exported.append(dict(panel=letter,track='EUR association' if panel==0 else 'Joint PIP',
                **r,plotted_y=y,p_underflow_capped=(panel==0 and float(r[field])==0)))
        axis.axvline(pos/1e6,color='#AAAAAA',linestyle=':',linewidth=.7,zorder=0)
        axis.set_ylabel('EUR-like\n−log₁₀(P)' if panel==0 else 'Joint PIP',fontsize=9)
        axis.tick_params(axis='x',labelbottom=False)
    axes[1].set_ylim(-.02,1.02)
    lanes=gene_lanes(genes,start,end)
    for g,left,right,lane in lanes:
        axis=axes[2];axis.plot([left/1e6,right/1e6],[lane,lane],color='#555555',linewidth=1.8)
        axis.plot((right if g['strand']==1 else left)/1e6,lane,
                  marker='>' if g['strand']==1 else '<',color='#555555',markersize=5)
        axis.text(left/1e6,lane+.18,g.get('external_name',g['id']),fontsize=8.5,ha='left')
    axes[2].set_ylim(-.5,max([lane for _,_,_,lane in lanes]+[0])+1)
    axes[2].set_yticks([]);axes[2].spines['left'].set_visible(False)
    axes[2].set_xlabel(anchor.split(':')[0]+' position (Mb; GRCh38)',fontsize=9)
    for axis in axes:axis.set_xlim(start/1e6,end/1e6)
    axes[0].set_title(label,loc='left',fontsize=11,pad=54)
    axes[0].text(-.12,1.33,letter,transform=axes[0].transAxes,fontweight='bold',fontsize=15)
    handles=[Patch(color=c,label=l) for c,l in zip(LD_COLORS,['0–.2','.2–.4','.4–.6','.6–.8','.8–1'])]
    handles+=[Patch(color='#999999',label='NA')]
    handles+=[Line2D([],[],marker='o',linestyle='',markerfacecolor='none',color=rings[s],label=s) for s in cs]
    handles+=[Line2D([],[],marker='D',linestyle='',markerfacecolor='white',
                    markeredgecolor='black',markeredgewidth=1.2,label='Focal variant')]
    axes[0].legend(handles=handles,title='EUR-like r² / retained CS',loc='lower center',
                   bbox_to_anchor=(.5,1.01),ncol=4,fontsize=8,title_fontsize=9,
                   frameon=False,handlelength=1,columnspacing=.8)
    return exported


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--collect',action='store_true')
    a=p.parse_args()
    if not OUTPUT.is_dir():raise FileNotFoundError(OUTPUT)
    data=ov.panel_data([(anchor,label) for _,anchor,label in LOCI])
    # Match CSV representation used by the cached aggregate input checks.
    data=[{k:str(v) for k,v in row.items()} for row in data]
    regional_inputs=[]
    audit=ov.read(HERE/'multi_ancestry_finemapping_credible_sets.tsv')
    for region,anchor,label in LOCI:
        path=HERE/f'3004501_{region}_locuszoom_inputs.tsv'
        gene_path=HERE/f'3004501_{region}_GRCh38_public_genes.json'
        if a.collect:
            if not path.exists():regional.collect(region,anchor,path)
            if not gene_path.exists():fetch_genes(anchor,gene_path)
        if not path.exists() or not gene_path.exists():
            raise SystemExit('Final figure NOT generated: aggregate regional/gene inputs missing. Run this script with --collect.')
        rows=ov.read(path)
        expected=next(r['value'] for r in data if r['panel']=='d' and r['variant_id']==anchor and r['series']=='META')
        verified={r['cs_id'] for r in audit if r['trait']=='3004501' and r['region']==region
                  and r['ancestry']=='META' and r['status']=='verified'}
        validate_region(rows,region,anchor,expected,verified)
        genes=json.loads(gene_path.read_text())
        if genes['assembly']!='GRCh38':raise ValueError('Wrong gene assembly')
        regional_inputs.append((rows,genes['genes']))
    plt.rcParams.update({'font.family':'Arial','font.size':10,'axes.labelsize':10,
                         'axes.titlesize':11,'axes.linewidth':.7,'pdf.fonttype':42})
    fig=plt.figure(figsize=(13,11))
    grid=fig.add_gridspec(3,6,height_ratios=[1,1,1.8],hspace=.43,wspace=1.3,
                        left=.14,right=.98,bottom=.06,top=.96)
    axes=[fig.add_subplot(grid[0,i*2:i*2+2]) for i in range(3)]
    d=fig.add_subplot(grid[1,:]);y=np.arange(4)
    def numbers(panel,series):return [int(next(r['value'] for r in data if r['panel']==panel and r['series']==series and r['trait']==t)) for t in ov.TRAITS]
    reviewed=numbers('a','Reviewed');held=numbers('a','Held')
    axes[0].barh(y,reviewed,color='#3274A1',label='Reviewed')
    axes[0].barh(y,held,left=reviewed,color='#BBBBBB',label='Held')
    for i in y:axes[0].text(reviewed[i]+held[i]+2,i,f'{reviewed[i]}/{reviewed[i]+held[i]}',va='center',fontsize=8)
    axes[0].set_xlim(0,185);axes[0].legend(frameon=False,fontsize=7,loc='upper right')
    for offset,group,color,label in [(-.18,'EUR',ov.COLORS[3],'EUR-like'),(.18,'META',ov.COLORS[-1],'Joint')]:
        vals=numbers('b',group);axes[1].barh(y+offset,vals,height=.32,color=color,label=label)
        for i,v in enumerate(vals):axes[1].text(v+1,i+offset,str(v),va='center',fontsize=8)
    axes[1].set_xlim(0,112);axes[1].legend(frameon=False,fontsize=7,loc='upper right')
    vals=numbers('c','Joint-only');axes[2].barh(y,vals,color='#299B83')
    for i,v in enumerate(vals):axes[2].text(v+.2,i,str(v),va='center',fontsize=8)
    axes[2].set_xlim(0,17)
    for i,axis in enumerate(axes):
        axis.set_yticks(y,ov.LABELS if i==0 else []);axis.invert_yaxis()
        axis.set_xlabel(['Phenotype–windows','Reviewed phenotype–windows','Distinct phenotype–variant pairs'][i],fontsize=9)
        axis.set_title(['Analysis coverage','Windows with verified CS','Joint-only high PIP'][i],loc='left',pad=14)
        axis.text(-.15,1.08,'abc'[i],transform=axis.transAxes,fontweight='bold',fontsize=15)
    for j,(group,color) in enumerate(zip(ov.GROUPS,ov.COLORS)):
        vals=[ov.pip_value(next(r['value'] for r in data if r['panel']=='d' and r['variant_id']==v and r['series']==group)) for _,v,_ in LOCI]
        for i,val in enumerate(vals):
            x=i+(j-3)*.105
            if val is None:d.text(x,.025,'NA',rotation=90,ha='center',fontsize=7)
            else:
                d.bar(x,val,width=.095,color=color,label=(group+'-like' if group!='META' else 'Joint MultiSuSiE') if i==0 else None)
                if val==0:d.plot(x,0,marker='_',color=color,clip_on=False)
    d.axhline(.9,linestyle='--',color='#777777',linewidth=1)
    d.set_ylim(0,1);d.set_ylabel('PIP');d.set_xticks([0,1],[r[2] for r in LOCI])
    d.set_title('Selected glucose fine-mapping examples',loc='left',pad=28)
    d.text(-.045,1.13,'d',transform=d.transAxes,fontweight='bold',fontsize=15)
    d.legend(frameon=False,ncol=7,fontsize=8,loc='lower center',bbox_to_anchor=(.5,1.01))
    plotrows=[]
    for i,((region,anchor,label),(rows,genes)) in enumerate(zip(LOCI,regional_inputs)):
        plotrows+=draw_region(fig,grid[2,i*3:i*3+3],region,anchor,label,'ef'[i],rows,genes)
    for ext in ['png','pdf']:fig.savefig(OUTPUT/(STEM+'.'+ext),dpi=400,facecolor='white')
    plt.close(fig)
    write_rows(HERE/('four_traits_genome_SuSiE_MultiSuSiE_cov95_purity05_reviewed_overview'+'.plot_data.tsv'),data+plotrows)
    print('FINAL six-panel figure and plotting table written:',STEM)


if __name__=='__main__':main()
