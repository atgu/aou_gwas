from pathlib import Path
from metabolic_figure_style import baseline, legend, plt, save, source, title
from collections import Counter
from metabolic_figure_style import colors, marks, purple

lipids = {'3027114':'Total cholesterol','3007070':'HDL cholesterol','3044491':'Non-HDL cholesterol'}
groups=['AFR','AMR','EAS','EUR','MID','SAS','META']
cohorts=['Full cohort','Child-code controls','Child-code cases']
def group_label(g):
    return g if g=='META' else g+'-like'

def point(ax,r,y,j):
    x,l,h=[float(r[k]) for k in ['estimate','lower95','upper95']]
    ax.plot([l,h],[y,y],lw=1.35,color=colors[j])
    ax.plot(x,y,marks[j],ms=5,color=colors[j])

def draw_controls(fig,control):
    legend(fig,cohorts,(.5,.966),size=8.7)
    for i,t in enumerate([*lipids,'A10BJ']):
        x=(.016)+.5*(i%2)
        top=.91-(.453)*(i//2)
        title(fig,x,top,'abcd'[i]+'   '+lipids.get(t,'GLP-1 analogue prescription (parent A10BJ)'),size=9.5)
        ax=fig.add_axes([x+.083,top-.337,.372,.29])
        baseline(ax,int(i==3),8)
        ax.set_ylim(-.6,6.6)
        if i==3: ax.set_xticks([1,1.05,1.1,1.15])
        for k,g in enumerate(groups):
            y=6-k
            if g=='META': ax.axhspan(-.5,.5,color='#EDF3F6',zorder=-2)
            ax.text(-.04,y,group_label(g),va='center',ha='right',transform=ax.get_yaxis_transform(),
                    weight='bold' if g=='META' else 'normal',fontsize=8.5)
            for r in control:
                if (r['group'],r['trait'])!=(g,t): continue
                j=cohorts.index(r['cohort'])
                if r['status']=='available':
                    offset=.21
                    point(ax,r,y+(0 if i==3 else offset*(1-2*j)),j)
                else:
                    ax.text(.6,y,'Unavailable',ha='center',va='center',color='#65717B',transform=ax.get_yaxis_transform())
        ax.set_xlabel(('Odds ratio' if i==3 else 'Analysis-scale beta')+' (95% CI)',fontsize=8.5)

def draw_strata(strat,fig):
    letters='ef'
    title(fig,.016,.976,letters[0]+'   Cholesterol by GLP-1 analogue prescription status',size=9.5)
    title(fig,.521,.976,letters[1]+'   GLP-1 analogue prescription by disease status',size=9.5)
    fig.text(.016,.896,'Cross-group META  ·  G allele of chr11:75752734:T:G',fontsize=8.5)
    fig.text(.521,.896,'Cross-group META  ·  A10BJ child-code union',fontsize=8.5)
    order=['full_cohort','T2D_cases','T2D_controls','obesity_cases','obesity_controls','both','T2D_only','obesity_only','neither']
    strata=['Full cohort','T2D cases','T2D controls','Obesity cases','Obesity controls','Both diseases','T2D only','Obesity only','Neither disease']
    for i in range(2):
        ax=fig.add_axes([.158+.49*i,.127,.158,.68])
        baseline(ax,i,8)
        ax.set_ylim(-.55,8.65 if i else 11.55)
        ax.set_xlabel('Odds ratio' if i else 'Analysis-scale beta',fontsize=8.5,labelpad=4)
        ax.text(1.055,1.025,('OR' if i else 'Beta')+' (95% CI)',transform=ax.transAxes,fontsize=8,weight='bold')
        subset=[r for r in strat if r['panel']=='ef'[i]]
        subset.sort(key=lambda r:order.index(r['stratum']) if i else list(lipids).index(r['trait'])*3+cohorts.index(r['cohort']))
        for idx,r in enumerate(subset):
            j=0 if i else idx%3
            y=8-idx if i else 10-idx-idx//3
            if i and idx in (1,3,5) or not i and j==0 and idx:
                ax.axhline(y+(.5 if i else 1.48),xmin=-.87,xmax=1.98,clip_on=False,color='#DCE3E7',lw=.65)
            if not i and j==0:
                ax.text(-.89,y+.82,lipids[r['trait']],weight='bold',transform=ax.get_yaxis_transform(),fontsize=8.5)
            ax.text(-.07,y,strata[idx] if i else cohorts[j],ha='right',va='center',transform=ax.get_yaxis_transform(),fontsize=8.25)
            if i:
                ax.plot([float(r['lower95']),float(r['upper95'])],[y,y],lw=1.35,color=purple)
                ax.plot(float(r['estimate']),y,'D',ms=4.5,color=purple)
            else:
                point(ax,r,y,j)
            est,l,h=[float(r[k]) for k in ('estimate','lower95','upper95')]
            ax.text(1.055,y,f'{est:.3f} ({l:.3f}, {h:.3f})'.replace('-','−'),transform=ax.get_yaxis_transform(),va='center',fontsize=7.8)

def plot(rows):
    control=[r for r in rows if r['panel'] in 'abcd']
    strat=[r for r in rows if r['panel'] in 'ef']
    assert Counter(r['panel'] for r in control)==dict(a=14,b=14,c=14,d=7)
    assert Counter(r['panel'] for r in strat)==dict(e=9,f=9)
    assert all(r['variant']=='chr11:75752734:T:G' and r['effect_allele']=='G' for r in control+strat)
    fig=plt.figure(figsize=(8,9.7),dpi=144)
    top,bottom=fig.subfigures(2,1,height_ratios=[5.55,4.15],hspace=0)
    draw_controls(top,control)
    draw_strata(strat,bottom)
    return fig

if __name__ == '__main__':
    save(plot(source('metabolic_cross_phenotype_controls_and_stratified')),Path(__file__).stem)
