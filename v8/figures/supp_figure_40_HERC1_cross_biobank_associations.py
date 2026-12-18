from pathlib import Path
from metabolic_figure_style import baseline, legend, plt, save, source, title
from statistics import NormalDist
from matplotlib.ticker import MaxNLocator
from metabolic_figure_style import colors, marks

def plot(rows):
    assert len(rows)==9 and [r['cohort'] for r in rows]==['AoU','UKB','META']*3
    limit=-NormalDist().inv_cdf(6.7e-7/2)
    fig=plt.figure(figsize=(6,4))
    title(fig,.024,.973,'HERC1   |   Predicted loss-of-function burden',size=11)
    legend(fig,['All of Us','UK Biobank','Cross-biobank META'],(.48,.88),size=8.5)
    ax=fig.add_axes([.278,.143,.55,.65])
    baseline(ax,0,8)
    extent=max(limit,max(abs(float(r['signed_Z'])) for r in rows))+1
    ax.set(xlim=(-extent,extent),ylim=(-.75,10.75))
    ax.xaxis.set_major_locator(MaxNLocator(9,integer=True))
    ax.set_xlabel('Signed burden Z-score',fontsize=9,labelpad=4)
    for x in (-limit,limit): ax.axvline(x,ls='--',color='#A54459',lw=1)
    ax.text(1.04,1.015,'Two-sided P',transform=ax.transAxes,weight='bold',fontsize=8.5)
    for i,r in enumerate(rows):
        r={**r,'signed_Z':float(r['signed_Z']),'P':float(r['P'])}
        j=i%3
        y=10-i-i//3
        if j==0:
            ax.text(-.46,y-1,r['trait'],transform=ax.get_yaxis_transform(),weight='bold',fontsize=8.5,va='center')
            if i: ax.axhline(y+1,xmin=-.46,xmax=1.26,clip_on=False,color='#DCE3E7',lw=.7)
        ax.text(-.03,y,r['cohort'],transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=8.5)
        ax.plot([0,r['signed_Z']],[y,y],color=colors[j],lw=1.2)
        ax.plot(r['signed_Z'],y,marks[j],color=colors[j],ms=5)
        ax.text(1.04,y,format(r['P'],'.3g'),transform=ax.get_yaxis_transform(),va='center',fontsize=8.5)
    return fig


if __name__ == '__main__':
    save(plot(source('HERC1_cross_biobank_associations')),Path(__file__).stem)
