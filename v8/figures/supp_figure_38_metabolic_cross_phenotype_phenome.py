from pathlib import Path
from metabolic_figure_style import baseline, legend, plt, save, source, title
from collections import defaultdict
from matplotlib.ticker import MaxNLocator
from metabolic_figure_style import colors, green, marks, purple

def plot(rows):
    data=defaultdict(list)
    coloc=defaultdict(dict)
    for r in rows:
        if r['panel']=='a':
            coloc[r['region'],r['group']][float(r['p12'])]=float(r['probability'])
        else:
            data[r['panel']].append(r)
    assert len(coloc)==5 and all(set(x)=={1e-5,1e-6} for x in coloc.values())
    assert [len(data[k]) for k in 'bcdef']==[4,17,17,92,56]
    fig=plt.figure(figsize=(11.69,9.65),dpi=144)
    title(fig,.015,.984,'a   Obesity–T2D colocalization',size=9.4)
    legend(fig,['Standard prior','Stricter prior'],(.13,.939),[green,purple],7.5)
    ax=fig.add_axes([.108,.735,.131,.165])
    baseline(ax,.8,7)
    ax.set(xlim=(-.025,1.035),ylim=(-.5,4.5),xticks=[0,.25,.5,.75,1])
    for j,((loc,g),vals) in enumerate(coloc.items()):
        y=4-j
        ax.text(-.06,y,loc.replace('_region','')+' ('+g+'-like)',ha='right',va='center',fontsize=7.2)
        a,b=vals[1e-5],vals[1e-6]
        ax.plot([a,b],[y,y],color='#9CA5AB',lw=1)
        for x,m,c in [(a,'o',green),(b,'s',purple)]:
            ax.plot(x,y,m,color=c,ms=4.3,mec='white',mew=.35)
    fig.text(.127,.683,'Posterior probability of a shared causal variant (PP.H4)',ha='center',fontsize=7)
    legend(fig,['Log odds ratio','Analysis-scale beta'],(.376,.65),size=8)
    for k,x,w,top,bot,name in [('b',.257,.23,.984,.756,'DGAT2/MOGAT2'),('c',.503,.232,.984,.659,'SLC39A8'),
                              ('d',.749,.237,.984,.659,'GNPDA2'),('e',.015,.474,.601,.063,'FTO'),('f',.509,.477,.601,.063,'TCF7L2')]:
        rs=data[k]
        ncols=2 if k in 'ef' else 1
        n=len(rs)//ncols
        title(fig,x,top,k+'   '+name+' region',rs[0]['variant']+'; n = '+str(len(rs)),9.4)
        lo=min(0,min(float(r['lower95']) for r in rs))
        hi=max(0,max(float(r['upper95']) for r in rs))
        for col in range(ncols):
            left=x+col*(w+.012)/ncols
            width=(w-.016*(ncols-1))/ncols
            frac=.66 if k in 'ef' else .62
            ax=fig.add_axes([left+width*frac,bot,width*(1-frac),top-bot-.05])
            baseline(ax,0,6.8)
            ax.xaxis.set_major_locator(MaxNLocator(3,steps=[1,2,5,10],prune='both'))
            ax.set(xlim=(lo-.07*(hi-lo),hi+.07*(hi-lo)),ylim=(-.65,n-.35))
            ax.set_xlabel('Effect (95% CI)',fontsize=7.1,labelpad=1)
            for i,r in enumerate(rs[col*n:(col+1)*n]):
                y=n-1-i
                j=int(r['trait_type']=='continuous')
                ax.errorbar(float(r['beta']),y,xerr=1.96*float(r['se']),fmt=marks[j],ms=3.1,
                            color=colors[j],lw=.85)
                t=ax.text(-.045,y,r['display_label'],transform=ax.get_yaxis_transform(),
                          va='center',ha='right',fontsize=7 if k=='e' else 7.6)
                allowed=width*frac*fig.bbox.width-6
                t.set_fontsize(min(t.get_fontsize(),t.get_fontsize()*allowed/t.get_window_extent().width))
                assert t.get_fontsize()>=6.35, r['display_label']
    return fig

if __name__ == '__main__':
    save(plot(source('metabolic_cross_phenotype_phenome')),Path(__file__).stem)
