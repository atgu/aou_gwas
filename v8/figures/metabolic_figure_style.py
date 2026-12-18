"""Shared styles and local aggregate table reader for the metabolic figures."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from matplotlib.font_manager import fontManager

V8 = Path(__file__).resolve().parents[1]
DATA = V8/'results/data/metabolic_cross_phenotype'
OUT = V8.parents[2]/'aou_v8/figures/supplement'

def source(name):
    with (DATA/(name+'.tsv')).open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))

blue,orange,green,purple = '#0072B2','#CF5600','#007960','#77439A'
colors = [blue,orange,green]
marks = ['o','s','^']
for font in Path('/System/Library/Fonts/Supplemental').glob('Arial*.ttf'):
    fontManager.addfont(font)
mpl.rcParams.update({'font.family':['Arial','DejaVu Sans'],'font.size':9,'pdf.fonttype':42,
                     'axes.spines.top':False,'axes.spines.left':False,'axes.spines.right':False,
                     'axes.linewidth':.6,'text.color':'#182634','axes.labelcolor':'#182634'})

def save(fig,name):
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    for axis in fig.axes:
        for tick in axis.xaxis.get_major_ticks():
            if not axis.get_xlim()[0] <= tick.get_loc() <= axis.get_xlim()[1]: tick.label1.set_visible(False)
    for t in fig.findobj(mpl.text.Text):
        if t.get_visible() and t.get_text() and t.get_transform()!=mpl.transforms.IdentityTransform():
            b=t.get_window_extent(renderer)
            if b.width and b.height and not (fig.bbox.contains(b.x0-1,b.y0-1) and fig.bbox.contains(b.x1+1,b.y1+1)):
                raise ValueError(('outside page',t.get_text(),b))
    fig.savefig(OUT/(name+'.pdf'))
    fig.savefig(OUT/(name+'.png'),dpi=450)
    plt.close(fig)
    print(name,fig.get_size_inches())

def legend(fig,labels,loc,cols=colors,size=9):
    fig.legend([Line2D([],[],color=c,marker=m,ls='none',ms=size*.68) for c,m in zip(cols,marks)],labels,
               frameon=False,loc='center',bbox_to_anchor=loc,ncol=len(labels),fontsize=size,
               handletextpad=.22,columnspacing=1.3,borderaxespad=0)

def baseline(ax,x=0,size=8):
    ax.axvline(x,color='#88929A',ls=(0,(3,3)),lw=.75,zorder=0)
    ax.set_yticks([])
    ax.tick_params(length=2.5,labelsize=size,pad=2)
    ax.xaxis.set_major_locator(MaxNLocator(4))

def title(fig,x,y,label,subtitle='',size=10):
    fig.text(x,y,label,weight='bold',va='top',fontsize=size)
    if subtitle:
        fig.text(x,y-.023,subtitle,va='top',fontsize=size*.82,color='#425163')
