import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.labelsize':8.5,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.titlesize':8.5,'axes.titlelocation':'left','axes.titleweight':'normal','axes.titlepad':4,
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':0.7,'lines.linewidth':1.1,'lines.markersize':3.2,'xtick.direction':'out','ytick.direction':'out',
 'figure.dpi':220,'savefig.bbox':'tight','savefig.pad_inches':0.03,'pdf.fonttype':42})
LS=[5,6,7,8,9,10]
COL={L:plt.cm.viridis(0.02+0.9*i/5) for i,L in enumerate(LS)}      # one colour per qubit number, all figures
MK={5:'o',6:'s',7:'^',8:'D',9:'v',10:'P'}                          # marker per qubit number (grayscale-safe)
OI=dict(blue='#0072B2',sky='#56B4E9',orange='#E69F00',verm='#D55E00',pink='#CC79A7',grey='#6e6e6e')
def letter(ax,t): ax.text(0,1,t,transform=ax.transAxes+ScaledTranslation(-34/72,5/72,ax.figure.dpi_scale_trans),fontweight='bold',fontsize=10.5,va='bottom',ha='left')
def Lhandles(Ls=LS,line=True): return [Line2D([],[],color=COL[L],marker=MK[L],ls='-' if line else '',ms=3.6,lw=1.2,label=f'$L={L}$') for L in Ls]
def top_legend(fig,handles,ncol,y=1.09): fig.legend(handles=handles,loc='upper center',ncol=ncol,frameon=False,bbox_to_anchor=(0.5,y),handlelength=1.8,columnspacing=1.3,handletextpad=0.4)
