"""Fig. 1 (circuit): (a) compiled Grover iteration drawn from cg.grover_gates, (b) the controlled-Rx block T_n drawn from cg.toffoli,
(c,d) measured oracle/diffusion mirror of the gate sensitivities.  All gate lists come from the simulation code; nothing is placed by hand."""
import sys; sys.path.insert(0,'.')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Circle,FancyBboxPatch
from fractions import Fraction
from cg import grover_gates,toffoli,PI
from neff import Dk
from runR import structure
FS=8.0   # base font size; every text in the figure is >= 7.5 pt at final width (7.09 in)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':FS,'pdf.fonttype':42,'mathtext.default':'it','axes.linewidth':.8})
INK='#1a1a1a'; BLUE='#0072B2'; ORG='#D55E00'; GREY='#555555'; PB='#D9EAF7'; PO='#FCE2CE'
L=4; g=grover_gates(L); n=L; _,o,d,_,_=structure(L)
W,H=7.09,4.45
fig=plt.figure(figsize=(W,H))
def head(ax,x,y,letter,text):
    ax.text(x,y,letter,fontweight='bold',fontsize=11,va='bottom',ha='left'); ax.text(x+0.045*0+0.0,y,'',fontsize=1)
    ax.text(x+1.05,y+0.02,text,fontsize=FS+0.5,va='bottom',ha='left')
# ================= (a) one compiled iteration
axa=fig.add_axes([0.01,0.675,0.98,0.30]); axa.set_xlim(-1.3,31.5); axa.set_ylim(5.55,-1.05); axa.axis('off')
ys={q:q*1.0+0.55 for q in range(n)}
for q in range(n):
    axa.plot([0.35,31],[ys[q]]*2,color=INK,lw=.8,zorder=1); axa.text(-1.15,ys[q],f'$q_{q}$',ha='left',va='center',fontsize=FS+.5)
free=[0.9]*n; k=0; ob=o[-1]+1+(L-1)+2
def sbox(q,x,lab):
    axa.add_patch(Rectangle((x-.38,ys[q]-.3),.76,.6,fc='white',ec=INK,lw=.8,zorder=3)); axa.text(x,ys[q],lab,ha='center',va='center',fontsize=FS,zorder=4)
bx={}; divx=None
for kk,x in enumerate(g):
    if kk==ob:
        bar=max(free)+0.15; free=[bar+0.35]*n; divx=bar; axa.plot([bar]*2,[0.0,4.0],color=GREY,lw=.9,ls=(0,(2.5,2.5)),zorder=1)
    if x[0]=='s':
        q=x[1]; xx=free[q]; sbox(q,xx,x[2]); free[q]+=1.0
    else:
        if kk in (o[0],d[0]):
            xx=max(free)+0.1; w=5.2; ec,fc=(BLUE,PB) if kk==o[0] else (ORG,PO)
            axa.add_patch(Rectangle((xx,-0.02),w,4.12,fc=fc,ec=ec,lw=1.2,zorder=2))
            axa.text(xx+w/2,1.35,f'$T_{L}$',ha='center',va='center',fontsize=FS+5,color=ec,zorder=4,fontweight='bold')
            axa.text(xx+w/2,2.75,f'{len(o)} controlled-$R_x$\nrotations (see b)',ha='center',va='center',fontsize=FS,color=ec,zorder=4,linespacing=1.25)
            free=[xx+w+0.15]*n; bx[kk]=(xx,xx+w)
x_start=0.55; x_end=max(free)-0.25
axa.annotate('',xy=(divx-.15,4.62),xytext=(x_start,4.62),arrowprops=dict(arrowstyle='-',color=BLUE,lw=1.3))
axa.plot([x_start,x_start],[4.48,4.62],color=BLUE,lw=1.3); axa.plot([divx-.15]*2,[4.48,4.62],color=BLUE,lw=1.3)
axa.text((x_start+divx)/2,5.12,'oracle   $U_w=A^{\\dagger}T_{%d}A$'%L,ha='center',va='center',color=BLUE,fontsize=FS+1)
axa.plot([divx+.15,x_end],[4.62]*2,color=ORG,lw=1.3); axa.plot([divx+.15]*2,[4.48,4.62],color=ORG,lw=1.3); axa.plot([x_end]*2,[4.48,4.62],color=ORG,lw=1.3)
axa.text((divx+x_end)/2,5.12,'diffusion   $U_s=B^{\\dagger}T_{%d}B$'%L,ha='center',va='center',color=ORG,fontsize=FS+1)
zx=x_end+0.35; axa.add_patch(Rectangle((zx,ys[0]-.3),2.9,.6,fc='white',ec=GREY,lw=.9,ls=(0,(3,2)),zorder=3)); axa.text(zx+1.45,ys[0],r'$e^{-i\kappa Z_0}$',ha='center',va='center',fontsize=FS-.3,color=GREY,zorder=4)
axa.text(zx+1.45,ys[0]+.45,'optional\ncorrection',ha='center',va='top',fontsize=FS-.3,color=GREY,linespacing=1.15)
axa.text(-1.3,-1.0,'a',fontweight='bold',fontsize=11,va='bottom'); axa.text(0.0,-1.0,f'One compiled Grover iteration, $L={L}$ (the simulations use the same gate lists for $L=5$--$10$)',fontsize=FS+.5,va='bottom')
# ================= (b) the block T_n
axb=fig.add_axes([0.01,0.425,0.98,0.205]); T=toffoli(n); m=len(T); axb.set_xlim(-0.4,m+0.75); axb.set_ylim(n-0.15,-1.25); axb.axis('off')
for q in range(n):
    axb.plot([0.45,m+0.55],[q]*2,color=INK,lw=.8,zorder=1); axb.text(-0.3,q,f'$q_{q}$',va='center',ha='left',fontsize=FS+.5)
for j,(c,t,a) in enumerate(T,1):
    x=j+0.15; c-=1; t-=1; axb.plot([x,x],[c,t],color=INK,lw=1.0,zorder=2); axb.add_patch(Circle((x,c),.11,fc=INK,ec=INK,zorder=3))
    axb.add_patch(Rectangle((x-.36,t-.22),.72,.44,fc='white',ec=INK,lw=.8,zorder=3)); axb.text(x,t,'$R_x$',ha='center',va='center',fontsize=FS-.5,zorder=4)
    fr=Fraction(a/PI).limit_denominator(8); lab=('\u2212' if fr<0 else '')+(str(abs(fr.numerator)) if abs(fr.denominator)==1 else f'{abs(fr.numerator)}/{fr.denominator}')
    axb.text(x,-0.45,lab,ha='center',va='center',fontsize=FS-.3,color=GREY)
axb.text(-0.4,-1.3,'b',fontweight='bold',fontsize=11,va='bottom')
axb.text(0.4,-1.3,f'Block $T_{L}$: {m} controlled rotations, in time order',fontsize=FS+.5,va='bottom')
axb.text(m+0.55,-1.3,'dot: control    box: target    number: angle $a/\\pi$ of $R_x(a)=e^{-ia(I-X)/2}$',fontsize=FS-.3,va='bottom',ha='right',color=GREY)
# ================= (c) mirror: scatter
L2=8; g2,o2,d2,_,_=structure(L2); D,_=Dk(L2,g2)
axc=fig.add_axes([0.085,0.10,0.375,0.255]); axc.plot([-.55,.85],[-.55,.85],color=GREY,lw=1.0,ls='--',zorder=1); axc.plot(D[o2],-D[d2],'o',color=BLUE,ms=4.8,mfc='white',mew=1.2,zorder=3)
axc.set_xlim(-.55,.85); axc.set_ylim(-.55,.85)
axc.set_xlabel('oracle sensitivity  $D^{(o)}_j$',fontsize=FS); axc.set_ylabel('$-D^{(d)}_j$   (diffusion)',fontsize=FS); axc.spines[['top','right']].set_visible(False); axc.tick_params(labelsize=FS-.5,width=.8)
axc.text(-0.21,1.14,'c',transform=axc.transAxes,fontweight='bold',fontsize=11); axc.text(-0.12,1.14,'$L=8$: each of the 85 gate pairs obeys $D^{(d)}=-D^{(o)}$',transform=axc.transAxes,fontsize=FS+.3)
axc.text(0.80,0.0,'$y=x$',fontsize=FS-.5,color=GREY,ha='right',va='top')
# ================= (d) residual vs L
Ls=np.arange(4,15); mx=[];mo=[]
for LL in Ls:
    gg,oo,dd,_,_=structure(LL); DD,_=Dk(LL,gg); mx.append(np.abs(DD[oo]+DD[dd]).max()); mo.append(np.abs(DD[oo]).max())
axd=fig.add_axes([0.605,0.10,0.375,0.255]); axd.semilogy(Ls,mx,'s-',color='k',ms=4.2,lw=1.3); axd.semilogy(Ls,mo,'o-',color=GREY,ms=4.2,lw=1.3)
axd.semilogy(Ls,2/np.sqrt(2.0**Ls),'--',color=GREY,lw=1.0); axd.set_ylim(3e-6,15); axd.set_xlim(3.6,14.4); axd.set_xlabel('number of qubits  $L$',fontsize=FS); axd.set_ylabel('largest gate-pair value',fontsize=FS)
axd.spines[['top','right']].set_visible(False); axd.tick_params(labelsize=FS-.5,width=.8); axd.set_xticks([4,6,8,10,12,14]); axd.set_yticks([1e-4,1e-2,1]); axd.set_yticklabels(['$10^{-4}$','$10^{-2}$','$10^{0}$'])
axd.text(14.3,1.5,'$\\max_j|D^{(o)}_j|$ (oracle alone)',ha='right',va='bottom',fontsize=FS-.3,color=GREY)
axd.text(14.3,1.2e-4,'$\\max_j|D^{(o)}_j+D^{(d)}_j|$ (pair sum)',ha='right',va='top',fontsize=FS-.3,color='k')
axd.text(10.2,0.02,'ref. $2/\\sqrt{N}$',ha='left',va='top',fontsize=FS-.5,color=GREY)
axd.text(-0.24,1.14,'d',transform=axd.transAxes,fontweight='bold',fontsize=11); axd.text(-0.16,1.14,'pair sum shrinks as $2^{-L}$; oracle alone does not',transform=axd.transAxes,fontsize=FS+.3)
fig.savefig('Fcirc.pdf'); fig.savefig('Fcirc.png',dpi=170); print('ok')
np.savez('circ_mirror.npz',L=Ls,mx=mx,mo=mo)
