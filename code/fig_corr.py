"""Correlated-error figure: n_eff by error model, threshold gain vs L, success curves at L=8."""
import json,pickle,numpy as np
from figstyle import *
S=pickle.load(open('main_an.pkl','rb'))['S']; N=json.load(open('corr_neff.json')); R=json.load(open('corr_results.json'))
fig,ax=plt.subplots(1,3,figsize=(7.1,2.1),gridspec_kw=dict(wspace=0.45,width_ratios=[1,1.05,1.05]))
C=dict(indep='#222222',shared=OI['verm'],pair_p1=OI['blue'],pair_m1=OI['pink'])
lab=dict(indep='independent',shared='identical gates share',pair_p1=r'matched pairs $\rho=+1$',pair_m1=r'matched pairs $\rho=-1$')
Ls=np.arange(5,19); a=ax[0]
for k,m in zip(['indep','pair_m1','pair_p1','shared'],['o','^','s','D']):
    a.plot(Ls,[N[str(l)][k] for l in Ls],marker=m,color=C[k],ms=2.8,lw=1,label=lab[k])
a.set_yscale('log'); a.set_xlabel('qubits $L$'); a.set_ylabel(r'effective gate number $n_{\rm eff}$'); a.legend(frameon=False,fontsize=7.4,loc='upper left',ncol=1,handlelength=1.4,borderpad=0.1,labelspacing=.25)
a.set_ylim(5,2600); a.axhline(16,color=OI['grey'],lw=.6,ls=':'); a.text(18.2,6.0,r'saturates at $\approx16$',color=OI['verm'],fontsize=7.6,ha='right',va='bottom'); letter(a,'a')
a=ax[1]; Lk=sorted(int(l) for l in R)
for key,k,mk in [('shared','shared','D'),('pair+1.0','pair_p1','s'),('pair-1.0','pair_m1','^')]:
    xs=[l for l in Lk if key in R[str(l)]]; r=np.array([R[str(l)][key]['ratio_vs_indep'] for l in xs]); ci=np.array([R[str(l)][key]['ratio_ci'] for l in xs])
    a.errorbar(xs,r,yerr=[r-ci[:,0],ci[:,1]-r],fmt=mk+'-',color=C[k],ms=3,lw=1,capsize=1.5,elinewidth=.7)
    a.plot(xs,[np.sqrt(N[str(l)]['indep']/N[str(l)][k]) for l in xs],ls='--',color=C[k],lw=.9,alpha=.8)
a.axhline(1,color=OI['grey'],lw=.6); a.set_xlabel('qubits $L$'); a.set_ylabel(r'threshold gain $\delta_c/\delta_c^{\rm indep}$'); a.set_xlim(4.6,9.4)
from matplotlib.lines import Line2D
a.legend(handles=[Line2D([],[],color='k',marker='o',ms=2.8,lw=1,label='simulation (95% CI)'),Line2D([],[],color='k',ls='--',lw=.9,label=r'first-order $\sqrt{n_{\rm eff}^{\rm ind}/n_{\rm eff}}$')],frameon=False,fontsize=7.4,loc='upper left',handlelength=1.8,borderpad=0.1)
a.set_ylim(0.75,2.75); letter(a,'b')
a.annotate('$\\mathbf{1.68\\times}$ at $L=9$\n[1.51, 1.88]',xy=(8.92,1.72),xytext=(4.85,1.95),fontsize=7.8,color=OI['verm'],va='center',arrowprops=dict(arrowstyle='->',color=OI['verm'],lw=.8,shrinkA=2,shrinkB=3))
a=ax[2]; L=8; d=S[L]; a.plot(d['df']/d['cvc'],d['curve'],color=C['indep'],lw=1,label='independent')
for key,k,mk in [('shared','shared','D'),('pair+1.0','pair_p1','s'),('pair-1.0','pair_m1','^')]:
    v=R[str(L)][key]; x=np.array(v['F'])*v['dcp']/d['cvc']; a.plot(x,v['cvpts'],marker=mk,ls='-',color=C[k],ms=2.6,lw=.8,label=lab[k])
a.legend(frameon=False,fontsize=7.2,loc='upper right',handlelength=1.4,borderpad=0.1,labelspacing=.2) if False else None
a.axhline(.25,color=OI['grey'],lw=.6,ls=':'); a.axvline(1,color=OI['grey'],lw=.6,ls=':'); a.set_xlim(0.3,2.2); a.set_ylim(0,0.53)
a.set_xlabel(r'$\delta/\delta_c^{\rm indep}$ ($L=8$)'); a.set_ylabel(r'mean success $\overline{P_0}$'); letter(a,'c')
for x,t in zip(ax,['Shared errors cap $n_{\\rm eff}$','Threshold gain','$L=8$ success curves']): x.set_title(t,fontsize=8)
fig.savefig('Fcorr.pdf'); fig.savefig('Fcorr.png',dpi=200); print('ok')
