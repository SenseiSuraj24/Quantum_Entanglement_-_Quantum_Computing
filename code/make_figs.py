import sys; sys.path.insert(0,'.')
import numpy as np, pickle, json, glob
from figstyle import *
d=pickle.load(open('main_an.pkl','rb')); S=d['S']; FIT=d['fits']; Ls=sorted(S)
# ---------------- Fig 1
fig,ax=plt.subplots(1,2,figsize=(7.1,2.05),gridspec_kw={'wspace':0.30,'width_ratios':[1.5,1]}); a,b=ax
for L in Ls:
    s=S[L]; a.semilogx(s['df'],s['curve'],color=COL[L],lw=1.1); a.fill_between(s['df'],s['lo'],s['hi'],color=COL[L],alpha=0.18,lw=0)
    a.plot(s['dl'],s['direct_pts'],ls='',marker=MK[L],ms=2.6,mfc='white',mec=COL[L],mew=0.7)
    ci=np.nanpercentile(s['boot']['cv_char'],[2.5,97.5]); a.errorbar(s['cvc'],0.25,xerr=[[s['cvc']-ci[0]],[ci[1]-s['cvc']]],fmt='o',ms=4,color=COL[L],mec='k',mew=0.6,capsize=1.5,elinewidth=0.9,zorder=5)
a.axhline(0.25,color='k',lw=0.6,ls=':'); a.axhline(0.5,color=OI['grey'],lw=0.6,ls='-.')
a.text(1.2,0.255,r'$\overline{P_0}=1/4$',fontsize=7.8,ha='right',va='bottom'); a.text(1.2,0.505,r'ideal ($\delta=0$): 1/2',fontsize=7.8,ha='right',va='bottom',color=OI['grey'])
a.set_xlabel(r'systematic error strength $\delta$ (rad)'); a.set_ylabel(r'disorder-averaged $\overline{P_0}$'); a.set_ylim(0,0.58); a.set_xlim(0.009,1.5); letter(a,'a')
for L in Ls: b.semilogx(S[L]['df']/S[L]['pred_c'],S[L]['curve'],color=COL[L],lw=1.1)
b.axhline(0.25,color='k',lw=0.6,ls=':'); b.axvline(1,color=OI['grey'],lw=0.6,ls=':'); b.set_xticks([0.3,1,3]); b.set_xticklabels(['0.3','1','3']); b.minorticks_off()
b.set_xlabel(r'$\delta/\delta_c^{\rm M4}$'); b.set_ylabel(r'$\overline{P_0}$'); b.set_ylim(0,0.58); letter(b,'b')
a.set_title(r'Success probability falls to 1/4 at a threshold $\delta_c(L)$'); b.set_title(r'Collapse in units of predicted $\delta_c$')
h=Lhandles()+[Line2D([],[],marker='o',color='w',mfc='grey',mec='k',ms=4,label=r'extracted $\delta_c$ (95% CI)'),Line2D([],[],marker='o',ls='',mfc='w',mec='grey',ms=3,label='direct average')]
top_legend(fig,h,4,1.24); fig.savefig('F1_sweep.png'); fig.savefig('F1_sweep.pdf'); plt.close(fig)
# ---------------- Fig 2
Lv=np.array(Ls,float); y=np.array([S[L]['cvc'] for L in Ls]); lo=np.array([np.nanpercentile(S[L]['boot']['cv_char'],2.5) for L in Ls]); hi=np.array([np.nanpercentile(S[L]['boot']['cv_char'],97.5) for L in Ls])
A1=FIT['L>=7']['fits']['M1']['p']['A']; A2=FIT['L>=7']['fits']['M2']['p']
Lg=np.arange(4,20.01,0.25); th=lambda L:np.arcsin(2**(-L/2)); NE={int(k):v[0] for k,v in json.load(open('neff_table.json')).items()}; Lm=np.array(sorted(NE))
m1=lambda L:A1*L**-0.5*2**(-L/2); m2=lambda L:A2['A']*L**-A2['alpha']*2**(-L/2); m3=lambda L:11.32*th(L)/np.sqrt(NE[int(L)])
comp=lambda L,v:v*2**(L/2)*np.sqrt(L)
fig,ax=plt.subplots(1,3,figsize=(7.1,2.35),gridspec_kw={'wspace':0.45})
ST=dict(M1=dict(color=OI['grey'],ls='--'),M2=dict(color=OI['orange'],ls=':'),M3=dict(color=OI['blue'],ls='-'),M4=dict(color=OI['sky'],ls='-.'))
ax[0].semilogy(Lg,m1(Lg),lw=1.2,**ST['M1']); ax[0].semilogy(Lg,m2(Lg),lw=1.4,**ST['M2']); ax[0].semilogy(Lm,[m3(l) for l in Lm],lw=1.2,**ST['M3'])
ax[0].errorbar(Lv,y,yerr=[y-lo,hi-y],fmt='o',ms=3.4,color='k',capsize=1.5,elinewidth=0.8); ax[0].set_ylabel(r'threshold $\delta_c$ (rad)'); ax[0].set_xlim(4,20.5)
ax[1].plot(Lm,[comp(l,m3(l)) for l in Lm],lw=1.2,**ST['M3']); ax[1].axhline(A1,lw=1.2,**ST['M1']); ax[1].plot(Lg,comp(Lg,m2(Lg)),lw=1.4,**ST['M2'])
ax[1].errorbar(Lv,comp(Lv,y),yerr=[comp(Lv,y)-comp(Lv,lo),comp(Lv,hi)-comp(Lv,y)],fmt='o',ms=3.4,color='k',capsize=1.5,elinewidth=0.8); ax[1].set_ylabel(r'$\delta_c\,2^{L/2}\sqrt{L}$'); ax[1].set_xlim(4,20.5)
pg=np.array([S[L]['pred_g'] for L in Ls]); pc=np.array([S[L]['pred_c'] for L in Ls])
for nm,v,mk in (('M1',m1(Lv),'s'),('M2',m2(Lv),'o'),('M3',pg,'^'),('M4',pc,'v')): ax[2].plot(Lv,100*np.log(v/y),marker=mk,ms=3.2,lw=1.0,**ST[nm])
ax[2].axhline(0,color='k',lw=0.5); ax[2].set_ylabel(r'$100\,\ln(\delta_c^{\rm model}/\delta_c^{\rm exact})$')
for i,x in enumerate(ax): x.set_xlabel('qubits $L$'); letter(x,'abc'[i])
for x,t in zip(ax,[r'Threshold against $L$',r'Compensated threshold','Model error (0 = exact)']): x.set_title(t)
ax[0].set_xticks([5,10,15,20]); ax[1].set_xticks([5,10,15,20]); ax[2].set_xticks([5,6,7,8,9,10])
h=[Line2D([],[],marker='o',color='k',ls='',ms=3.4,label='numerical (95% CI)'),Line2D([],[],label=r'M1 $A\,L^{-1/2}2^{-L/2}$ (fit)',**ST['M1']),Line2D([],[],label=r'M2 $A\,L^{-\alpha}2^{-L/2}$ (fit)',**ST['M2']),Line2D([],[],label=r'M3 parameter-free',**ST['M3']),Line2D([],[],label=r'M4 exact char. function',**ST['M4'])]
top_legend(fig,h,5,1.1); fig.savefig('F2_scaling.png'); fig.savefig('F2_scaling.pdf'); plt.close(fig)
# ---------------- Fig 3
PF=json.load(open('projfloq.json')); BK=json.load(open('bulk.json')); BO=json.load(open('bulk_obs.json')); N5=json.load(open('fig5_numbers.json'))
fig,ax=plt.subplots(1,3,figsize=(7.1,2.3),gridspec_kw={'wspace':0.50})
for L in [5,6,7,8]:
    r=np.array(BK[str(L)]); ax[0].semilogy(r[:,0],r[:,1],marker=MK[L],color=COL[L],lw=1.1)
    ax[0].plot(S[L]['cvc']/S[L]['pred_g'],BO[str(L)],marker=MK[L],ms=5.5,mfc='white',mec=COL[L],mew=1.2,ls='')
ax[0].set_xlabel(r'$\delta/\delta_c^{\rm M3}$'); ax[0].set_ylabel(r'bulk probability $\overline{P}_{\rm bulk}$'); ax[0].set_xlim(0.45,2.1)
Pm=[PF[str(L)]['rabi_z']['rms'] for L in Ls]; Pp=[PF[str(L)]['proj']['rms'] for L in Ls]
ax[1].semilogy(Ls,Pm,'s-',color=OI['grey'],label=r'additive, $b_z$ only'); ax[1].semilogy(Ls,N5['gen_rms'],'^-',color=OI['orange'],label=r'additive, $b_{x,y,z}$'); ax[1].semilogy(Ls,Pp,'o-',color=OI['blue'],label='projected Floquet')
ax[1].set_ylabel(r'rms error of $\overline{P_0}$'); ax[1].legend(frameon=False,loc='lower left',handlelength=1.6)
ax[2].plot(Ls,N5['exact_over_pred'],'o-',color='k',label=r'$\delta_c/\delta_c^{\rm M4}$'); ax[2].plot(Ls,N5['ratio_gap_exact'],'s--',color='k',mfc='w',label=r'$\delta_c/\delta_{\rm gap}$')
ax[2].axhline(1,color=OI['grey'],lw=0.6,ls=':'); ax[2].set_ylim(0,1.15); ax[2].text(8.0,0.76,r'$\delta_c/\delta_c^{\rm M4}$',fontsize=7.8,va='top'); ax[2].text(7.1,0.17,r'$\delta_c/\delta_{\rm gap}$',fontsize=7.8,va='top')
ax[2].set_ylabel('exact threshold ratio')
for i,x in enumerate(ax): letter(x,'abc'[i]); x.set_xlabel('qubits $L$' if i else x.get_xlabel())
for x,t in zip(ax,['Bulk leakage','Two-level model error','Exact threshold ratios']): x.set_title(t)
ax[1].set_xticks(Ls); ax[2].set_xticks(Ls)
h=Lhandles([5,6,7,8])+[Line2D([],[],marker='o',ls='',mfc='w',mec='k',ms=5,mew=1.1,label=r'at observed $\delta_c$')]
fig.legend(handles=h[:4],loc='upper left',ncol=4,frameon=False,bbox_to_anchor=(0.06,1.12),handlelength=1.8,columnspacing=1.0); fig.legend(handles=h[4:],loc='upper left',frameon=False,bbox_to_anchor=(0.06+0.0,1.1-0.0),alignment='left') if False else None
ax[0].legend(handles=[h[4]],frameon=False,loc='lower right',handletextpad=0.2)
fig.savefig('F3_validity.png'); fig.savefig('F3_validity.pdf'); plt.close(fig)
# ---------------- Fig 4
J=json.load(open('neff_table.json')); LAM={int(k):v[1] for k,v in J.items()}
fig,ax=plt.subplots(1,3,figsize=(7.2,2.5),gridspec_kw={'wspace':0.45})
for f in sorted(glob.glob('D_L*.npz'),key=lambda s:int(s.split('_L')[1].split('.')[0])):
    dd=np.load(f); r=dd['res']; L=int(dd['L']); fs=np.unique(r[:,0])
    ax[0].plot(fs,[r[r[:,0]==x,1].mean() for x in fs],ls='--',marker=MK[L],ms=3,mfc='w',mec=COL[L],color=COL[L],lw=0.9); ax[0].plot(fs,[r[r[:,0]==x,3].mean() for x in fs],ls='-',marker=MK[L],ms=3.2,color=COL[L],lw=1.2)
ax[0].axhline(0.5,color=OI['grey'],lw=0.6,ls='-.'); ax[0].set_ylim(0,0.56); ax[0].set_xlabel(r'$\delta/\delta_{\rm gap}$'); ax[0].set_ylabel(r'mean $\overline{P_0}$')
ax[0].legend(handles=[Line2D([],[],color='k',ls='--',marker='o',mfc='w',ms=3,lw=0.9,label='uncorrected'),Line2D([],[],color='k',ls='-',marker='o',ms=3,lw=1.2,label='blind local-$Z$')],frameon=False,loc='lower left',handlelength=2.0)
for f in sorted(glob.glob('Q_L*.npz'),key=lambda s:int(s.split('_L')[1].split('.')[0])):
    dd=np.load(f); L=int(dd['L']); Q=dd['Q']; F=dd['F']; q0=np.median(Q[:,0]); med=np.median(Q,0)/q0; lo_=np.percentile(Q,25,axis=0)/q0; hi_=np.percentile(Q,75,axis=0)/q0
    ax[1].semilogy(F[1:],med[1:],marker=MK[L],color=COL[L],lw=1.1); ax[1].fill_between(F[1:],lo_[1:],hi_[1:],color=COL[L],alpha=0.10,lw=0)
ax[1].set_ylim(0.9,30); ax[1].set_xlabel(r'$\delta/\delta_c^{\rm M3}$'); ax[1].set_ylabel(r'median $Q_{\min}/Q_{\min}(\delta=0)$'); ax[1].axvline(1,color=OI['grey'],lw=0.6,ls=':')
def cross(dd,m,lvl=0.5):
    for i in range(len(m)-1):
        if m[i]>=lvl>m[i+1]:
            a_=np.log(dd[i]);b_=np.log(dd[i+1]); return np.exp(a_+(m[i]-lvl)/(m[i]-m[i+1])*(b_-a_))
Lc=[];db=[];dr=[];lw=[]
for f in sorted(glob.glob('C_L*.npz'),key=lambda s:int(s.split('_L')[1].split('.')[0])):
    dd=np.load(f); L=int(dd['L']); Lc.append(L); db.append(cross(dd['deltas'],dd['Pb'].mean(1))); dr.append(cross(dd['deltas'],dd['Pr'].mean(1))); lw.append(np.sqrt(np.log(2)/(int(dd['tstar'])*LAM[L])))
ax[2].semilogy(Lc,db,'o-',color='k',mfc='w',label='bare'); ax[2].semilogy(Lc,dr,'s--',color='k',label='sign-randomised'); ax[2].semilogy(Lc,lw,':',color=OI['grey'],lw=1.3,label=r'$\sqrt{\ln2/(t^*\Lambda^2)}$')
ax[2].set_xlabel('qubits $L$'); ax[2].set_ylabel(r'threshold at $t^*$ (rad)'); ax[2].set_ylim(0.015,1.0); ax[2].legend(frameon=False,loc='upper right',handlelength=2.0)
ax[0].set_xlabel(r'$\delta/\delta_{\rm gap}$'); ax[1].set_xlabel(r'$\delta/\delta_c^{\rm M3}$')
for i,x in enumerate(ax): letter(x,'abc'[i])
top_legend(fig,Lhandles([5,6,7,8,9]),5,1.1); fig.savefig('F4_practical.png'); fig.savefig('F4_practical.pdf'); plt.close(fig); print('ok')
