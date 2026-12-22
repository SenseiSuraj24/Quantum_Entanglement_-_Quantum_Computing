"""Thresholds of correlated-error models: CV estimator (additive-detuning control variate, MC expectation), paired bootstrap over draws."""
import glob,json,pickle,sys; import numpy as np
S=pickle.load(open('main_an.pkl','rb'))['S']; rng=np.random.default_rng(31); B=400
def cross(F,y,lev=0.25):
    for i in range(len(F)-1):
        if y[i]>=lev>y[i+1]:
            t=(np.log(lev)-np.log(y[i]))/(np.log(y[i+1])-np.log(y[i])) if False else (y[i]-lev)/(y[i]-y[i+1])
            return float(np.exp(np.log(F[i])+t*(np.log(F[i+1])-np.log(F[i]))))
    return np.nan
res={}
for f in sorted(glob.glob('R_*_s1.npz')):
    d=np.load(f,allow_pickle=True); L=int(d['L']); m=str(d['model']); rho=float(d['rho']); key=f"{m}{'' if m!='pair' else '%+.1f'%rho}"
    F=d['F']; P=d['pex']; Pt=d['pth']; E=d['Eth']; Pb=d['pb']; R=len(P)
    cv=lambda idx:(P[idx]-Pt[idx]).mean(0)+E
    idx=np.arange(R); fc=cross(F,cv(idx)); fd=cross(F,P.mean(0))
    bs=[cross(F,cv(rng.integers(0,R,R))) for _ in range(B)]; bs=np.array(bs)
    dcp=float(d['dcp']); thr=fc*dcp
    ci=np.nanpercentile(bs,[2.5,97.5])*dcp
    base=S[L]['cvc']; bb=S[L]['boot']['cv_char']; ratio=thr/base; rb=bs*dcp/rng.choice(bb,B)
    pbo=float(np.interp(np.log(fc),np.log(F),Pb.mean(0)))
    res.setdefault(L,{})[key]=dict(R=R,ne=float(d['ne']),dcp=dcp,thr=thr,ci=ci.tolist(),direct=fd*dcp,exact_over_pred=fc,ratio_vs_indep=ratio,ratio_ci=np.nanpercentile(rb,[2.5,97.5]).tolist(),
        bulk_at_thr=pbo,Pmean=P.mean(0).tolist(),cvpts=cv(idx).tolist(),F=F.tolist(),nan_frac=float(np.mean(np.isnan(bs))))
for L in sorted(res):
    print('L',L,'indep thr %.4f'%S[L]['cvc'])
    for k,v in res[L].items(): print('  %-10s R=%3d neff=%7.2f pred=%.4f thr=%.4f [%.4f,%.4f] exact/pred=%.2f vs indep x%.2f [%.2f,%.2f] bulk@thr=%.3f nan=%.2f'%(k,v['R'],v['ne'],v['dcp'],v['thr'],*v['ci'],v['exact_over_pred'],v['ratio_vs_indep'],*v['ratio_ci'],v['bulk_at_thr'],v['nan_frac']))
json.dump(res,open('corr_results.json','w'),indent=1)
