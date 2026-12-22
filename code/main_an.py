import numpy as np, json, pickle, sys
import analysis as a
from scipy.optimize import least_squares
rng=np.random.default_rng(21); B=400
Ls=[int(x) for x in sys.argv[1].split(',')] if len(sys.argv)>1 else [5,6,7,8,9,10]
S={}
for L in Ls:
    c=a.curves(L); t=a.thresholds(c); bs=[a.thresholds(c,rng.integers(0,c['R'],c['R'])) for _ in range(B)]
    pg=a.crossing(c['df'],c['Tg']); pc=a.crossing(c['df'],c['Tc'])
    # confidence band of CV-char curve
    res_b=[]
    for _ in range(B):
        idx=rng.integers(0,c['R'],c['R']); res_b.append(np.interp(np.log(c['df']),np.log(c['dl']),(c['P'][idx]-c['Pth'][idx]).mean(0)))
    res0=np.interp(np.log(c['df']),np.log(c['dl']),(c['P']-c['Pth']).mean(0)); band=np.percentile(np.array(res_b),[2.5,97.5],axis=0)
    S[L]=dict(R=c['R'],ne=c['ne'],th=c['th'],df=c['df'],curve=c['Tc']+res0,lo=c['Tc']+band[0],hi=c['Tc']+band[1],direct_pts=c['P'].mean(0),dl=c['dl'],
        pred_g=pg,pred_c=pc,direct=t['direct'],cvg=t['cv_gauss'],cvc=t['cv_char'],boot={k:np.array([x[k] for x in bs]) for k in ('direct','cv_gauss','cv_char')},
        resid_pts=(c['P']-c['Pth']).std(0)/np.sqrt(c['R']))
    s=S[L]; ci=lambda k:np.nanpercentile(s['boot'][k],[2.5,97.5])
    print(L,s['R'],'pred G %.4f C %.4f | direct %.4f [%.4f,%.4f] | CV-G %.4f | CV-C %.4f [%.4f,%.4f]'%(pg,pc,t['direct'],*ci('direct'),t['cv_gauss'],t['cv_char'],*ci('cv_char')),flush=True)
# model fits on CV-char thresholds, bootstrap
def fitM(Lv,y,model):
    lx=np.log(y)
    if model=='M1':
        base=np.log(Lv**-0.5)-Lv/2*np.log(2); A=np.mean(lx-base); return dict(A=np.exp(A)),np.exp(A+base)
    if model=='M2':
        X=np.c_[np.ones_like(Lv),-np.log(Lv)]; y2=lx+Lv/2*np.log(2); co=np.linalg.lstsq(X,y2,rcond=None)[0]
        return dict(A=np.exp(co[0]),alpha=co[1]),np.exp(X@co-Lv/2*np.log(2))
Lv=np.array(Ls,float); out={}
for win,name in ((slice(0,None),'all'),(slice(2,None),'L>=7')):
    LL=Lv[win]; y=np.array([S[int(l)]['cvc'] for l in LL]); fits={}
    for m in ('M1','M2'):
        p,pred=fitM(LL,y,m); ab=[]
        for b in range(B):
            yb=np.array([S[int(l)]['boot']['cv_char'][b] for l in LL]); 
            if np.any(~np.isfinite(yb)): continue
            ab.append(fitM(LL,yb,m)[0])
        fits[m]=dict(p=p,pred=pred.tolist(),ci={k:np.percentile([x[k] for x in ab],[2.5,97.5]).tolist() for k in p})
    pm3=np.array([S[int(l)]['pred_g'] for l in LL]); pm4=np.array([S[int(l)]['pred_c'] for l in LL])
    fits['M3']=dict(pred=pm3.tolist()); fits['M4']=dict(pred=pm4.tolist())
    for m in fits: 
        pr=np.array(fits[m]['pred']); fits[m]['rms_log']=float(np.sqrt(np.mean(np.log(pr/y)**2))); fits[m]['maxabs']=float(np.max(np.abs(np.log(pr/y))))
        k={'M1':1,'M2':2,'M3':0,'M4':0}[m]; n=len(y); fits[m]['npar']=k
    out[name]=dict(L=LL.tolist(),y=y.tolist(),fits=fits)
    print(name,{m:(round(fits[m]['rms_log'],3),fits[m].get('p')) for m in fits})
pickle.dump(dict(S=S,fits=out),open('main_an.pkl','wb'))
