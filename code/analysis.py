import numpy as np, glob, json
from scipy.special import erfc
from scipy.optimize import curve_fit
rng=np.random.default_rng(11)
TT=np.linspace(0,40,40001)
def Th_char(D,th,delta):
    q=delta/(4*th); a=q*np.outer(D,TT)            # (M,T)
    prod=np.prod(np.sinc(a/np.pi),axis=0)
    return 0.5*np.trapezoid(np.exp(-TT)*prod,TT)
def Th_gauss(ne,th,delta):
    u=delta*np.sqrt(ne/12)/(2*th); u=np.maximum(u,1e-9); a=1/(np.sqrt(2)*u)
    return 0.5*np.sqrt(np.pi)*a*np.exp(a*a)*erfc(a)
def Th_draw(bz,th,delta): return 0.5/(1+(delta*bz/(2*th))**2)
def crossing(x,y,lvl=0.25):                       # first downward crossing, log-x linear-y interpolation
    for i in range(len(x)-1):
        if y[i]>=lvl>y[i+1]:
            a,b=np.log(x[i]),np.log(x[i+1]); return float(np.exp(a+(y[i]-lvl)/(y[i]-y[i+1])*(b-a)))
    return np.nan
def loadL(L):
    fs=sorted(glob.glob(f'B_L{L}_s*.npz')); E=[];P=[]
    for f in fs:
        d=np.load(f); E.append(d['eps']); P.append(d['pex']); F=d['F']; D=d['D']; dcp=float(d['dcp']); th=float(d['th']); ne=float(d['ne'])
    return np.vstack(E),np.vstack(P),F,D,dcp,th,ne
def curves(L,fine=70):
    E,P,F,D,dcp,th,ne=loadL(L); R=len(E); dl=F*dcp; bz=0.5*E@D
    df=np.logspace(np.log10(dl[0]),np.log10(dl[-1]),fine)
    Tg=np.array([Th_gauss(ne,th,x) for x in df]); Tc=np.array([Th_char(D,th,x) for x in df])
    Tg_j=np.array([Th_gauss(ne,th,x) for x in dl]); Tc_j=np.array([Th_char(D,th,x) for x in dl])
    Pth=np.stack([Th_draw(bz,th,x) for x in dl],1)          # (R,J)
    return dict(L=L,R=R,dl=dl,df=df,Tg=Tg,Tc=Tc,Tg_j=Tg_j,Tc_j=Tc_j,P=P,Pth=Pth,th=th,ne=ne,dcp=dcp,D=D)
def thresholds(c,idx=None):
    idx=np.arange(c['R']) if idx is None else idx
    P=c['P'][idx]; Pth=c['Pth'][idx]
    direct=P.mean(0)
    out={}
    out['direct']=crossing(c['dl'],direct)
    for name,Tf,Tj in (('cv_gauss',c['Tg'],c['Tg_j']),('cv_char',c['Tc'],c['Tc_j'])):
        # control variate: E_theory(delta) + mean(P_exact - Pth_draw); residual interpolated in log(delta)
        res=(P-Pth).mean(0)
        resf=np.interp(np.log(c['df']),np.log(c['dl']),res)
        out[name]=crossing(c['df'],Tf+resf)
        # theory part uses the draw-sample too? no: exact expectation of the control (Tf) is the CV anchor
    return out
if __name__=="__main__":
    Ls=[5,6,7,8,9,10]; B=300; rows=[]; boot={}
    for L in Ls:
        c=curves(L); t=thresholds(c); pg=crossing(c['df'],c['Tg']); pc=crossing(c['df'],c['Tc'])
        bs=[]
        for b in range(B):
            idx=rng.integers(0,c['R'],c['R']); bs.append(thresholds(c,idx))
        boot[L]=bs
        ci=lambda k:np.nanpercentile([x[k] for x in bs],[2.5,97.5])
        rows.append(dict(L=L,R=c['R'],ne=c['ne'],pred_gauss=pg,pred_char=pc,direct=t['direct'],cv_gauss=t['cv_gauss'],cv_char=t['cv_char'],ci_direct=ci('direct').tolist(),ci_cvg=ci('cv_gauss').tolist(),ci_cvc=ci('cv_char').tolist()))
        r=rows[-1]; print(L,r['R'],'pred G %.4f C %.4f | direct %.4f [%.4f,%.4f] | CV-G %.4f [%.4f,%.4f] | CV-C %.4f [%.4f,%.4f]'%(pg,pc,t['direct'],*r['ci_direct'],t['cv_gauss'],*r['ci_cvg'],t['cv_char'],*r['ci_cvc']),flush=True)
    json.dump(rows,open('analysis_rows.json','w'))
