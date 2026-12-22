import sys; sys.path.insert(0,'.')
import numpy as np, scipy.linalg as sl, json
from cg import ideal_G
from gen_rabi import load, model
def basis(L):
    N=1<<L; s=np.ones(N)/np.sqrt(N); p0=np.zeros(N); p0[0]=1; xb=(np.sqrt(N)*s-p0)/np.sqrt(N-1)
    return np.stack([p0,xb],1), s
def Pbar2(U,s2):
    w,V=np.linalg.eig(U); c=np.linalg.solve(V,s2[None,:,None]*np.ones((len(U),1,1))).squeeze(-1)  # coefficients of s in eigbasis
    # V is unitary for non-degenerate unitary U
    return np.sum(np.abs(V[:,0,:])**2*np.abs(c)**2,axis=1)
def crossing(F,y,thr=0.25):
    for j in range(len(F)-1):
        if y[j]>=thr>y[j+1]:
            a=np.log(F[j]);b=np.log(F[j+1]); return np.exp(a+(thr-y[j])/(y[j+1]-y[j])*(b-a))
    return np.nan
if __name__=="__main__":
    out={}
    for L in range(5,11):
        E,P,F,dcp,th=load(L); pr=np.load(f'proj_L{L}.npz'); D=pr['D']; C=pr['C']
        B,s=basis(L); G0=B.T@ideal_G(L)@B; s2=B.T@s
        K=np.zeros((len(E),2,2),complex)
        K+= (E@D/2)[:,None,None]*np.diag([1,-1])[None] + (E@C.real)[:,None,None]*np.array([[0,1],[1,0]])[None] + (-(E@C.imag))[:,None,None]*np.array([[0,-1j],[1j,0]])[None]
        w,V=np.linalg.eigh(K)
        mods={'exact':P,'proj':np.zeros_like(P)}
        for j,f in enumerate(F):
            d=f*dcp; U=np.einsum('nij,njk,nkl->nil',V*np.exp(-1j*d*w)[:,None,:],V.conj().transpose(0,2,1),np.broadcast_to(G0,(len(E),2,2)))
            mods['proj'][:,j]=Pbar2(U,s2)
        mods['rabi_z']=model(L,E,F,dcp,th,full=False); 
        res={}
        for k,v in mods.items():
            mk=F<=1.4; res[k]=dict(rms=float(np.sqrt(np.mean((v[:,mk]-P[:,mk])**2))) if k!='exact' else 0.0, dc=float(dcp*crossing(F,v.mean(0))))
        out[L]=res; print(L,len(E),{k:(round(v['rms'],4),round(v['dc'],4)) for k,v in res.items()},flush=True)
    json.dump(out,open('projfloq.json','w'))
