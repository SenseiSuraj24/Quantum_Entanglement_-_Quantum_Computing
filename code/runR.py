"""Correlated static gate errors.  python3 runR.py L R model rho seed
models: indep | shared (identical gates share one offset) | pair (matched oracle/diffusion T-block gates correlated with Pearson rho,
Gaussian copula, uniform marginals; all other gates independent).  Per draw: exact long-time P0 and bulk probability on an F grid,
plus the additive-detuning control variate; E[control variate] by 2e6-sample Monte Carlo of b_z under the same error law."""
import sys,os,time; sys.path.insert(0,'.'); os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy.linalg as sl
from scipy.special import ndtr
from collections import defaultdict
from cg import *; from neff import Dk
F=np.array([0.3,0.5,0.7,0.85,1.0,1.2,1.4,2.0,3.0])
def structure(L):
    g=grover_gates(L); idx=[k for k,x in enumerate(g) if x[0]=='c']; runs=[]; cur=[idx[0]]
    for a,b in zip(idx,idx[1:]):
        if b==a+1: cur.append(b)
        else: runs.append(cur); cur=[b]
    runs.append(cur); assert len(runs)==2 and len(runs[0])==len(runs[1])
    grp={}; gid=np.zeros(len(g),int)
    for k,x in enumerate(g): gid[k]=grp.setdefault(x,len(grp))
    return g,np.array(runs[0]),np.array(runs[1]),gid,len(grp)
def sample(model,rho,rng,n,M,o,d,gid,ng):
    if model=='indep': return rng.uniform(-1,1,(n,M))
    if model=='shared': return rng.uniform(-1,1,(n,ng))[:,gid]
    e=rng.uniform(-1,1,(n,M)); r=2*np.sin(np.pi*rho/6); z=rng.standard_normal((n,len(o))); z2=r*z+np.sqrt(max(0,1-r*r))*rng.standard_normal((n,len(o)))
    e[:,o]=2*ndtr(z)-1; e[:,d]=2*ndtr(z2)-1; return e
def neff_model(model,rho,D,o,d,gid):
    if model=='indep': return float(np.sum(D**2))
    if model=='shared': return float(np.sum(np.bincount(gid,weights=D)**2))
    m=np.ones(len(D),bool); m[o]=False; m[d]=False
    return float(np.sum(D[m]**2)+np.sum(D[o]**2+D[d]**2+2*rho*D[o]*D[d]))
def P0b(G,N,s,xb):
    T,Z=sl.schur(G,output='complex'); ws=np.abs(Z.conj().T@s)**2; w0=np.abs(Z[0,:])**2; wx=np.abs(Z.conj().T@xb)**2
    return float(np.sum(w0*ws)),float(1-np.sum((w0+wx)*ws))
if __name__=="__main__":
    L=int(sys.argv[1]); R=int(sys.argv[2]); model=sys.argv[3]; rho=float(sys.argv[4]); seed=int(sys.argv[5]) if len(sys.argv)>5 else 1
    g,o,d,gid,ng=structure(L); M=len(g); D,_=Dk(L,g); N=1<<L; th=np.arcsin(2**(-L/2))
    ne=neff_model(model,rho,D,o,d,gid); dcp=11.32*th/np.sqrt(ne)
    rng=np.random.default_rng(7000*L+100*seed+(0 if model=='indep' else 1 if model=='shared' else 2+int(round(2*rho))+2))
    s=np.ones(N)/np.sqrt(N); e0=np.zeros(N); e0[0]=1; xb=(s*np.sqrt(N)-e0)/np.sqrt(N-1)
    # control-variate expectation by Monte Carlo of b_z (same error law)
    bz=np.concatenate([0.5*sample(model,rho,rng,100000,M,o,d,gid,ng)@D for _ in range(20)])
    Eth=np.array([np.mean(0.5/(1+(f*dcp*bz/(2*th))**2)) for f in F])
    EPS=[];PEX=[];PB=[];PTH=[]; t0=time.time()
    for r in range(R):
        eps=sample(model,rho,rng,1,M,o,d,gid,ng)[0]; b=0.5*eps@D; row=[];rb=[]
        for f in F:
            p,pb=P0b(dense_G(L,g,f*dcp,eps),N,s,xb); row.append(p); rb.append(pb)
        EPS.append(eps); PEX.append(row); PB.append(rb); PTH.append(0.5/(1+(F*dcp*b/(2*th))**2))
        print(L,model,rho,r,round(time.time()-t0),flush=True)
    tag=f'R_{model}_r{rho:+.1f}_L{L}_s{seed}'
    np.savez(tag+'.npz',L=L,model=model,rho=rho,F=F,dcp=dcp,ne=ne,eps=np.array(EPS),pex=np.array(PEX),pb=np.array(PB),pth=np.array(PTH),Eth=Eth,D=D,th=th)
