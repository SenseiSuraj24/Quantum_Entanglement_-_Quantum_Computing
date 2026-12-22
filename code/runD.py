import sys,os,time; sys.path.insert(0,'.')
os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy.linalg as sl
from scipy.optimize import minimize_scalar
from cg import *; from neff import Dk
def info(G,L):
    N=1<<L; T,Z=sl.schur(G,output='complex'); s=np.ones(N)/np.sqrt(N)
    a=np.abs(Z[0,:])**2; b=np.abs(Z.conj().T@s)**2
    idx=np.argsort(a+b)[-2:]; lam=np.diag(T)
    return abs(np.angle(lam[idx[0]]/lam[idx[1]])), float(np.sum(a*b))
L=int(sys.argv[1]); R=int(sys.argv[2]); FR=[float(x) for x in sys.argv[3].split(',')]; seed=3
g=grover_gates(L); D,gv=Dk(L,g); ne=np.sum(D**2); th=np.arcsin(2**(-L/2)); sz=np.sqrt(ne/12)
dgap=np.pi/(3*np.sqrt(gv.sum()/3)); N=1<<L; Dk0=1+1/(N-1)
rng=np.random.default_rng(5000+10*L+seed); res=[]; t0=time.time()
def G_k(d,eps,k): return dense_G(L,g,d,eps,extra=(0,k))
for r in range(R):
    eps=rng.uniform(-1,1,len(g)); bz=0.5*np.sum(eps*D)
    for f in FR:
        d=f*dgap
        _,Praw=info(G_k(d,eps,0.0),L)
        k0=-2*d*bz/Dk0; _,Pfo=info(G_k(d,eps,k0),L)
        W=8*d*sz+6*th; grid=np.linspace(-W,W,21)
        vals=[info(G_k(d,eps,k),L)[0] for k in grid]; i=int(np.argmin(vals))
        lo=grid[max(i-1,0)]; hi=grid[min(i+1,20)]
        kb=minimize_scalar(lambda k:info(G_k(d,eps,k),L)[0],bounds=(lo,hi),method='bounded',options={'xatol':2e-3*th}).x
        _,Pbl=info(G_k(d,eps,kb),L)
        res.append((f,Praw,Pfo,Pbl,k0,kb,bz))
    print(L,r,round(time.time()-t0),flush=True)
np.savez(f'D_L{L}.npz',L=L,res=np.array(res),dgap=dgap,th=th,ne=ne,FR=FR)
