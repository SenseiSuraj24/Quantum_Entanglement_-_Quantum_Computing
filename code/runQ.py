import sys,os,time; sys.path.insert(0,'.')
os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy.linalg as sl
from cg import *; from neff import Dk
L=int(sys.argv[1]); R=int(sys.argv[2]); N=1<<L
g=grover_gates(L); D,gv=Dk(L,g); ne=np.sum(D**2); th=np.arcsin(2**(-L/2)); dcp=11.32*th/np.sqrt(ne)
FQ=np.array([0.0,0.1,0.3,0.5,0.7,1.0,1.4,2.0,3.0]); Tmax=int(8*np.pi/(4*th)); ts=np.arange(1,Tmax+1)
rng=np.random.default_rng(5000+L); s=np.ones(N)/np.sqrt(N)
Q=np.zeros((R,len(FQ))); TS=np.zeros((R,len(FQ))); Pm=np.zeros((R,len(FQ)))
for r in range(R):
    eps=rng.uniform(-1,1,len(g))
    for j,f in enumerate(FQ):
        G=dense_G(L,g,f*dcp,eps); T,Z=sl.schur(G,output='complex'); om=np.angle(np.diag(T))
        amp=(Z[0,:]*(Z.conj().T@s))                       # c_alpha a_alpha
        P=np.abs(np.exp(-1j*np.outer(ts,om))@amp)**2
        k=np.argmin(ts/np.maximum(P,1e-300)); Q[r,j]=ts[k]/P[k]; TS[r,j]=ts[k]; Pm[r,j]=P[k]
    print(L,r,flush=True)
np.savez(f'Q_L{L}.npz',L=L,F=FQ,Q=Q,TS=TS,Pm=Pm,N=N,th=th,dcp=dcp)
