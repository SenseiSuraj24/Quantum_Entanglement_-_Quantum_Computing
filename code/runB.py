import sys,os,time; sys.path.insert(0,'.')
os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy.linalg as sl
from cg import *; from neff import Dk
def P0(G,L):
    N=1<<L; T,Z=sl.schur(G,output='complex'); s=np.ones(N)/np.sqrt(N)
    return float(np.sum(np.abs(Z[0,:])**2*np.abs(Z.conj().T@s)**2))
L=int(sys.argv[1]); R=int(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 1
F=np.array([0.3,0.5,0.7,1.0,1.4,2.0,3.0])
g=grover_gates(L); D,gv=Dk(L,g); ne=np.sum(D**2); th=np.arcsin(2**(-L/2)); dcp=11.32*th/np.sqrt(ne)
rng=np.random.default_rng(1000*L+seed); t0=time.time()
EPS=[];PEX=[]
for r in range(R):
    eps=rng.uniform(-1,1,len(g)); row=[P0(dense_G(L,g,f*dcp,eps),L) for f in F]
    EPS.append(eps); PEX.append(row)
    print(L,r,round(time.time()-t0),flush=True)
np.savez(f'B_L{L}_s{seed}.npz',L=L,F=F,dcp=dcp,ne=ne,eps=np.array(EPS),pex=np.array(PEX),D=D,th=th)
