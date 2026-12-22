import sys; sys.path.insert(0,'.')
import os; os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy.linalg as sl, json
from cg import *; from gen_rabi import load; from projfloq import basis
out={}
for L in (5,6,7,8):
    E,P,F,dcp,th=load(L); g=grover_gates(L); B,s=basis(L); R=24; rows=[]
    for j,f in enumerate(F):
        if f not in (0.5,0.7,1.0,1.4,2.0): continue
        pb=[];p0=[];pe=[]
        for r in range(R):
            G=dense_G(L,g,f*dcp,E[r]); T,Z=sl.schur(G,output='complex'); w=np.abs(Z.conj().T@s)**2
            a0=np.abs(Z[0,:])**2; ax=np.abs(Z.conj().T@B[:,1])**2
            p0.append(float(np.sum(a0*w))); pb.append(float(1-np.sum((a0+ax)*w))); pe.append(P[r,j])
        assert np.allclose(p0,pe,atol=1e-6),(np.max(np.abs(np.array(p0)-pe)))
        rows.append((f,float(np.mean(pb)),float(np.median(pb)),float(np.mean(p0))))
    out[L]=rows; print(L,[(f,round(m,3),round(md,3)) for f,m,md,_ in rows],flush=True)
json.dump(out,open('bulk.json','w'))
