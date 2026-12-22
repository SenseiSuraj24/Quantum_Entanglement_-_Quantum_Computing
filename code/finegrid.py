import sys; sys.path.insert(0,'.')
import os; os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy.linalg as sl, json
from cg import *; from gen_rabi import load; from projfloq import basis,crossing
out={}
for L,R in ((6,60),(7,60),(8,40)):
    E,P,F,dcp,th=load(L); g=grover_gates(L); B,s=basis(L); E=E[:R]; Fi=np.geomspace(0.3,2.0,15); Pf=np.zeros((R,len(Fi)))
    for j,f in enumerate(Fi):
        for r in range(R):
            T,Z=sl.schur(dense_G(L,g,f*dcp,E[r]),output='complex'); Pf[r,j]=np.sum(np.abs(Z[0,:])**2*np.abs(Z.conj().T@s)**2)
    out[L]=dict(coarse=float(dcp*crossing(F,P[:R].mean(0))),fine=float(dcp*crossing(Fi,Pf.mean(0))),R=R); print(L,out[L],flush=True)
json.dump(out,open('finegrid.json','w'))
