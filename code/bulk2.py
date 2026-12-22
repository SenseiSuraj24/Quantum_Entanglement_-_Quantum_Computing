import sys; sys.path.insert(0,'.')
import os; os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy.linalg as sl, json, pickle
from cg import *; from gen_rabi import load; from projfloq import basis
S=pickle.load(open('main_an.pkl','rb'))['S']; out={}
for L in (5,6,7,8):
    E,P,F,dcp,th=load(L); g=grover_gates(L); B,s=basis(L); d=S[L]['cvc']; pb=[]
    for r in range(24):
        T,Z=sl.schur(dense_G(L,g,d,E[r]),output='complex'); w=np.abs(Z.conj().T@s)**2
        pb.append(1-np.sum((np.abs(Z[0,:])**2+np.abs(Z.conj().T@B[:,1])**2)*w))
    out[L]=float(np.mean(pb)); print(L,d,out[L])
json.dump(out,open('bulk_obs.json','w'))
