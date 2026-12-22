"""Correlation-aware sensitivities for L=4..18: independent, shared (identical gates share one offset), matched-pair rho in {-1,0,1},
controlled-gate pair cancellation |D_o+D_d| (checked vs 2/sqrt(N))."""
import sys,json; sys.path.insert(0,'.')
import numpy as np
from cg import *; from neff import Dk
from runR import structure, neff_model
out={}
for L in range(4,19):
    g,o,d,gid,ng=structure(L); D,_=Dk(L,g); N=1<<L; s=D[o]+D[d]
    out[L]=dict(M=len(g),indep=float(np.sum(D**2)),shared=neff_model('shared',0,D,o,d,gid),pair_p1=neff_model('pair',1,D,o,d,gid),
      pair_m1=neff_model('pair',-1,D,o,d,gid),pair_p05=neff_model('pair',.5,D,o,d,gid),pair_m05=neff_model('pair',-.5,D,o,d,gid),
      maxpair=float(np.abs(s).max()),bound=float(2/np.sqrt(N)),m=len(o),ctrl_pair_sq=float(np.sum(s**2)),ctrl_bound=float(4*len(o)/N),
      Dmaxo=float(np.abs(D[o]).max()),mirror=float(np.max(np.abs(D[o]+D[d]))/np.max(np.abs(D[o]))),
      singles_sq=float(np.sum(np.delete(D,np.r_[o,d])**2)))
    print(L,{k:round(v,5) if isinstance(v,float) else v for k,v in out[L].items()},flush=True)
json.dump(out,open('corr_neff.json','w'),indent=1)
