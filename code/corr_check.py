import sys; sys.path.insert(0,'.')
from cg import *; from neff import Dk
def blocks(L):
    g=grover_gates(L); idx=[k for k,x in enumerate(g) if x[0]=='c']
    # two contiguous runs of controlled gates (oracle T, diffusion T)
    runs=[]; cur=[idx[0]]
    for a,b in zip(idx,idx[1:]):
        if b==a+1: cur.append(b)
        else: runs.append(cur); cur=[b]
    runs.append(cur); return g,runs
print("L  m  maxpair|Do+Dd|  2/sqrtN  max|Do|  neff_indep  neff_pairshared  neff_ctrl_pairs  4m/N  ctrl_indep")
for L in range(4,15):
    g,runs=blocks(L); D,_=Dk(L,g); N=1<<L
    assert len(runs)==2 and len(runs[0])==len(runs[1]) and all(g[a]==g[b] for a,b in zip(*runs))
    o=D[runs[0]]; d=D[runs[1]]; s=o+d; m=len(o)
    ctrl=set(runs[0]+runs[1]); sing=[k for k in range(len(g)) if k not in ctrl]
    ne=np.sum(D**2); nsh=np.sum(D[sing]**2)+np.sum(s**2)
    print(L,m,'%.3e'%np.abs(s).max(),'%.3e'%(2/np.sqrt(N)),'%.3f'%np.abs(o).max(),'%.2f'%ne,'%.2f'%nsh,'%.3e'%np.sum(s**2),'%.3e'%(4*m/N),'%.2f'%(np.sum(o**2)+np.sum(d**2)),flush=True)

print("\nchannel-shared models: group by key; n_eff=sum_groups (sum_k in group D_k)^2")
from collections import defaultdict
def neff_groups(g,D,keyf):
    G=defaultdict(float)
    for k,x in enumerate(g): G[keyf(x)]+=D[k]
    return sum(v*v for v in G.values()),len(G)
for L in range(5,15):
    g=grover_gates(L); D,_=Dk(L,g)
    a=neff_groups(g,D,lambda x:x)                                   # identical gate (type,qubits,angle)
    b=neff_groups(g,D,lambda x:(x[0],x[1],x[2]) if x[0]=='s' else x) # same
    c=neff_groups(g,D,lambda x:('s',x[1],x[2]) if x[0]=='s' else ('c',x[1],x[2],x[3]))
    d=neff_groups(g,D,lambda x:(x[0],x[1],x[2]) if x[0]=='s' else ('c',x[1],x[2]))   # controlled: same (c,t) pair, any angle
    print(L,len(g),'ident %.2f (%d groups)'%a,'| ctrl by (c,t): %.2f (%d)'%d,flush=True)
