import sys; sys.path.insert(0,'.')
from cg import *
def Dk(L,gates):
    N=1<<L; M=len(gates)
    psi0=np.zeros((1,N),complex); psi0[0,0]=1
    s=np.ones(N)/np.sqrt(N)
    xb=(s*np.sqrt(N)-psi0[0])/np.sqrt(N-1)           # |xbar> = (sum_{j!=0}|j>)/sqrt(N-1)
    V=np.vstack([psi0,xb[None,:].astype(complex)])    # row0 = |0>, row1=|xbar>
    i=np.arange(N); exps=np.zeros((M,2)); gen_var=np.zeros(M)
    for k in range(M-1,-1,-1):
        g=gates[k]
        for r in range(2):
            v=V[r]
            if g[0]=='s':
                q=g[1]; sg=g[2]
                tmp=apply(v[None,:].copy(),L,g,SIG[sg])[0]
                exps[k,r]=1-np.vdot(v,tmp).real
            else:
                c,t=g[1],g[2]; m=((i>>c)&1)==1
                xv=apply(v[None,:].copy(),L,('s',t),SIG['X'])[0]
                exps[k,r]=0.5*np.sum(np.abs(v[m])**2)-0.5*np.vdot(v[m],xv[m]).real
        gen_var[k]= 1.0 if g[0]=='s' else 3/16      # Tr(Hhat_traceless^2)/N
        # undo gate k
        if g[0]=='s': Mx=SIG[g[2]]
        else: Mx=rot('X',-g[3])
        V=apply(V,L,g,Mx)
    return exps[:,0]-exps[:,1], gen_var
if __name__=="__main__":
    print("L  M  n_eff=sum D^2   n_eff/L   n_eff/L^2   E0^2   dgap   dc_pred(11.32 th/sqrt(neff))")
    for L in range(4,17):
        g=grover_gates(L); D,gv=Dk(L,g); ne=np.sum(D**2); E0=np.sqrt(gv.sum()/3); th=np.arcsin(2**(-L/2))
        print(L,len(g),round(ne,3),round(ne/L,3),round(ne/L**2,4),round(E0**2,2),round(np.pi/(3*E0),4),'%.4g'%(11.32*th/np.sqrt(ne)),flush=True)
