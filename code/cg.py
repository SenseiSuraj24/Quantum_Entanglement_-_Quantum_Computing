"""Compiled Grover operator of Dowarah et al. (PRA 111, 042603): Fig.1 circuit with the linear-depth
Saeedi-Pedram Toffoli (Fig.2 pattern generalised by recursion F_n, verified here numerically).
Gate convention: R_s(theta)=exp(-i theta (I-s)/2) so that R_s(pi)=s exactly, CR_x(pi)=CNOT."""
import numpy as np
PI=np.pi
# ---------- Toffoli decomposition (1-indexed lines 1..n, target n) ----------
def F(n):
    if n==2: return [(1,2,PI)]
    inner=F(n-1); out=[(n-1,n,PI/2)]
    for (c,t,a) in inner:
        out.append((c,t,a))
        if t==n-1: out.append((c,n,a/2))
    out.append((n-1,n,-PI/2)); return out
def inv(g): return [(c,t,-a) for (c,t,a) in reversed(g)]
def toffoli(n): return F(n)+inv(F(n-1)) if n>2 else [(1,2,PI)]
# ---------- circuit as gate list ----------
# gate: ('s', q, sigma, ) single qubit  sigma in 'X','Z','H' ; ('c', c, t, angle) controlled-Rx
def grover_gates(L):
    top=list(range(L-1)); b=L-1
    T=[('c',c-1,t-1,a) for (c,t,a) in toffoli(L)]
    g=[]
    g.append(('s',b,'X')); g+= [('s',q,'X') for q in top]; g.append(('s',b,'H'))     # oracle
    g+=T
    g+= [('s',q,'X') for q in top]; g.append(('s',b,'H')); g.append(('s',b,'X'))
    g+= [('s',q,'H') for q in top]; g+= [('s',q,'X') for q in top]; g.append(('s',b,'Z')) # diffusion
    g+=T
    g+= [('s',q,'X') for q in top]; g.append(('s',b,'Z')); g+= [('s',q,'H') for q in top]
    return g
def n_gates_expected(L): return 4*L*L-6*L+10
SIG={'X':np.array([[0,1],[1,0]],complex),'Z':np.array([[1,0],[0,-1]],complex),'H':np.array([[1,1],[1,-1]],complex)/np.sqrt(2)}
def rot(sig,theta):
    """R_s(theta) as array (...,2,2); theta array-like"""
    th=np.asarray(theta,float); e=np.exp(-1j*th)[...,None,None]
    return (1+e)/2*np.eye(2)+(1-e)/2*SIG[sig]
# ---------- application on a batch of vectors V (B,N); qubit q <-> bit q ----------
_idx={}
def pairs(L,c,t):
    key=(L,c,t)
    if key not in _idx:
        i=np.arange(1<<L)
        m=(((i>>t)&1)==0) if c is None else ((((i>>t)&1)==0)&(((i>>c)&1)==1))
        i0=i[m]; _idx[key]=(i0,i0|(1<<t))
    return _idx[key]
def apply(V,L,g,M):
    """M: (2,2) or (B,2,2) matrix of the target rotation."""
    if g[0]=='s': i0,i1=pairs(L,None,g[1])
    else: i0,i1=pairs(L,g[1],g[2])
    a=V[:,i0]; b=V[:,i1]
    if M.ndim==2: M=M[None]
    V[:,i0]=M[:,0,0,None]*a+M[:,0,1,None]*b
    V[:,i1]=M[:,1,0,None]*a+M[:,1,1,None]*b
    return V
def gate_matrix(g,delta,eps):
    """matrix of the (noisy) gate; delta scalar/array(B,), eps scalar/array(B,)"""
    if g[0]=='s':
        return rot(g[2],PI+2*np.asarray(delta)*np.asarray(eps))
    return rot('X',g[3]+np.asarray(delta)*np.asarray(eps))
def run_cycle(V,L,gates,delta,eps):
    for k,g in enumerate(gates):
        e=eps[...,k] if np.ndim(eps)>0 else eps
        V=apply(V,L,g,gate_matrix(g,delta,e))
    return V
def dense_G(L,gates,delta,eps,extra=None):
    N=1<<L; V=np.eye(N,dtype=complex)
    V=run_cycle(V,L,gates,delta,eps)
    if extra is not None:           # extra: (qubit, kappa)  exp(-i kappa Z_q) appended at end of cycle
        q,kap=extra; i=np.arange(N); z=1-2*((i>>q)&1)
        V=V*np.exp(-1j*kap*z)[None,:]
    return V.T                       # columns = G|b>
def ideal_G(L):
    N=1<<L; s=np.ones(N)/np.sqrt(N); w=np.zeros(N); w[0]=1
    return (np.eye(N)-2*np.outer(s,s))@(np.eye(N)-2*np.outer(w,w))
