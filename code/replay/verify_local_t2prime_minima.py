"""Independent 6-mode Fock-CAR construction of the STANDARD T2-prime (96x96).

Local N=3 signed 20x20 coefficient matrix R, 90 cubic -1 charge operators
X_s=a_i^dagger a_j a_k (j<k), and 6 annihilators L_i=a_i.
D(X,L)=<(X+L)^dagger(X+L)+XX^dagger>.
The lower-right block equals gamma^T for gamma_ij=<a_j^dagger a_i>.
No local or product congruence formula is used to obtain these eigenvalues.
"""
import numpy as np
from itertools import combinations
from scipy.linalg import eigvalsh
m=6
D3=[sum(1<<i for i in c) for c in combinations(range(m),3)]
D2=[sum(1<<i for i in c) for c in combinations(range(m),2)]
D4=[sum(1<<i for i in c) for c in combinations(range(m),4)]
w=(1245,256,894,-151,235,705,724,766);z=(265,298)
R=np.zeros((20,20))
for ix,s in enumerate(D3):
 R[ix,ix]=w[s&7]/10000
 if s&2 and not s&4:
  t=s^2^4; jx=D3.index(t);R[ix,jx]=R[jx,ix]=z[s&1]/10000
assert abs(np.trace(R)-1)<1e-14
def act(word,st):
 sign=1
 for op,i in reversed(word):
  bit=1<<i
  if (op=='+' and st&bit) or (op=='-' and not st&bit):return -1,0
  if (st&(bit-1)).bit_count()&1: sign=-sign
  st^=bit
 return st,sign
def adj(word):return tuple(('+' if op=='-' else '-',i) for op,i in reversed(word))
def mat(word,final):
 outs={s:i for i,s in enumerate(final)}; M=np.zeros((len(outs),20))
 for j,s in enumerate(D3):
  s1,sgn=act(word,s)
  if sgn: M[outs[s1],j]=sgn
 return M
X=[(('+',i),('-',j),('-',k)) for i in range(m) for j,k in combinations(range(m),2)]
L=[(('-',i),) for i in range(m)]
U=np.array([mat(x,D2) for x in X]);V=np.array([mat(adj(x),D4) for x in X]);W=np.array([mat(x,D2) for x in L]);
def gram(U,R): return np.einsum('aij,jk,bik->ab',U,R,U,optimize=True)
def calc(lam):
 rho=(1-lam)*np.eye(20)/20+lam*R
 A=gram(U,rho);B=gram(V,rho)
 T=A+B.T
 # linear dagger metrics from W, 
 K=np.einsum('aij,jk,bik->ab',U,rho,W,optimize=True)
 g=gram(W,rho)
 D=np.block([[T,K],[K.T,g]])
 print('lambda:',lam,'standard_T2prime_96_eigmin:',format(eigvalsh(D)[0],'.12f'),'bare_T2_eigmin:',format(eigvalsh(T)[0],'.12f'),'signed_rho20_eigmin:',format(eigvalsh(rho)[0],'.12f'))
 return D,T,K,g
expected={.90:0.0189154048,.96:-0.0022481505}
for lam in (.90,.96):
 D,T,K,g=calc(lam)
 assert D.shape==(96,96)
 assert np.max(np.abs(D-D.conj().T))<1e-13
 assert abs(eigvalsh(D)[0]-expected[lam])<5e-11
print('INDEPENDENT STANDARD T2PRIME MINIMA: PASS')
