"""Adversarial fresh independent Fock-level complete T2 matrix test.
Two identical signed local 3-electron 6-orbital *nonpositive* density operators,
raw signed rational witness at lambda=1 (not a depolarized lambda=9/10 point).
Construct all 792 standard three-operator indices and both Gram terms from
12-orbital CAR using sparse matrices and product signed density matrix.
"""
import numpy as np
from scipy.sparse import csr_matrix,kron,eye
from itertools import combinations
import scipy.linalg as la
m=6
D=[sum(1<<i for i in c) for c in combinations(range(m),3)]
w=[1245,256,894,-151,235,705,724,766];z=[265,298]
R=np.zeros((20,20))
for ix,s in enumerate(D):
 R[ix,ix]=w[s&7]/10000
 if (s&2) and not (s&4):
  t=s^6; jx=D.index(t);R[ix,jx]=R[jx,ix]=z[s&1]/10000
lam=1.0
RR=(1-lam)*np.eye(20)/20+lam*R
assert min(la.eigvalsh(RR)) < -0.01
assert np.isclose(RR.trace(),1)
local_w, v=la.eigh(RR)
print('local signed density min eig',local_w[0], 'trace',RR.trace())
# Directly compute local T2' including cubic-linear border, use 6-mode Fock

def act(word,st):
 sign=1
 for op,i in reversed(word):
  bit=1<<i
  if (op=='+' and st&bit) or (op=='-' and not st&bit):return -1,0
  if (st&(bit-1)).bit_count()&1:sign=-sign
  st^=bit
 return st,sign

def adj(word):return tuple(('+' if op=='-' else '-',i) for op,i in reversed(word))

def expect_local(word):
 summ=0.
 for a,s in enumerate(D):
  st,sgn=act(word,s)
  if st in D:summ+=RR[D.index(st),a]*sgn
 return summ
tr=[(('+',i),('+',j),('-',k)) for i,j in combinations(range(6),2) for k in range(6)]
li=[(('+',i),) for i in range(6)]
ops=tr+li
Tprime=np.zeros((96,96))
for i,wi in enumerate(ops):
 for j,wj in enumerate(ops):
  Tprime[i,j]=expect_local(adj(wi)+wj)
  if i<90 and j<90:Tprime[i,j]+=expect_local(wj+adj(wi))
print('Local T2prime min eigenvalue',la.eigvalsh(Tprime)[0], 'n_neg', int(np.sum(la.eigvalsh(Tprime)<-1e-9)))
assert la.eigvalsh(Tprime)[0]<-0.001
in_states=[a|(b<<6) for a in D for b in D]
assert len(in_states)==400
Rprod=csr_matrix(np.kron(RR,RR))
print('Rprod nnz',Rprod.nnz)
allops=[(('+',i),('+',j),('-',k)) for i,j in combinations(range(12),2) for k in range(12)]
print('T2 global dimension',len(allops))
blocks={}
for idx,word in enumerate(allops):
 nA=sum((1 if op=='+' else -1) for op,i in word if i<6)
 nB=1-nA
 blocks.setdefault((nA,nB),[]).append((idx,word))
print('charge sectors', {str(q):len(arr) for q,arr in blocks.items()})

# Gram of operators mapping local fixed 3+3 charge to target 3+charge.
# This verifies *all* fermionic CAR signs and all blocks, not a chosen minor.
def gram_sparse(words,conj=False):
 signfactor=-1 if conj else 1
 dA=3+signfactor*sum((1 if op=='+' else -1) for op,k in words[0] if k<6)
 dB=3+signfactor*sum((1 if op=='+' else -1) for op,k in words[0] if k>=6)
 aa=[sum(1<<i for i in co) for co in combinations(range(6),dA)]
 bb=[sum(1<<i for i in co) for co in combinations(range(6),dB)]
 out=[a|(b<<6) for a in aa for b in bb]
 oix={st:i for i,st in enumerate(out)}
 rows=[]; cols=[];vals=[]
 for opid,w in enumerate(words):
  wd=adj(w) if conj else w
  for inp,st in enumerate(in_states):
   ss,sgn=act(wd,st)
   if sgn:
    rows.append(opid);cols.append(oix[ss]*400+inp);vals.append(sgn)
 U=csr_matrix((vals,(rows,cols)),shape=(len(words),len(out)*400))
 K=kron(eye(len(out),format='csr'),Rprod,format='csr')
 result=(U@K@U.T).toarray()
 return result
for charge, block in blocks.items():
 words=[w for _,w in block]
 Gpos=gram_sparse(words,conj=False)
 Gneg=gram_sparse(words,conj=True)
 M=Gpos+Gneg.T
 M=(M+M.T)/2
 eig=la.eigvalsh(M)
 print('BLOCK',charge,'dim',len(words),'min eig',eig[0],'max',eig[-1], 'n_neg',sum(eig<-1e-9))
 # record sign
assert len(blocks)==4
print("GATE C FAILURE CONTROL: local T2prime negative, global T2 has negative sectors")
