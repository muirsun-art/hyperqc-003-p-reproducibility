#!/usr/bin/env python3
"""Deterministic independent Fock-level reproduction of v0.3 supplement section 6.
No random seed: rho(lambda)=(1-lambda)*I_20/20 + lambda*R/10000.
Build 12-mode cubic T2 by direct Fock CAR, not the six-block theorem.
Uses Python/NumPy/SciPy. Output rows match the supplement's min-eigenvalue table.
"""
from itertools import combinations
import numpy as np
from scipy.sparse import csr_matrix, eye, kron
from scipy.linalg import eigvalsh

m=6
Ds=[sum(1<<i for i in comb) for comb in combinations(range(m),3)]
R=np.zeros((20,20))
w=(1245,256,894,-151,235,705,724,766);z=(265,298)
for ix,s in enumerate(Ds):
    R[ix,ix]=w[s&7]/10000
    if s&2 and not s&4:
        t=s^2^4
        jx=Ds.index(t)
        R[ix,jx]=R[jx,ix]=z[s&1]/10000
assert np.isclose(np.trace(R),1)
ins=[a|(b<<6) for a in Ds for b in Ds]
assert len(ins)==400

def act(word,st):
    sign=1
    for op,i in reversed(word):
        bit=1<<i
        if (op=='+' and st&bit) or (op=='-' and not st&bit):return -1,0
        if (st&(bit-1)).bit_count()&1:sign=-sign
        st^=bit
    return st,sign

def adj(word):return tuple(('+' if op=='-' else '-',i) for op,i in reversed(word))

# raw generator with +1 total charge, adjoint of standard -1 cubic
ops=[(('+',i),('+',j),('-',k)) for i,j in combinations(range(12),2) for k in range(12)]
blocks={}
for word in ops:
    nA=sum((1 if t=='+' else -1) for t,i in word if i<6)
    blocks.setdefault((-nA,nA-1),[]).append(word) # label adjoint (standard -1 generator)
assert sorted(map(len,blocks.values()))==[90,90,306,306]

def prepared_U(words,conj):
    f=-1 if conj else 1
    # raw word input changes N_B via +1 total charge; conjugated reverses it
    chA=-sum((1 if op=='+' else -1) for op,i in words[0] if i<6)
    dA=3-f*chA
    dB=3-f*(-1-chA)
    aa=[sum(1<<i for i in c) for c in combinations(range(6),dA)]
    bb=[sum(1<<i for i in c) for c in combinations(range(6),dB)]
    outs=[a|(b<<6) for a in aa for b in bb]
    index={s:i for i,s in enumerate(outs)}
    rr=[];cc=[];vv=[]
    for oid,word in enumerate(words):
        wd=adj(word) if conj else word
        for iid,st in enumerate(ins):
            ss,sgn=act(wd,st)
            if sgn:
                rr.append(oid);cc.append(index[ss]*400+iid);vv.append(sgn)
    return csr_matrix((vv,(rr,cc)),shape=(len(words),len(outs)*400)),len(outs)

pre={c:(prepared_U(ws,False),prepared_U(ws,True)) for c,ws in blocks.items()}

def eigmin_pair(a,b):
    ra=(1-a)*np.eye(20)/20+a*R
    rb=(1-b)*np.eye(20)/20+b*R
    rprod=csr_matrix(np.kron(ra,rb))
    out={}
    for charge,((u,nout),(v,mout)) in pre.items():
        kp=kron(eye(nout,format='csr'),rprod,format='csr')
        km=kron(eye(mout,format='csr'),rprod,format='csr')
        plus=(u@kp@u.T).toarray()
        minus=(v@km@v.T).toarray().T
        mm=(plus+minus)
        mm=(mm+mm.T)/2
        out[charge]=eigvalsh(mm,subset_by_index=[0,0])[0]
    return out

rows=[(.90,.90),(.90,.92),(.96,.96)]
print('lambda_A  lambda_B     (-1,0)        (0,-1)       (-2,+1)       (+1,-2)')
for a,b in rows:
    vals=eigmin_pair(a,b)
    print(f'{a:.2f}      {b:.2f}    '+ ' '.join(f'{vals[q]:+.8f}' for q in [(-1,0),(0,-1),(-2,1),(1,-2)]))
print('DONE / DEFINED_PATH_NO_RANDOMNESS')
