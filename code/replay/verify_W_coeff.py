"""Independent finite Fock check of appendix W/Phi coefficient mapping (not a proof of all r)."""
from itertools import combinations
import numpy as np
for r in (2,3,4,5):
    D=1<<r
    an=[]
    for j in range(r):
        M=np.zeros((D,D),dtype=np.int64)
        for s in range(D):
            if s&(1<<j):
                sign=-1 if (s&((1<<j)-1)).bit_count()%2 else 1
                M[s^(1<<j),s]=sign
        an.append(M)
    cr=[a.T for a in an]
    nhat=sum((cr[p]@an[p] for p in range(r)),np.zeros((D,D),dtype=np.int64))
    words=[(p,j,k) for p in range(r) for j,k in combinations(range(r),2)]
    X=[cr[p]@an[j]@an[k] for p,j,k in words]
    W=np.zeros((len(words),r),dtype=np.int64)
    for t,(p,j,k) in enumerate(words):
        if j==p: W[t,k]+=1
        if k==p: W[t,j]-=1
    for i in range(r):
        got=nhat@an[i]
        expected=sum((W[k,i]*X[k] for k in range(len(X))),np.zeros((D,D),dtype=np.int64))
        assert np.array_equal(got,expected),(r,i,np.max(np.abs(got-expected)))
    print(f'r={r}: W implements Nhat*a_i entrywise, {len(words)} cubic generators, PASS')
print('COEFFICIENT_W_FOCK_CHECK_PASS')
