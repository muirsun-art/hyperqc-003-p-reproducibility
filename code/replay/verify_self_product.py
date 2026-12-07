"""Independent exact-rational verification of identical-fragment self-product failure.
Same local pseudo-Fock signed matrix is used in two disjoint six-mode, three-electron fragments.
No import from previous certificate code; directly evaluate 12-mode CAR words.
"""
from itertools import combinations
from fractions import Fraction as Q
from collections import defaultdict
m=6
Ds=[sum(1<<i for i in c) for c in combinations(range(m),3)]
w=(1245,256,894,-151,235,705,724,766)
z=(265,298)
R={}
for s in Ds:
    R[(s,s)]=w[s&7]
    if s&2 and not s&4:
        t=s^2^4
        R[(s,t)]=R[(t,s)]=z[s&1]
assert sum(v for (a,b),v in R.items() if a==b)==10000
R2=defaultdict(int)
for (s,t),wa in R.items():
    for (b,c),wb in R.items():
        R2[(s|(b<<6),t|(c<<6))]+=wa*wb
assert sum(v for (a,b),v in R2.items() if a==b)==100000000

def apply(wd,st):
    sign=1
    for typ,k in reversed(wd):
        bit=1<<k
        if (typ=='a' and not st&bit) or (typ=='c' and st&bit):
            return -1,0
        if (st & (bit-1)).bit_count()&1: sign=-sign
        st^=bit
    return st,sign

def expectation(wd):
    sm=0
    for (a,b),v in R2.items():
        out,sign=apply(wd,b)
        if a==out: sm+=v*sign
    return Q(sm,10**8)

def adj(wd):
    return tuple(('a' if typ=='c' else 'c',k) for typ,k in reversed(wd))

def anti(x,y):
    return expectation(adj(x)+y)+expectation(y+adj(x))

X=(('c',0),('c',1),('a',2))
Ys=[(('c',0),('c',b),('a',b)) for b in range(6,12)]
a11=anti(X,X)
a12=sum(anti(X,Y) for Y in Ys)/3
a22=sum(anti(y1,y2) for y1 in Ys for y2 in Ys)/9
M=[[a11,a12],[a12,a22]]
det=a11*a22-a12**2
print('Self product A x A: N_A=N_B=3, r_A=r_B=6')
print('M=', [[str(x) for x in row] for row in M]);print('det=',str(det))
print('input signed A: trace=1; sharp three electrons; local five constraints verified in previous independent code')
assert M==[[Q(63,2500),Q(1689,10000)],[Q(1689,10000),Q(1,1)]]
assert det==Q(-332721,10**8)
print('SELF-PRODUCT NEGATIVE T2 EXACT CERTIFICATE: PASS')
