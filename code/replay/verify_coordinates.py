#!/usr/bin/env python3
# Exact Q(i) coordinate-only audit. No Fock matrices or density operators.
from functools import lru_cache
from itertools import combinations, product
from sympy.polys.domains import QQ_I as F
import random
z=F.zero; one=F.one
C=lambda n: F(n)
def conj(x): return F(x.x,-x.y)
def cr(i): return ((1,i),)
def an(i): return ((0,i),)
def adj(w): return tuple((1-k,i) for k,i in reversed(w))
def key(t): return (0,t[1]) if t[0] else (1,-t[1])
@lru_cache(None)
def normal(w):
    for k in range(len(w)-1):
        a,b=w[k:k+2]
        if a==b: return {}
        if key(a)>key(b):
            swapped=w[:k]+(b,a)+w[k+2:]
            d={v:-c for v,c in normal(swapped).items()}
            if a[0]==0 and b[0]==1 and a[1]==b[1]:
                for v,c in normal(w[:k]+w[k+2:]).items(): d[v]=d.get(v,0)+c
            return {v:c for v,c in d.items() if c}
    return {w:1}
class Local:
    def __init__(self,r,N,seed):
        self.r=r;self.N=N;self.pairs=list(combinations(range(r),2));p=len(self.pairs);rng=random.Random(seed)
        # Arbitrary Hermitian pair coordinates, normalized to N(N-1)/2.
        # At N=1 insert disjoint-pair off-diagonal terms if possible, which have zero contraction.
        self.M={}
        if N==1:
            self.g={(i,j): (F(1)/F(r) if i==j else z) for i,j in product(range(r),repeat=2)}
            if r>=4:
                self.M[((0,1),(2,3))]=F(1)/F(7)+F.imag_unit/F(11)
                self.M[((2,3),(0,1))]=conj(self.M[((0,1),(2,3))])
        else:
            for a in self.pairs:
                self.M[a,a]=F(N*(N-1))/F(2*p)
            for a,b in combinations(self.pairs,2):
                x=F(rng.randint(-3,3))/F(101)+F.imag_unit*F(rng.randint(-3,3))/F(103)
                self.M[a,b]=x;self.M[b,a]=conj(x)
            self.g={(i,j):sum((self.pair(i,t,j,t) for t in range(r)),z)/C(N-1) for i,j in product(range(r),repeat=2)}
        assert sum((self.g[i,i] for i in range(r)),z)==C(N)
        assert sum((self.pair(i,j,i,j) for i,j in self.pairs),z)==F(N*(N-1))/F(2)
        for i,j in product(range(r),repeat=2): assert sum((self.pair(i,t,j,t) for t in range(r)),z)==C(N-1)*self.g[i,j]
    def pair(self,i,j,k,l): # <a_i† a_j† a_l a_k>
        if i==j or k==l:return z
        return C((1 if i<j else -1)*(1 if k<l else -1))*self.M.get((tuple(sorted((i,j))),tuple(sorted((k,l)))),z)
    def moment(self,w):
        if not w:return one
        if len(w)==2:return self.g[w[0][1],w[1][1]]
        if len(w)==4:return self.pair(w[0][1],w[1][1],w[3][1],w[2][1])
        raise AssertionError(('degree',w))
    def exp(self,w):return sum((C(c)*self.moment(v) for v,c in normal(w).items()),z)
    def anti(self,x,y):
        d=normal(adj(x)+y).copy()
        for v,c in normal(y+adj(x)).items():d[v]=d.get(v,0)+c
        return sum((C(c)*self.moment(v) for v,c in d.items() if c),z)
    def border_test(self):
        r=self.r;N=C(self.N)
        xs=[cr(i)+an(j)+an(k) for i in range(r) for j,k in self.pairs];ls=[an(i) for i in range(r)]
        # D evaluated from normal-ordered reduced anticommutator and cubic-linear products.
        base=xs+ls; n=len(xs);m=len(base)
        S=[[self.anti(x,y) for y in base] for x in base]
        D=[[S[i][j] if i<n and j<n else self.exp(adj(x)+y) for j,y in enumerate(base)] for i,x in enumerate(base)]
        # n_hat L is a sum of cubic basis vectors with explicit ordering signs.
        ind={w:i for i,w in enumerate(xs)}
        W=[]
        for i in range(r):
            d={}
            for p in range(r):
                if p!=i:d[ind[cr(p)+an(min(p,i))+an(max(p,i))]]=C(1 if p<i else -1)
            W.append(d)
        T=[{j:one} for j in range(n)]+[{**{k:v/N for k,v in W[i].items()},n+i:one/N} for i in range(r)]
        V=[{j:one} for j in range(n)]+[{**{k:-v for k,v in W[i].items()},n+i:N} for i in range(r)]
        for i,j in product(range(m),repeat=2):
            assert S[i][j]==sum((conj(a)*D[k][l]*b for k,a in T[i].items() for l,b in T[j].items()),z)
            assert D[i][j]==sum((conj(a)*S[k][l]*b for k,a in V[i].items() for l,b in V[j].items()),z)
        return m*m
class Global:
    def __init__(self,A,B):self.A=A;self.B=B;self.r=A.r+B.r
    def g(self,i,j):
        if i<self.A.r and j<self.A.r:return self.A.g[i,j]
        if i>=self.A.r and j>=self.A.r:return self.B.g[i-self.A.r,j-self.A.r]
        return z
    def pair(self,i,j,k,l):
        if i==j or k==l:return z
        if i>j:return -self.pair(j,i,k,l)
        if k>l:return -self.pair(i,j,l,k)
        a=self.A.r
        if j<a and l<a:return self.A.pair(i,j,k,l)
        if i>=a and k>=a:return self.B.pair(i-a,j-a,k-a,l-a)
        if i<a<=j and k<a<=l:return self.A.g[i,k]*self.B.g[j-a,l-a]
        return z
    def moment(self,w):
        if not w:return one
        if len(w)==2:return self.g(w[0][1],w[1][1])
        if len(w)==4:return self.pair(w[0][1],w[1][1],w[3][1],w[2][1])
        raise AssertionError(('uncancelled degree',w))
    def anti(self,x,y):
        d=normal(adj(x)+y).copy()
        for v,c in normal(y+adj(x)).items():d[v]=d.get(v,0)+c
        return sum((C(c)*self.moment(v) for v,c in d.items() if c),z)
def sector(L,R,ol,orr):
    shift=lambda w,o:tuple((k,i+o) for k,i in w)
    X=[cr(i)+an(j)+an(k) for i in range(L.r) for j,k in L.pairs]
    E=[cr(p)+an(q) for p,q in product(range(R.r),repeat=2)]
    mu=[R.exp(e) for e in E]
    Ep=[[R.exp(adj(e)+f) for f in E] for e in E]
    Em=[[R.exp(f+adj(e)) for f in E] for e in E]
    Cp=[[Ep[i][j]-conj(mu[i])*mu[j] for j in range(len(E))] for i in range(len(E))]
    Cm=[[Em[i][j]-conj(mu[i])*mu[j] for j in range(len(E))] for i in range(len(E))]
    # Exact zero covariance along spectator w, obtained from coordinate contractions.
    for i in range(len(E)):
        for M in (Cp,Cm): assert sum((M[i][p*R.r+p] for p in range(R.r)),z)==z
    assert sum((mu[p*R.r+p] for p in range(R.r)),z)==C(R.N)
    basis=[shift(x,ol) for x in X]+[shift(an(i),ol)+shift(e,orr) for i in range(L.r) for e in E]
    K=[[L.anti(x,an(i)) for i in range(L.r)] for x in X]
    T=[[L.anti(x,y) for y in X] for x in X]
    expected=[];d=len(E)
    for s,t in product(range(len(basis)),repeat=2):
        if s<len(X) and t<len(X): val=T[s][t]
        elif s<len(X): j,b=divmod(t-len(X),d);val=K[s][j]*mu[b]
        elif t<len(X): i,a=divmod(s-len(X),d);val=conj(K[t][i]*mu[a])
        else:
            i,a=divmod(s-len(X),d);j,b=divmod(t-len(X),d);delta=C(i==j);g=L.g[i,j]
            val=delta*conj(mu[a])*mu[b]+g*Cp[a][b]+(delta-g)*Cm[a][b]
        expected.append(val)
    return basis,expected

def transfer(L,R,ol,orr):
    shift=lambda w,o:tuple((k,i+o) for k,i in w)
    U=[an(i)+an(j) for i,j in L.pairs]
    basis=[shift(u,ol)+shift(cr(p),orr) for u in U for p in range(R.r)]
    vals=[]
    for i,j in product(range(len(basis)),repeat=2):
        a,p=divmod(i,R.r);b,q=divmod(j,R.r)
        vals.append(L.exp(adj(U[a])+U[b])*(C(p==q)-R.g[q,p])+L.exp(U[b]+adj(U[a]))*R.g[q,p])
    return basis,vals

def run(A,B):
    g=Global(A,B);n=A.r
    parts=[sector(A,B,0,n),sector(B,A,n,0),transfer(A,B,0,n),transfer(B,A,n,0)]
    assert sum(len(b) for b,v in parts)==g.r*g.r*(g.r-1)//2
    # Check normal-ordered basis is a signed permutation of full standard cubic list.
    seen=set()
    for b,_ in parts:
        for w in b:
            d=normal(w);assert len(d)==1 and abs(next(iter(d.values())))==1
            cw=next(iter(d));assert len(cw)==3 and cw not in seen;seen.add(cw)
    count=0
    for i,(b,v) in enumerate(parts):
        for j,(c,_) in enumerate(parts):
            for k,l in product(range(len(b)),range(len(c))):
                x=g.anti(b[k],c[l]);want=v[k*len(c)+l] if i==j else z
                assert x==want,(i,j,k,l,x,want)
                count+=1
    print(f'{A.r}+{B.r} modes; N={A.N}+{B.N}; sectors {[len(b) for b,_ in parts]}; exact full entries {count}; border entries {A.border_test()+B.border_test()}; PASS',flush=True)
if __name__=='__main__':
    run(Local(3,2,17),Local(3,1,19))
    run(Local(4,3,71),Local(3,2,29))
    run(Local(4,1,31),Local(2,1,41)) # deliberate nonzero contraction-free 2RDM at N=1; not PQG-feasible; identity test only
    print('COORDINATE_IDENTITIES_EXACT_PASS; no PSD claim for arbitrary test coordinates')
