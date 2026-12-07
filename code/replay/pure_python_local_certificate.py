#!/usr/bin/env python3
"""Finite exact certificate: no NumPy, SymPy, or SDP solver.

The signed sharp-N=3 six-orbital linear functional is represented by a
20x20 real symmetric integer array R with Tr(R)=10000.  All Fermion CAR
operators act by bitwise parity, and their moments are evaluated using R.
Every local PSD block is certified by a *rational* unpivoted LDL factorization.
"""
from itertools import combinations
from fractions import Fraction

M = 6
D = [sum(1 << i for i in comb) for comb in combinations(range(M), 3)]
w = (1245, 256, 894, -151, 235, 705, 724, 766)
z = (265, 298)
R = {}
for state in D:
    R[(state, state)] = w[state & 7]
    if state & 2 and not state & 4:
        t = state ^ 2 ^ 4
        R[(state, t)] = R[(t, state)] = z[state & 1]
assert sum(val for (s,t), val in R.items() if s == t) == 10000


def action(word, state):
    """Action of a normal ordered *or arbitrary* CAR word on a Fock ket.

    Each factor is ('+', j) or ('-', j).  Rightmost factor acts first.
    Returns final bit-mask and exact integer sign or (-1,0) for zero.
    """
    sign = 1
    for typ, j in reversed(word):
        bit = 1 << j
        occupied = (state & bit) != 0
        if (typ == '+' and occupied) or (typ == '-' and not occupied):
            return (-1, 0)
        if (state & (bit - 1)).bit_count() & 1:
            sign = -sign
        state ^= bit
    return state, sign


def adj(word):
    return tuple(('+' if op == '-' else '-', j) for op,j in reversed(word))


def moment(word):
    """10000 times Tr(rho O), for the signed rho=R/10000."""
    total = 0
    for (bra, ket), weight in R.items():
        out, sign = action(word, ket)
        if out == bra:
            total += weight * sign
    return total


def gram(words, anti=False):
    """Scaled Gram/anticommutator matrix of all listed CAR operators."""
    n = len(words)
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            v = moment(adj(words[i]) + words[j])
            if anti:
                v += moment(words[j] + adj(words[i]))
            A[i][j] = A[j][i] = v
    return A


def blocks(A):
    unseen = set(range(len(A)))
    comps = []
    while unseen:
        stack = [min(unseen)]
        unseen.remove(stack[0])
        comp = []
        while stack:
            i = stack.pop()
            comp.append(i)
            for j in tuple(unseen):
                if A[i][j] != 0:
                    unseen.remove(j)
                    stack.append(j)
        comps.append(sorted(comp))
    return comps


def ldlt_pivots(A, indices):
    """Fractions only; verifies Hermitian PSD via positive unpivoted LDL."""
    n = len(indices)
    L = [[Fraction(int(i==j)) for j in range(n)] for i in range(n)]
    d = [Fraction(0)] * n
    for k in range(n):
        i = indices[k]
        d[k] = Fraction(A[i][i]) - sum(L[k][m]**2 * d[m] for m in range(k))
        if d[k] <= 0:
            raise AssertionError(f"nonpositive pivot {d[k]} at block index {k}")
        for t in range(k+1, n):
            j = indices[t]
            L[t][k] = (Fraction(A[j][i]) - sum(L[t][m]*L[k][m]*d[m] for m in range(k))) / d[k]
    return d


def exact_check(name, A, expected):
    assert all(A[i][j] == A[j][i] for i in range(len(A)) for j in range(len(A)))
    cc = blocks(A)
    pivots = [p for comp in cc for p in ldlt_pivots(A, comp)]
    assert min(pivots) == Fraction(expected)
    print(f"{name:5} dim={len(A):2} blocks={len(cc):2} largest={max(map(len,cc)):2} minimum_scaled_LDL_pivot={min(pivots)}")
    return min(pivots)

pairs = list(combinations(range(M),2))
triples = list(combinations(range(M),3))
P = gram([(('-',i),('-',j)) for i,j in pairs])
Q = gram([(('+',i),('+',j)) for i,j in pairs])
G = gram([(('+',i),('-',j)) for i in range(M) for j in range(M)])
T1 = gram([(('+',i),('+',j),('+',k)) for i,j,k in triples], anti=True)
T2 = gram([(('+',i),('+',j),('-',k)) for i,j in pairs for k in range(M)], anti=True)
for name, A, expected in [
    ('P',P,313),
    ('Q',Q,Fraction(870727,1901)),
    ('G',G,Fraction(36303,961)),
    ('T1',T1,Fraction(44409,533)),
    ('T2',T2,Fraction(670059,5167))]:
    exact_check(name,A,expected)

# Exact 1RDM positivity and the upper bound gamma < I.
gamma = [[moment((('+',j),('-',i))) for j in range(M)] for i in range(M)]
assert sum(gamma[i][i] for i in range(M)) == 30000
assert all(gamma[i][j] == gamma[j][i] for i in range(M) for j in range(M))
hole = [[10000 * int(i==j) - gamma[i][j] for j in range(M)] for i in range(M)]
print('gamma_min_scaled_pivot',min(ldlt_pivots(gamma,list(range(M)))))
print('I_minus_gamma_min_scaled_pivot',min(ldlt_pivots(hole,list(range(M)))))

p,q,r=0,1,2
X=(('+',p),('+',q),('-',r))
tau = moment(adj(X)+X) + moment(X+adj(X))
c = moment((('+',r),('-',q)))
assert tau == 252 and c == 1689
assert Fraction(c,10000)**2 - Fraction(tau,10000) == Fraction(332721,100000000)
print('tau',Fraction(tau,10000),'c',Fraction(c,10000),'positive_gap',Fraction(332721,100000000))
print('PURE-PYTHON EXACT LOCAL CERTIFICATE: PASS')
