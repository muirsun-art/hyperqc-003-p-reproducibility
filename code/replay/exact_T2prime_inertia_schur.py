#!/usr/bin/env python3
"""Exact rational inertia of 6-orbital T2' via positive T2 block Schur complement.
Imports frozen certificate only for exact signed local 3-body RDM moments and full T2.
Does not rely on floating-point eigenvalues or full 96x96 symbolic inversion.
"""
import contextlib,io,importlib.util
from pathlib import Path
from fractions import Fraction
from sympy import Matrix, det
src=str(Path(__file__).with_name('pure_python_local_certificate.py'))
spec=importlib.util.spec_from_file_location('frozen_cert',src)
c=importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(c)
tri=[(('+',i),('+',j),('-',k)) for i,j in c.pairs for k in range(6)]
lin=[(('+',i),) for i in range(6)]
A=Matrix(c.T2)
K=Matrix(90,6,lambda u,v: c.moment(c.adj(tri[u])+lin[v]))
H=Matrix(6,6,lambda u,v:c.moment(c.adj(lin[u])+lin[v]))
assert A.shape==(90,90) and K.shape==(90,6)
# Exploit zero off-block to avoid one enormous exact inverse.
S=H.copy()
for block in c.blocks(c.T2):
    I=list(block)
    sub=A.extract(I,I)
    kc=K.extract(I,list(range(6)))
    sol=sub.inv()*kc
    S -= kc.T*sol
assert S==S.T
prin=[Matrix(S[:n,:n]).det(method='domain-ge') for n in range(1,7)]
assert all(x!=0 for x in prin)
seq=[1]+[(-1 if x<0 else 1) for x in prin]
ratios=[prin[0]]+[prin[i]/prin[i-1] for i in range(1,6)]
nneg=sum(1 for q in ratios if q<0)
print('SCHUR_SHAPE',S.shape)
print('SCHUR_NONZERO',sum(x!=0 for x in S))
print('LEADING_MINOR_SIGNS',seq)
print('DIAGONAL_LDL_SIGNS',[('NEG' if r<0 else 'POS') for r in ratios])
print('LOCAL_T2PRIME_NEGATIVE_INERTIA_EXACT',nneg)
assert nneg==1
print('EXACT_T2PRIME_INERTIA_PASS')
