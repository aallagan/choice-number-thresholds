"""Supplementary material for "Beyond the First Two Choice-Number Thresholds of Complete
Bipartite Graphs" (J. Allagan, B. Bobga Jr., K. Pereyra).
Brute-force check of Theorem 4.5(iii): looped K_5 core padded by two isolated 5-blocks (ell=5, k=2)."""
from itertools import combinations, product
from fractions import Fraction
import math
ell=5
V=range(5); E=list(combinations(V,2))
col={}
for e in E: col[('e',e)]=len(col)
for v in V: col[('loop',v)]=len(col)
core=[[col[('e',e)] for e in E if v in e]+[col[('loop',v)]] for v in V]
B=[[len(col)+5*j+t for t in range(5)] for j in range(2)]
L=core+B
assert all(len(x)==ell for x in L) and len(L)==ell+2
cs={frozenset(t) for t in product(*L)}
H=[]
for T in cs:
    if all(any(T.intersection(row) == {c} for row in L) for c in T):
        H.append(T)
h={}
for T in H: h[len(T)]=h.get(len(T),0)+1
assert min(map(len,H)) == 5 and h == {5:1125, 6:1625, 7:25}
print("tau =",min(map(len,H)),"; h =",dict(sorted(h.items())))
W=sum(Fraction(1,ell**len(T)) for T in H)
print("weighted lower bound ceil(ell^ell W) =", math.ceil(ell**ell*W))
# completion from the padding theorem: drop d=|T|-ell block representatives (blocks fixed in order)
N=set()
for T in H:
    d=len(T)-ell
    drop=[j for j in range(2)][:d]
    N.add(frozenset(c for c in T if not any(c in B[j] for j in drop)))
assert len(N) == 1451 and all(len(x)==ell for x in N)
print("|completion| =",len(N))
ok=all(any(frozenset(c) in N for c in combinations(set(t), ell))
       for t in product(*L))
assert ok
print("non-colourable (all 5^7 colourings of M tested):",ok)
