"""Independent Python count of labelled admissible incidence vectors (Table 1).
Usage: python3 independent_incidence_count.py 2 3  (also 2 4, 3 3).
Singletons are determined by the row sums. This is a count cross-check, not
an orbit enumeration or a substitute for threshold_certificates.py.
"""
from itertools import combinations
from functools import lru_cache
import sys

EXPECTED={(2,3):8013,(2,4):353391,(3,3):1082375}


def count(k,l):
    m=k+l; full=(1<<m)-1
    # Different ordering from the C++ enumeration.
    supports=[s for s in range(1,full) if 2<=s.bit_count()<=k+1]
    n=len(supports)
    vertices=[tuple(i for i in range(m) if s>>i&1) for s in supports]
    incompatible=[0]*n
    triples=[{} for _ in supports]
    pairs=[[sum(1<<v for v in e) for e in combinations(V,2)] for V in vertices]
    for i,j in combinations(range(n),2):
        a,b=supports[i],supports[j]
        forbidden=(a|b)==full if k==3 else (
            (a.bit_count()==3 and (b&~a).bit_count()>=2) or
            (b.bit_count()==3 and (a&~b).bit_count()>=2))
        if forbidden:
            incompatible[i]|=1<<j; incompatible[j]|=1<<i
    if k==2 and m>=6:
        for i,j,h in combinations(range(n),3):
            if any(not (a&b or a&c or b&c) for a in pairs[i] for b in pairs[j] for c in pairs[h]):
                triples[i][j]=triples[i].get(j,0)|(1<<h)
                triples[j][i]=triples[j].get(i,0)|(1<<h)
                triples[i][h]=triples[i].get(h,0)|(1<<j)
                triples[h][i]=triples[h].get(i,0)|(1<<j)
                triples[j][h]=triples[j].get(h,0)|(1<<i)
                triples[h][j]=triples[h].get(j,0)|(1<<i)
    capacity=[l]*m
    active=[]
    def rec(allowed):
        result=1  # Complete the current partial vector by singleton supports.
        while allowed:
            bit=allowed&-allowed; allowed^=bit; j=bit.bit_length()-1
            V=vertices[j]; cap=min(capacity[i] for i in V)
            if cap==0: continue
            rem=allowed&~incompatible[j]
            for i in active: rem&=~triples[j].get(i,0)
            active.append(j)
            for _ in range(cap):
                for i in V:capacity[i]-=1
                result+=rec(rem)
            for i in V:capacity[i]+=cap
            active.pop()
        return result
    return rec((1<<n)-1)

if __name__=='__main__':
    k,l=map(int,sys.argv[1:]); expected=EXPECTED[k,l]
    raw=count(k,l)
    assert raw==expected,(raw,expected)
    print(f'k={k}, ell={l}: raw={raw} (independent Python count verified)')
