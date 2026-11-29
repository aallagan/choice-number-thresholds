"""Exact small-instance checks for the canonical cardinality formula, extension
bound, line partitions and partial-list adjunction. Python standard library.
The analytical proofs in the manuscript, not these tests, prove the theorems.
Run: python3 verify_canonical_extensions.py
"""
from itertools import combinations, product
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial, prod

@lru_cache(None)
def associated(r,b):
    if r==b==0:return 1
    if r<2*b or b==0:return 0
    return sum(comb(r-1,j-1)*associated(r-j,b-1) for j in range(2,r+1))

def profile_formula(l,k):
    result={}
    for d in range(k):
        h=0
        for b in range(d+1):
            r=b+d
            if r>k:continue
            a=associated(r,b)
            if not a:continue
            inner=sum((-1)**j*comb(k-r,j)*(l-r-j)**(l-b) for j in range(k-r+1))
            h+=factorial(l)//factorial(l-b)*comb(k,r)*a*inner
        if h:result[l+d]=h
    return result

def canonical_bruteforce(l,k):
    # Each block contributes a nonempty subset. A multiply occupied block
    # cannot contain an unmarked color, by the private-list criterion.
    blocks=[[1<<(i*l+j) for j in range(l)] for i in range(l)]
    centers=[sum(blocks[i][j] for i in range(l)) for j in range(k)]
    masks=[sum(b) for b in blocks]+centers
    choices=[row+[sum(c) for r in range(2,k+1) for c in combinations(row[:k],r)] for row in blocks]
    H=[]
    for parts in product(*choices):
        T=sum(parts)
        if not all(T&m for m in centers):continue
        private=0
        for m in masks:
            u=T&m
            if u and not u&(u-1):private|=u
        if private==T:H.append(T)
    return H

def bits(T):
    while T:
        x=T&-T;yield x;T-=x

def check_dual(l,H):
    counts=defaultdict(lambda:[0,0])
    for T in H:
        d=T.bit_count()-l
        if d not in (1,2):continue
        for C in combinations(bits(T),l):counts[sum(C)][d-1]+=1
    assert all(a*l*l+b*(l-2)<=(l-2)*l*l for a,b in counts.values())
    return len(counts)

def partition_lines(m,alphabet,required):
    # A line is represented explicitly as a list of words for these small tests.
    if m<=len(required):raise ValueError('need more coordinates than required symbols')
    for rest in product(alphabet,repeat=m-1):
        if required.issubset(rest):yield [(c,)+rest for c in alphabet]
    for c in required:
        for line in partition_lines(m-1,tuple(x for x in alphabet if x!=c),required-{c}):
            yield [(c,)+word for word in line]

def check_lines(l,k):
    alphabet=tuple(range(l-2)); required=set(range(k-2));m=l-1
    expected={w for w in product(alphabet,repeat=m) if required.issubset(w)}
    seen=set();line_count=0
    for line in partition_lines(m,alphabet,required):
        assert len(line)>=l-k
        assert len({i for i in range(m) if len({w[i] for w in line})>1})==1
        assert all(w not in seen and w in expected for w in line)
        seen.update(line);line_count+=1
    assert seen==expected
    return len(seen),line_count

def minimal(L):
    if any(not row for row in L):return []
    H={0}
    for row in L:H={T|1<<c for T in H for c in row}
    masks=[sum(1<<c for c in row) for row in L]
    def isminimal(T):
        private=0
        for m in masks:
            u=T&m
            if u and not u&(u-1):private|=u
        return private==T
    return [T for T in H if isminimal(T)]

def weight(L,s):return sum((Fraction(1,s**T.bit_count()) for T in minimal(L)),Fraction())

def adjunction_checks():
    # Exhaust all indexed base triples of 2-sets from a five-color palette;
    # test every one- or two-color appended set from the same palette.
    sets=list(combinations(range(5),2)); small=[(i,) for i in range(5)]+sets
    count=0
    for L in product(sets,repeat=3):
        W=weight(L,2)
        for D in small:
            t=Fraction(len(D),2);V=weight(L+(D,),2)
            assert t*W<=(1+t-Fraction(1,2))*V and V<=W
            count+=1
    return count

if __name__=='__main__':
    for l,k in [(2,1),(2,2),(3,2),(3,3),(4,2),(4,3),(4,4),(5,2),(5,3),(5,4),(5,5),(6,3)]:
        # ell=5,k=5 has (31)^5 block choices, so skip brute-force this one.
        if (l,k)==(5,5):continue
        H=canonical_bruteforce(l,k);p=dict(sorted(Counter(T.bit_count() for T in H).items()))
        assert p==profile_formula(l,k),(l,k,p,profile_formula(l,k))
        print(f'ell={l}, k={k}: exact profile {p}')
        if l>=k+3 and k>=2:
            print(f'  strengthened extension inequality: {check_dual(l,H)} subsets checked')
            print(f'  coordinate-line partition: {check_lines(l,k)} (words, lines)')
    print(f'Partial-list adjunction: {adjunction_checks()} exact checks passed')
