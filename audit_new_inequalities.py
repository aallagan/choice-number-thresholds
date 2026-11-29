from threshold_certificates import lists_of, minimal
import subprocess
from collections import Counter
from math import prod

def wscaled(H,s,r):
    return sum(s**(r-t.bit_count()) for t in H)

def verify_weighted(L,s):
    r=len(L)
    cols=Counter()
    for c in set().union(*(set(row) for row in L)):
        cols[tuple(i for i,row in enumerate(L) if c in row)]+=1
    items=list(cols.items())
    abstract=[[j for j,(S,n) in enumerate(items) if i in S] for i in range(r)]
    H=minimal(abstract)
    def weight_numerator(T):
        return prod(items[j][1] for j in range(len(items)) if T>>j&1)
    total=0; W=0
    for T in H:
        t=T.bit_count(); q=r-t; n=weight_numerator(T)
        total+=r*2**q*n*s**(2*r-t)-2**q*q*n*n*s**(2*r-2*t)
        W+=n*s**(r-t)
    assert total>=r*s**(2*r)
    d=r-min(T.bit_count() for T in H)
    assert W*2**d>=s**r and (d==0 or W*2**d>s**r)
    assert W*2**d*(r*s-d)>=s**r*r*s
    return W
n=0; deletions=0
for k,s in [(2,3),(2,4),(3,3)]:
    data=subprocess.run(['./enum',str(k),str(s)],check=True,capture_output=True,text=True).stdout.splitlines()
    for line in data:
        L=lists_of(k,s,tuple(map(int,line)));r=len(L);H=minimal(L)
        W=verify_weighted(L,s)
        assert W==wscaled(H,s,r)
        for i in range(r):
            old=L[:i]+L[i+1:]; Wold=wscaled(minimal(old),s,r)
            assert W<=Wold and s*Wold<=(2*s-1)*W
            deletions+=1
        n+=1
    print(k,s,len(data),'orbits: new weighted random-order and one-list inequalities passed')
print(n,'support models;',deletions,'single-list deletions verified in exact integer arithmetic')
