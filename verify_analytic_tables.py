"""Exact checks for Theorem 7.3, Table 3 and reported restricted-search witnesses.
No numerical solver. Witness checks do not certify exhaustiveness of the search.
"""
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod
from pathlib import Path
from ast import literal_eval
import re


def u2(l):
    return l**l - 2*(l-1)**l + (l-2)**l + l*(l-2)**(l-2)


def sigma(r):
    return 1-F(r,r+1)**(r+1)


def concentration():
    for l in range(5,10):
        u=F(1451 if l==5 else u2(l),l**l)
        b=min(F(11,16),sigma(l+1))
        c=F(11,16)*min(F(11,16),sigma(l-2))
        d=min(sigma(i)*sigma(j) for i in range(1,l) for j in range(1,l-i+1))
        assert min(b,c,d)>u
        print(f'ell={l}: all finite comparisons passed; {float(u):.5f}, {float(c):.5f}, {float(d):.5f}')
    # Rigorous rational bounds for exp(1) and exp(6/25) via series and geometric tail.
    def exp_bounds(t,n=12):
        low=sum((t**j/factorial(j) for j in range(n+1)),F(0))
        tail=t**(n+1)/factorial(n+1)/(1-t/F(n+2))
        return low,low+tail
    el,eh=exp_bounds(F(1)); assert F(2718,1000)<el<=eh<F(27183,10000)
    xl,xh=1/eh,1/el
    _,a=exp_bounds(F(6,25))
    # phi(10) = (1+2/27)x + (exp(6/25)-9/5)x^2, x=1/e.
    assert a<F(9,5)
    phi_upper=(1+F(2,27))*xh+(a-F(9,5))*xl**2
    assert F(11,16)*(1-xh)>F(4345,10000)
    assert (1-xl)**2+phi_upper/10<F(432,1000)
    assert F(13,10)*phi_upper<F(421,1000)<2*xl*(1-xh)
    print('ell>=10: all exponential comparisons certified by rational bounds')


def witness(r,l,entries,expected):
    z=dict(entries); assert len(z)==len(entries)
    assert all(1<=len(s)<=3 and all(0<=i<r for i in s) and v>0 for s,v in z.items())
    assert all(sum(v for s,v in z.items() if i in s)==l for i in range(r))
    supports=[(sum(1<<i for i in s),v) for s,v in entries]
    h={}; full=(1<<r)-1
    for k in range(1,r+1):
        for P in combinations(supports,k):
            union=0
            for s,v in P: union|=s
            if union!=full: continue
            # Every selected support must have a private index.
            if not all(any(s>>i&1 and sum(t>>i&1 for t,w in P)==1 for i in range(r)) for s,v in P):continue
            h[k]=h.get(k,0)+prod(v for s,v in P)
    b=l+2-r
    assert min(h)>=r-2 and max(h)<=l
    val=sum(n*l**(l-k) for k,n in h.items())
    assert val==expected,(r,l,val,expected)
    print(f'r={r}, ell={l}: logged witness cov={val}, core profile={dict(sorted(h.items()))}')


def logged_witnesses():
    lines=Path(__file__).with_name('supplementary_search_log.txt').read_text().splitlines()
    count=0
    for i,line in enumerate(lines):
        m=re.search(r'r=(\d+) ell=(\d+): best cov (\d+)',line)
        if not m: continue
        r,l,val=map(int,m.groups()); nextline=lines[i+1].strip()
        if nextline.startswith('edges:'):
            left,right=nextline.removeprefix('edges: ').split('  loops: ')
            entries=literal_eval(left)+[((v,),n) for v,n in literal_eval(right)]
        else: entries=literal_eval(nextline)
        witness(r,l,entries,val);count+=1
    assert count==6
    print('All six reported minimizing witnesses verified (not an exhaustive rerun).')

if __name__=='__main__':
    concentration(); logged_witnesses()
