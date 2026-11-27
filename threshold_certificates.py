"""Exact verifier for the three finite choice-number thresholds.
Build: g++ -O3 -std=c++17 threshold_incidence_enum.cpp -o enum
Verify: python3 threshold_certificates.py ./enum 2 4
Repeat for 2 3 and 3 3. Python 3.10+; no third-party libraries for verification.
Optional --generate uses SciPy to propose dual weights (never as a proof oracle).
The JSON file stores the ten sparse integer dual certificates needed by the search.
"""
import sys, subprocess, math, json
from pathlib import Path
from itertools import combinations
from fractions import Fraction

PATH=Path(__file__).with_name('threshold_dual_certificates.json')
EXPECTED={(2,3):(145,13,{3:9,4:12,5:0}),
          (2,4):(958,122,{4:108,5:56,6:0}),
          (3,3):(2584,11,{3:11,4:0,5:0,6:0})}

def supports(k,m):
    return [s for r in range(k+1,1,-1) for s in combinations(range(m),r)]
def lists_of(k,l,z):
    m=k+l; L=[[] for _ in range(m)]; c=0
    for s,n in zip(supports(k,m),z):
        for _ in range(n):
            for i in s:L[i].append(c)
            c+=1
    for row in L:
        while len(row)<l:row.append(c);c+=1
    assert all(len(row)==l for row in L)
    return L

def minimal(L):
    masks=[sum(1<<x for x in row) for row in L]
    H={0}
    for row in L:H={t|1<<x for t in H for x in row}
    ans=[]
    for t in H:
        private=0
        for mask in masks:
            u=t&mask
            if not u&(u-1):private|=u
        if private==t:ans.append(t)
    return sorted(ans)

def bits(t):
    while t:
        u=t&-t;yield u;t-=u

def dual_bound(R,cols,entry):
    den=entry['den']; y={int(t):v for t,v in entry['weights']}
    assert isinstance(den,int) and den>0 and len(y)==len(entry['weights'])
    assert set(y)<=set(R) and all(isinstance(v,int) and v>=0 for v in y.values())
    for row in cols.values():assert sum(y.get(R[i],0) for i in row)<=den
    return (sum(y.values())+den-1)//den

def propose(R,cols):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix
    rr=[];cc=[]
    for j,row in enumerate(cols.values()):
        for i in row:rr.append(j);cc.append(i)
    AT=csr_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(cols),len(R)))
    res=linprog(-np.ones(len(R)),A_ub=AT,b_ub=np.ones(len(cols)),bounds=(0,None),method='highs')
    assert res.success
    y=[max(0,round(float(v)*10**7)) for v in res.x]
    den=max(1,max(sum(y[i] for i in row) for row in cols.values()))
    g=math.gcd(den,*y);return {'den':den//g,'weights':[[str(t),v//g] for t,v in zip(R,y) if v]}

def certificate(H,l,target,key,entries,generate):
    f=sum(t.bit_count()==l for t in H); R=[t for t in H if t.bit_count()>l]
    if not R:return f,'forced'
    # Weighted extension inequality, with all arithmetic exact.
    w=sum((Fraction(1,l**(t.bit_count()-l)) for t in R),Fraction(0))
    lb=f+math.ceil(w); method='weighted'
    if lb>target:return lb,method
    cols={}
    for i,t in enumerate(R):
        for p in combinations(bits(t),l):cols.setdefault(sum(p),[]).append(i)
    maxcov=max(map(len,cols.values())); b=f+(len(R)+maxcov-1)//maxcov
    if b>lb:lb,method=b,'incidence'
    if lb>target:return lb,method
    if generate:
        entry=propose(R,cols)
        b=f+dual_bound(R,cols,entry)
        if b>lb:entries[key]=entry;lb,method=b,'integer dual'
    elif key in entries:
        b=f+dual_bound(R,cols,entries[key])
        if b>lb:lb,method=b,'integer dual'
    return lb,method

def main():
    exe,k,l=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); nclasses,target,profile=EXPECTED[k,l]
    generate='--generate' in sys.argv
    entries=json.loads(PATH.read_text()) if PATH.exists() else {}
    expected_raw={(2,3):8013,(2,4):353391,(3,3):1082375}[k,l]
    run=subprocess.run([exe,str(k),str(l)],text=True,capture_output=True,check=True)
    assert run.stderr.strip()==f'raw={expected_raw} orbits={nclasses}',run.stderr
    print(run.stderr.strip())
    data=run.stdout.splitlines()
    assert len(data)==nclasses and len(set(data))==nclasses
    expected_len=len(supports(k,k+l))
    assert all(len(s)==expected_len and all(c in '0123456789' and int(c)<=l for c in s) for s in data)
    survivors=[];methods={}
    for s in data:
        z=tuple(map(int,s));L=lists_of(k,l,z);H=minimal(L)
        assert min(t.bit_count() for t in H)>=l
        b,method=certificate(H,l,target,f'{k},{l}:{s}',entries,generate);methods[method]=methods.get(method,0)+1
        if b<=target:survivors.append((b,[(S,c) for S,c in zip(supports(k,k+l),z) if c],L,{i:sum(t.bit_count()==i for t in H) for i in range(l,k+l+1)}))
    print('orbits',len(data),'methods',methods,'survivors',len(survivors))
    for s in survivors:print(s)
    assert len(survivors)==1 and survivors[0][0]==target and survivors[0][-1]==profile
    # Check the actual surviving support pattern, not just its size profile.
    patterns={
        (2,3):[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],
        (2,4):[(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4)],
        (3,3):[(0,1,2),(0,3,4),(1,3,5),(2,4,5),(0,5),(1,4),(2,3)]}
    assert survivors[0][1]==[(S,1) for S in patterns[k,l]]
    if generate:PATH.write_text(json.dumps(entries,indent=2)+'\n')
if __name__=='__main__':main()
