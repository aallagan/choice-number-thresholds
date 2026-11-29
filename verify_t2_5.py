"""Exact verification of t_2(5)=1451 via the three structural types.
Run: python3 verify_t2_5.py
Only the Python standard library is required. No solver is used.
The structural concentration, padding and covering inequalities are proved
in the manuscript. All numerical bounds here use integer arithmetic.
"""
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, combinations_with_replacement, product
from math import prod

S = 5
TARGET = 1451
FULL = 31

def minimal_covers(supports, target):
    """Inclusion-minimal covers by distinct supports, using private indices."""
    ans = []
    for k in range(1, target.bit_count()+1):
        for P in combinations(supports, k):
            if reduce(int.__or__, P, 0) & target != target:
                continue
            if all((p & target) & ~reduce(int.__or__, (q for q in P if q != p), 0) for p in P):
                ans.append(P)
    return ans

def weight_numerator(mass, covers, r):
    return sum(prod(mass[p] for p in C) * S**(r-len(C)) for C in covers)

def small_cores():
    """Five lists suffice: pad smaller cores to five using isolated lists."""
    supports = [p for p in range(1,32) if p.bit_count() <= 3]
    multi = [p for p in supports if p.bit_count() >= 2]
    covers = [C for C in minimal_covers(supports, FULL) if len(C)>=3]
    # Recursively choose positive nonsingleton multiplicities in support order.
    # A leaf is the unique completion by private colors. Deficit <=2 iff
    # no two positive nonsingleton supports have union [5].
    mass = [0]*32; remaining = [S]*5; active = []
    total=0; best=None; minimizers=[]
    def rec(start):
        nonlocal total,best,minimizers
        for i in range(5):mass[1<<i]=remaining[i]
        total+=1
        value=weight_numerator(mass,covers,5)
        if best is None or value<best:best=value;minimizers=[]
        if value==best:minimizers.append(tuple(mass))
        for j in range(start,len(multi)):
            p=multi[j]
            if any(p|q==FULL for q in active):continue
            rows=[i for i in range(5) if p>>i&1]
            cap=min(remaining[i] for i in rows)
            if not cap:continue
            active.append(p)
            for c in range(1,cap+1):
                mass[p]=c
                for i in rows:remaining[i]-=1
                rec(j+1)
            for i in rows:remaining[i]+=cap
            mass[p]=0;active.pop()
    rec(0)
    assert (total,best)==(277791,TARGET),(total,best)
    assert len(minimizers)==1 and all(minimizers[0][p]==(1 if p.bit_count()<=2 else 0) for p in supports)
    print(f'Type S: {total} labelled core vectors; minimum {best}; unique labelled minimizer (all singleton and pair masses one).',flush=True)

# Each triple records (|A intersect B|, |D intersect B|, |A intersect D intersect B|).
BLOCK_TYPES=[(x,y,g) for x in range(6) for y in range(6) for g in range(min(x,y)+1) if x+y-g<=5]

def block_multisets(m,a,b,start=0):
    if not m:
        yield ();return
    for i in range(start,len(BLOCK_TYPES)):
        x,y,g=BLOCK_TYPES[i]
        if x<=a and y<=b:
            for rest in block_multisets(m-1,a-x,b-y,i):yield ((x,y,g),)+rest

# Integer certificate weights, indexed by sorted signatures of the larger
# minimal hitting sets. A signature groups blocks of the same type; inside
# each block it records counts of common, A-only, D-only and unmarked colors.
# Its last entry gives the analogous outside counts (common, A-only, D-only).
CERTIFICATES={
 ((1,1,0),)*5: (3,[1]),
 ((0,1,0),)+((1,1,0),)*4: (12,[3,3,3,3,3,4,0,0,0,0]),
 ((0,1,0),(1,0,0))+((1,1,0),)*3: (16,[1,4,4,4,4,3,3,4,4,0,4,0,4,0,0,4]),
 ((0,1,0),)+((1,1,0),)*3+((2,1,0),): (4,[1,1]),
 ((1,0,0),)+((1,1,0),)*3+((1,2,0),): (4,[1,1]),
 ((0,0,0),)+((1,1,0),)*4: (15,[1,3,3,3,3,3,3,3,3,3]),
}

def bitmask(colors):return sum(1<<c for c in colors)

def minimal_sets(lists):
    H={0}
    for row in lists:H={T|1<<c for T in H for c in row}
    masks=list(map(bitmask,lists))
    out=[]
    for T in H:
        private=0
        for mask in masks:
            x=T&mask
            if x and not x&(x-1):private|=x
        if private==T:out.append(T)
    return out

def bits(T):
    while T:
        x=T&-T;yield x;T-=x

def two_center_certificate(bs,mu,scaled_weight):
    L=[list(range(i*5,i*5+5)) for i in range(5)];A=[];D=[];n=25;groups=[]
    for B,(x,y,g) in zip(L,bs):
        A+=B[:x];D+=B[:g]+B[x:x+y-g]
        groups.append([bitmask(part) for part in (B[:g],B[g:x],B[x:x+y-g],B[x+y-g:])])
    A+=list(range(n,n+mu));D+=list(range(n,n+mu));n+=mu
    na=5-len(A);A+=list(range(n,n+na));n+=na;D+=list(range(n,n+5-len(D)))
    H=minimal_sets(L+[A,D]);profile=Counter(T.bit_count() for T in H)
    assert min(profile)>=5 and sum(v*5**(7-k) for k,v in profile.items())==scaled_weight
    R=[T for T in H if T.bit_count()>5];f=profile[5]
    outside=[bitmask(i for i in colors if i>=25) for colors in (set(A)&set(D),set(A)-set(D),set(D)-set(A))]
    def key(T):
        return tuple(tuple(sorted(tuple((T&mask).bit_count() for mask in groups[j]) for j in range(5) if bs[j]==typ)) for typ in sorted(set(bs)))+(tuple((T&mask).bit_count() for mask in outside),)
    keys=sorted(set(map(key,R)));den,weights=CERTIFICATES[bs]
    assert mu==0 and len(keys)==len(weights) and all(isinstance(w,int) and w>=0 for w in weights)
    y=dict(zip(keys,weights));loads=defaultdict(int);numerator=0
    for T in R:
        w=y[key(T)];numerator+=w
        for C in combinations(bits(T),5):loads[sum(C)]+=w
    assert max(loads.values())<=den
    bound=f+(numerator+den-1)//den
    assert bound>TARGET
    return profile,den,numerator,bound

def two_centers():
    total=0;survivors=[]
    for bs in block_multisets(5,5,5):
        a=sum(x for x,y,g in bs);b=sum(y for x,y,g in bs)
        if a>b:continue # exchange the centers if necessary
        PA=prod(5-x for x,y,g in bs);PD=prod(5-y for x,y,g in bs)
        R=[5-x-y+g for x,y,g in bs];P0=prod(R)
        E=sum((x-g)*(y-g)*prod(R[:i]+R[i+1:]) for i,(x,y,g) in enumerate(bs))
        for mu in range(min(5-a,5-b)+1):
            total+=1
            C0=5*(a+b-5+mu)+(5-a-mu)*(5-b-mu)
            W=5**7-5*a*PA-5*b*PD+C0*P0+5*E
            if W<=25*TARGET:survivors.append((bs,mu,W))
    assert total==3209 and len(survivors)==6 and set(bs for bs,mu,W in survivors)==set(CERTIFICATES)
    print(f'Type C: {total} block configurations; {len(survivors)} require additional certificates.',flush=True)
    for bs,mu,W in sorted(survivors):
        profile,den,num,bound=two_center_certificate(bs,mu,W)
        print(f'  {bs}, mu={mu}: h={dict(sorted(profile.items()))}; D={den}; sum={num}; lower bound={bound}',flush=True)

def triangle_center():
    supports=[p for p in range(1,16) if (p&7).bit_count()<=2]
    cs3=minimal_covers(supports,7);cs4=minimal_covers(supports,15)
    leafs={d:[p for p in combinations_with_replacement(range(6),3) if sum(p)==d] for d in range(6)}
    total=0;best=None;witness=None
    for x,y,z in product(range(1,6),repeat=3):
        if not x>=y>=z:continue # permutations of the triangle vertices
        a,b,c=5-x-y,5-x-z,5-y-z
        if min(a,b,c)<0:continue
        base={1:a,2:b,4:c,3:x,5:y,6:z}
        for split in product(*(range(v+1) for v in base.values())):
            t=sum(split)
            if t>5:continue
            mass=[0]*16
            for (mask,v),k in zip(base.items(),split):mass[mask]=v-k;mass[mask|8]=k
            w=weight_numerator(mass,cs3,3)
            for y0 in range(6-t):
                mass[8]=y0
                v=weight_numerator(mass,cs4,4)
                for ls in leafs[5-t-y0]:
                    total+=1
                    # W_s = w/5^3 + (v/5^4-w/5^3)*prod(5-l_i)/5^3
                    W=w*5**4+(v-5*w)*prod(5-i for i in ls)
                    if best is None or W<best:best=W;witness=(tuple(mass),ls)
    assert total==3474 and best>25*TARGET,(total,best)
    print(f'Type T: {total} configurations; minimum scaled weight 5^7 W={best}; covering lower bound={(best+24)//25}.',flush=True)
    print('  witness (support-indexed multiplicities, leaf intersections):',witness,flush=True)

if __name__=='__main__':
    two_centers();triangle_center();small_cores()
    print('All structural types certified: t_2(5)=1451. The unique extremal family on M is the looped K5 core with two isolated lists.')
