"""Supplementary material for "Beyond the First Two Choice-Number Thresholds of Complete
Bipartite Graphs" (J. Allagan, B. Bobga Jr., K. Pereyra).
Search all cores (tight or not), padded with b = ell+2-r >= 2 isolated blocks, using the
general padding formula cov = ell^b h_{r-2} + ell^{b-1} h_{r-1} + ell^{b-2} h_r.
(Originally: search 'tight cores': r lists of size ell (supports of size <=3), every minimal cover of [r]
by positive supports has size r-2 or r-1, padded with b=ell+2-r>=1 isolated blocks.
Then cov = ell^(b-1) * (ell*f + w).  Exhaustive over incidence vectors for given (r, ell)."""
import sys, time
from itertools import combinations

def setup(r):
    S = [frozenset(s) for k in (1, 2, 3) for s in combinations(range(r), k)]
    full = frozenset(range(r))
    covers = {r - 2: [], r - 1: [], 'bad': []}
    idx = {s: i for i, s in enumerate(S)}
    # minimal covers with at most r-1 sets
    def minimal(fam):
        for s in fam:
            rest = frozenset().union(*[t for t in fam if t is not s]) if len(fam) > 1 else frozenset()
            if s <= rest: return False
        return True
    for k in range(1, r):
        for fam in combinations(S, k):
            if frozenset().union(*fam) == full and minimal(fam):
                key = k if k >= r - 2 else 'bad'
                covers[key].append(tuple(idx[s] for s in fam))
    return S, covers

def search(r, ell):
    S, cov = setup(r)
    b = ell + 2 - r
    nS = len(S)
    bad = cov['bad']; F2 = cov[r - 2]; W1 = cov[r - 1]
    sing = [S.index(frozenset([i])) for i in range(r)]
    best = [None, None]
    z = [0] * nS; deg = [0] * r
    order = sorted(range(nS), key=lambda i: -len(S[i]))
    later = [[any(i in S[order[t]] for t in range(j + 1, nS)) for i in range(r)] for j in range(nS)]
    n_eval = [0]
    def val(hr):
        f = 0
        for c in F2:
            p = 1
            for i in c:
                p *= z[i]
                if not p: break
            f += p
        w = 0
        for c in W1:
            p = 1
            for i in c:
                p *= z[i]
                if not p: break
            w += p
        return ell ** b * f + ell ** (b - 1) * w + (ell ** (b - 2) * hr if hr else 0)
    def violates():
        for c in bad:
            if all(z[i] for i in c): return True
        return False
    def rec(j):
        if j == nS:
            hr = 1
            for i in sing: hr *= z[i]
            if hr and b < 2: return      # padding theorem needs b >= 2 for non-tight cores
            n_eval[0] += 1
            v = val(hr)
            if best[0] is None or v < best[0]:
                best[0] = v; best[1] = [(tuple(sorted(S[i])), z[i]) for i in range(nS) if z[i]]
            return
        i = order[j]; s = S[i]
        for c in range(min(ell - deg[t] for t in s), -1, -1):
            z[i] = c
            for t in s: deg[t] += c
            if not (c and len(s) > 1 and violates()) and all(deg[t] == ell or later[j][t] for t in range(r)):
                rec(j + 1)
            for t in s: deg[t] -= c
        z[i] = 0
    rec(0)
    return best, n_eval[0]

if __name__ == "__main__":
    r, ell = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time()
    (v, fam), n = search(r, ell)
    print(f"r={r} ell={ell}: best cov {v}  ({n} admissible core vectors, {time.time()-t0:.0f}s)")
    print("  ", fam)

# Reproduces Theorem 4.5 and Remark 4.6, e.g.  5 4 -> 122,  5 5 -> 1451,  5 6 -> 21972.
