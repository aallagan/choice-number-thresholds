"""Supplementary material for "Beyond the First Two Choice-Number Thresholds of Complete
Bipartite Graphs" (J. Allagan, B. Bobga Jr., K. Pereyra).
Graph cores (supports of size <= 2: edges and loops) on r vertices, every vertex of degree
ell (a loop counted once), nu <= 2.  The padded family K_G (+) b, b = ell+2-r, has
cov = ell^b h_{r-2} + ell^(b-1) h_{r-1} + ell^(b-2) h_r  (Theorem 4.2), where h_s counts minimal
edge covers with r-s star components.  A core with a loop at every vertex has h_r = 1 * prod(loops)
and is included in the padding-formula search only when b >= 2.
The search is exhaustive over padding-eligible multiplicity vectors, not over all
admissible families.
Reproduces Theorem 4.5 and Remark 4.6:  4 3 -> 13,  5 4 -> 122,  5 5 -> 1451,
  6 6 -> 21840,  6 7 -> 383131.
"""
import sys, time
from itertools import combinations

def run(r, ell):
    if r < 2 or ell < 1 or ell + 2 - r < 1:
        raise ValueError("Require r >= 2, ell >= 1 and at least one isolated block")
    b = ell + 2 - r
    E = list(combinations(range(r), 2))
    nE = len(E)
    # minimal covers as (set of edge indices, set of loop vertices) with s star components
    # enumerate star forests: partition-like search
    covers = {1: [], 2: []}
    def stars(vertices):
        """all ways to cover 'vertices' by stars (>=1 edge) and loops; yields (edges, loops, s)."""
        vs = sorted(vertices)
        if not vs:
            yield (), (), 0; return
        v = vs[0]; rest = vs[1:]
        # v is a loop
        for e, l, s in stars(rest):
            yield e, (v,) + l, s
        # v in a star: choose the star's vertex set containing v (size >= 2) and its centre
        for k in range(1, len(rest) + 1):
            for others in combinations(rest, k):
                S = (v,) + others
                rem = [x for x in rest if x not in others]
                centres = S if len(S) > 2 else S[:1]     # K_2: one orientation
                for c in centres:
                    edges = tuple(E.index(tuple(sorted((c, x)))) for x in S if x != c)
                    for e, l, s in stars(rem):
                        yield edges + e, l, s + 1
    for e, l, s in stars(range(r)):
        if s in covers: covers[s].append((e, l))
    best = [None, None]; cnt = [0]
    z = [0] * nE; deg = [0] * r
    def nu_ok():
        act = [E[i] for i in range(nE) if z[i]]
        for a, bb, c in combinations(act, 3):
            if len(set(a) | set(bb) | set(c)) == 6: return False
        return True
    def evaluate():
        loops = [ell - deg[v] for v in range(r)]
        hr = 1
        for v in range(r): hr *= loops[v]
        if hr and b < 2: return
        cnt[0] += 1
        def wsum(lst):
            t = 0
            for e, l in lst:
                p = 1
                for i in e:
                    p *= z[i]
                    if not p: break
                if p:
                    for v in l:
                        p *= loops[v]
                        if not p: break
                t += p
            return t
        f, w = wsum(covers[2]), wsum(covers[1])
        val = ell ** b * f + ell ** (b - 1) * w + (ell ** (b - 2) * hr if hr else 0)
        if best[0] is None or val < best[0]:
            best[0] = val
            best[1] = ([(E[i], z[i]) for i in range(nE) if z[i]], [(v, loops[v]) for v in range(r) if loops[v]])
    def rec(i):
        if i == nE:
            evaluate(); return
        a, c = E[i]
        for k in range(min(ell - deg[a], ell - deg[c]), -1, -1):
            z[i] = k; deg[a] += k; deg[c] += k
            if not k or nu_ok(): rec(i + 1)
            deg[a] -= k; deg[c] -= k
        z[i] = 0
    rec(0)
    return best, cnt[0]

if __name__ == "__main__":
    r, ell = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time()
    (v, fam), n = run(r, ell)
    print(f"graph cores r={r} ell={ell}: best cov {v} over {n} padding-eligible cores ({time.time()-t0:.0f}s)")
    print("   edges:", fam[0] if fam else None, " loops:", fam[1] if fam else None)
