"""Exact orbit count for the optimal completions of the looped K5 core.
The manuscript proves the classification; this script verifies the cycle table.
Only the Python standard library is required.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations

V = set(range(5))
E = list(combinations(range(5), 2)) + [(i, i) for i in range(5)]

def vertices(edges):
    return {v for e in edges for v in e}

H = {frozenset(q) for q in combinations(E, 4)
     if vertices(q) == V and all(vertices(set(q) - {e}) != V for e in q)}
assert len(H) == 65

def cycles(mapping):
    seen = set()
    lengths = []
    for x in mapping:
        if x in seen:
            continue
        y, n = x, 0
        while y not in seen:
            seen.add(y)
            n += 1
            y = mapping[y]
        lengths.append(n)
    return tuple(sorted(lengths))

counts = defaultdict(Counter)
fixed = 0
for p in permutations(range(5)):
    induced = {q: frozenset(tuple(sorted((p[u], p[v]))) for u, v in q) for q in H}
    assert set(induced.values()) == H
    lengths = cycles(induced)
    counts[cycles(dict(enumerate(p)))][len(lengths)] += 1
    fixed += 2**len(lengths)
    # A simultaneous exchange of the blocks requires alternating labels on
    # each cycle. The 65-element domain has an odd cycle, so fixes no labels.
    assert any(n % 2 for n in lengths)
expected = {(1,1,1,1,1): {65:1}, (1,1,1,2): {42:10},
            (1,2,2): {35:15}, (1,1,3): {25:20},
            (2,3): {16:20}, (1,4): {18:30}, (5,): {13:24}}
assert dict(counts) == expected
for typ, c in sorted(counts.items()):
    print(f'Vertex cycle type {typ}: {dict(c)} (induced cycle count: permutations)')
assert fixed % 240 == 0
answer = fixed // 240
assert answer == 153723052683169792
print(f'Four-color minimal core covers: {len(H)}')
print(f'Labelled optimal completions on the fixed color set: {2**65}')
print(f'Non-isomorphic optimal completions: {answer}')
