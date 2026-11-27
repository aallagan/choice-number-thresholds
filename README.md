# Choice-number thresholds of complete bipartite graphs

Supplementary research software and exact integer certificates for **Beyond the First Two Choice-Number Thresholds of Complete Bipartite Graphs**, by Julian Allagan, Benkam Bobga Jr., and Kevin Pereyra.

For integers ℓ ≥ 1 and k ≥ 0, let t_k(ℓ) be the least n for which K_(ℓ+k,n) is not ℓ-choosable. This repository documents the finite threshold certificates and selected constructions. The article supplies the mathematical proofs underlying the enumeration and bounds.

## Requirements

- Python 3.10 or newer.
- A C++17 compiler (tested with `g++`).
- No third-party Python packages are required to **verify** the stored certificates. The optional `--generate` mode in `threshold_certificates.py` requires NumPy and SciPy to propose new certificates; verification itself uses exact arithmetic.
- Run the commands below from the repository root. On Windows, WSL or a compatible C++17 toolchain may be used; with native Windows tools, use `enum.exe` instead of `./enum` and `python` instead of `python3` if appropriate. Do not use Python's `-O` flag, which disables assertions.

## Reproduce the exact threshold certificates

```bash
g++ -O3 -std=c++17 threshold_incidence_enum.cpp -o enum
python3 threshold_certificates.py ./enum 2 3
python3 threshold_certificates.py ./enum 2 4
python3 threshold_certificates.py ./enum 3 3
```

Expected results:

| (k, ℓ) | Admissible incidence vectors | Orbits | Surviving orbits | Threshold |
|---|---:|---:|---:|---:|
| (2, 3) | 8013 | 145 | 1 | 13 |
| (2, 4) | 353391 | 958 | 1 | 122 |
| (3, 3) | 1082375 | 2584 | 1 | 11 |

The enumerator reports incidence-vector counts and orbit counts on standard error; the verifier reports surviving patterns and checks the profile and certified bound. The article gives explicit matching upper constructions and proofs of completion uniqueness. `threshold_dual_certificates.json` contains the ten sparse integer dual certificates. Color and list indices in the programs are zero-based. The enumerator supports only the three parameter pairs above.

## Check the looped K5 construction

```bash
python3 looped_K5_check.py
```

Expected output includes `tau = 5`, `h = {5: 1125, 6: 1625, 7: 25}`, weighted lower bound 1451, a completion of size 1451, and `True` for the non-colorability test over all 5^7 choice functions. This verifies an upper bound t_2(5) ≤ 1451, not its optimality.

## Restricted core searches

The first argument is the number r of core lists; the second is ℓ. The padding has b = ℓ + 2 − r isolated lists. These searches optimize within the classes for which the exact padding formula applies, not over all admissible families of ℓ+2 lists. In particular, with b = 1 they exclude non-tight cores. The graph-core search additionally excludes the entirely disjoint core. Use the supplied parameter pairs rather than arbitrary inputs.

```bash
python3 core_search.py 5 4
python3 core_search.py 5 5
python3 core_search.py 5 6
python3 graph_core_search.py 4 3
python3 graph_core_search.py 5 4
python3 graph_core_search.py 5 5
python3 graph_core_search.py 6 6
python3 graph_core_search.py 6 7
```

The reported target values in the supplied scripts are 122, 1451, 21972 for the first three commands, and 13, 122, 1451, 21840, 383131 for the last five. These larger restricted searches may be expensive. The targets are supplied by the authors' scripts; they are not asserted to be newly independently rerun in the present packaging step. Archive full fresh output before citing restricted-search results. They do not settle t_2(5) or any unrestricted threshold for ℓ ≥ 5.

## Files

| File | Purpose |
|---|---|
| `threshold_incidence_enum.cpp` | Exhaustive enumeration and reduction under list permutations |
| `threshold_certificates.py` | Exact weighted, incidence, and integer-dual bound verification |
| `threshold_dual_certificates.json` | Stored integer certificates |
| `threshold_verification_log.txt` | Previous verification output |
| `core_search.py` | Restricted incidence-core search, supports of size at most three |
| `graph_core_search.py` | Updated restricted graph-core search, including non-tight cores when padding permits |
| `looped_K5_check.py` | Explicit construction and exhaustive check for t_2(5) ≤ 1451 |
| `CITATION.cff` | Citation metadata |

## Citation and release

Please cite the associated article and the specific version of this supplementary software. The article and software DOI can be added once assigned. For archival reproducibility, use a tagged release (e.g. `v1.0.0`) and archive it with Zenodo. Before public release, the authors should confirm licensing and metadata, and replace any preliminary logs with their final verification records.
