# Choice-number thresholds of complete bipartite graphs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24640259.svg)](https://doi.org/10.5281/zenodo.24640259)

Supplementary research software and exact integer certificates for **Beyond the First Two Choice-Number Thresholds of Complete Bipartite Graphs**, by Julian Allagan, Benkam Bobga Jr., Kevin Pereyra, Fidele F. Ngwane, and Shanzhen Gao.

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

The verifier checks the enumerator’s incidence-vector and orbit counts, the surviving support pattern, hitting-set profile, and certified bound. The article gives explicit matching upper constructions and proofs of completion uniqueness. `threshold_dual_certificates.json` contains the ten sparse integer dual certificates. Color and list indices in the programs are zero-based. The enumerator supports only the three parameter pairs above.

For an independent count of labelled incidence vectors (no compiler needed):

```bash
python3 independent_incidence_count.py 2 3
python3 independent_incidence_count.py 2 4
python3 independent_incidence_count.py 3 3
```

This second implementation uses different support ordering and explicit forbidden support combinations. It checks the raw counts, not orbit reduction or covering lower bounds.

## Check the looped K5 construction

```bash
python3 looped_K5_check.py
```

Expected output includes `tau = 5`, `h = {5: 1125, 6: 1625, 7: 25}`, weighted lower bound 1451, a completion of size 1451, and `True` for the non-colorability test over all 5^7 choice functions. This verifies the upper construction for t_2(5) = 1451; the matching lower bound is certified separately below.

## Verify the fourth threshold: t_2(5) = 1451

```bash
python3 verify_t2_5.py
```

This standalone Python verifier uses the structural classification at deficit two. It requires no optimization solver. The 3,209 two-center configurations include six requiring additional integer dual certificates, all of which pass. The 3,474 triangle-plus-center configurations give a lower bound of 1492. The 277,791 labelled five-list core vectors have minimum 1451, attained uniquely by the looped K5 core. With the two isolated lists, this proves the exact threshold and uniqueness of the family on the fixed part, not uniqueness of its completion. See `verify_t2_5.log` for the full verification output. A fresh run reproduced the supplied log exactly.

## Count the optimal completions at t_2(5)

```bash
python3 verify_t2_5_completions.py
```

The manuscript classifies every optimal completion of the looped K5 core with two isolated blocks. There are exactly 2^65 completions on a fixed color set. The script verifies the induced permutation cycle counts used in Burnside’s lemma, giving exactly 153,723,052,683,169,792 isomorphism classes. Its output is recorded in `verify_t2_5_completions.log`.

## Additional analytical checks

```bash
python3 audit_new_inequalities.py
python3 verify_canonical_extensions.py
```

Run the first command after building `enum` as above. It checks the strengthened random-order inequality, the finite-size bound, and list-adjunction inequalities. The second checks the canonical cardinality distribution, extension inequality, line partitions and partial-list adjunction on small instances. These checks supplement the analytical proofs.

## Restricted core searches

The first argument is the number `r` of core lists; the second is `ell`. Padding uses `b = ell + 2 - r` isolated lists. The scripts enumerate admissible incidence vectors eligible for the exact padding formula (the padding theorem). With `b = 1`, they require no size-`r` minimal hitting set; with `b >= 2`, they include non-tight cores. They do not enumerate every admissible family of `ell+2` lists. The resulting minima are restricted-class values, not unrestricted threshold lower bounds.

The following runs are recorded in `supplementary_search_log.txt` (author-supplied output):

| Command | Minimum covering number | Labelled eligible vectors |
|---|---:|---:|
| `python3 graph_core_search.py 5 6` | 21972 | 222190 |
| `python3 graph_core_search.py 6 6` | 21840 | 1872751 |
| `python3 graph_core_search.py 5 7` | 388423 | 681460 |
| `python3 graph_core_search.py 6 7` | 383131 | 5849281 |
| `python3 core_search.py 4 6` | 22464 | 36659 |
| `python3 core_search.py 5 6` | 21972 | 1122945 |

The largest searches may take several minutes. The revised graph search evaluates the entirely disjoint vector too, whenever padding permits; it had already been included in the old count, and its covering number `ell^ell` is larger than the reported minima. The log preserves the original output verbatim.

```bash
python3 verify_analytic_tables.py
```

This exact-arithmetic check independently verifies the numerical comparisons in the concentration theorem and its accompanying table, including the exponential comparisons, and evaluates all six minimizing witnesses reported in the search log using the support polynomial. This witness check does not establish exhaustiveness of the larger searches. `threshold_verification_log.txt` records the fresh verification of all three finite classifications, the independent counts, the looped K5 construction, the analytic checks and two small core searches. The larger restricted searches have not all been independently rerun in this revision.

## Files

| File | Purpose |
|---|---|
| `threshold_incidence_enum.cpp` | Exhaustive enumeration and reduction under list permutations |
| `threshold_certificates.py` | Exact weighted, incidence, and integer-dual bound verification |
| `threshold_dual_certificates.json` | Stored integer certificates |
| `threshold_verification_log.txt` | Fresh certificate, count, construction and numerical verification output |
| `supplementary_search_log.txt` | Author-supplied restricted-search output and minimizing patterns |
| `independent_incidence_count.py` | Independent Python check of labelled incidence-vector counts |
| `verify_analytic_tables.py` | Exact rational comparisons and independent evaluation of logged core witnesses |
| `core_search.py` | Restricted incidence-core search, supports of size at most three |
| `graph_core_search.py` | Updated restricted graph-core search, including non-tight cores when padding permits |
| `looped_K5_check.py` | Explicit upper construction for t_2(5) = 1451 |
| `verify_t2_5.py` | Exact structural enumeration and integer certificates for t_2(5) = 1451 |
| `verify_t2_5.log` | Output of the structural verifier |
| `audit_new_inequalities.py` | Exact checks of the strengthened random-order and adjunction bounds |
| `verify_canonical_extensions.py` | Exact checks of canonical extensions and partial-list adjunction |
| `verify_t2_5_completions.py` | Exact cycle enumeration for the optimal-completion orbit count |
| `verify_t2_5_completions.log` | Output of the orbit-count verifier |
| `certificate_rerun.log`, `analytic_rerun.log`, `looped_rerun.log` | Supplementary rerun outputs for the original finite certificates, analytical tables and upper construction |
| `random_order_rerun.log`, `canonical_rerun.log` | Supplementary rerun outputs for the analytical inequality checks |
| `CITATION.cff` | Software citation and preferred manuscript citation (all five article authors) |

## Citation and release

Please cite the associated manuscript by Julian Allagan, Benkam Bobga Jr., Kevin Pereyra, Fidele F. Ngwane, and Shanzhen Gao, *Beyond the First Two Choice-Number Thresholds of Complete Bipartite Graphs*, and the specific release of this supplementary software. `CITATION.cff` lists all five article authors in the preferred citation; the existing software-author attribution is retained. Publication details and persistent identifiers can be added once assigned. For archival reproducibility, tag the manuscript-matched release and archive it with Zenodo. The software is distributed under the existing MIT license.
