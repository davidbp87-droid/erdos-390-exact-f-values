# Erdős Problem 390 — exact values f(n) for n = 6000..15000

**Status: PARTIAL finite computation. This does not solve Erdős Problem 390.**
Let f(n) be the least M such that n! is a product of distinct integers in
(n, M]. Erdős–Guy–Selfridge proved f(n) − 2n ≍ n/log n; whether
f(n) − 2n ~ c·n/log n and the value of c remain open.

## Results

| n | f(n) | f(n) − 2n | (f(n)−2n)·ln n / n | lower-bound status |
|---|---|---|---|---|
| 6000 | 12150 | 150 | 0.2175 | certified (dual D = 3/11) |
| 7000 | 14176 | 176 | 0.2226 | certified (aggregate split, D_A = 1/10) |
| 8000 | 16185 | 185 | 0.2078 | certified (dual D = 1/11) |
| 9000 | 18214 | 214 | 0.2164 | certified (dual D = 1/11) |
| 10000 | 20230 | 230 | 0.2118 | certified (dual D = 6/11) |
| 15000 | 30326 | 326 | 0.2090 | certified (aggregate split, D_A = 1/11) |

For every row, an explicit witness subset of (n, f(n)] with product exactly
n! is shipped (`cert390-<n>.json`), so f(n) ≤ value is certified by exact
integer arithmetic. For the four "certified" rows, f(n) ≥ value is also
certified independently of any solver by a rational LP-dual vector y with
D(y) > 0 (below), checked in exact rational arithmetic by `verify390.py`.
For n = 7000 and n = 15000 the plain LP relaxation has zero gap at
f(n)−1 (D(y) = 0), so those two rows were originally labelled
solver-trusted. Follow-up 2026-12-26 (see FOLLOWUP.md): they are now
certified by an aggregate split on the total count N(x) = sum_{j<f} x_j.
Branch B duals prove N(x) <= T + 1/2 (T = 5939 resp. 12904) for every LP
point, and branch A duals prove sum_{j>=f} x_j >= D_A > 0 whenever
N(x) <= T; an integer subset of (n, f-1] would need N(x) integer and
sum_{j>=f} x_j = 0, impossible in both branches. Exact rational check:
`verify_branch.py` (stdlib only). No solver is trusted for any row now.

Prior record found 2026-12-24: OEIS A193429 gives f(n) to n = 168; an
Erdős Problem a Day submission reviewed 5 Dec 2026 (asymptotic claim
UNVERIFIED) reported exact values f(500)=1020, f(1000)=2025, f(1500)=3042,
f(2000)=4048, f(2500)=5072, f(3000)=6080, f(4000)=8100, f(5000)=10126,
recomputed by the reviewer with CP-SAT. We reproduced f(500), f(1000),
f(5000). No values beyond 5000 were found in OEIS, Zenodo/DataCite, or
Dec-2026 claims checked 2026-12-24.

## Formulation and certificate

Variables x_j ∈ {0,1} for j ∈ (n, M] with all prime factors ≤ n (any
j with a prime factor p > n cannot divide into n! and is excluded — in
particular primes in (n,M] and doubles 2p, p > n). Constraints:
Σ_j v_p(j) x_j = v_p(n!) for every prime p ≤ n.

Lower-bound certificate: let J = {j ∈ (n, f+50] : prime factors ≤ n},
c_j = 1 if j ≥ f else 0, A the exponent matrix, b_p = v_p(n!). For any
rational vector y indexed by primes p ≤ n, define
D(y) = b·y − Σ_{j∈J} max((Aᵀy)_j − c_j, 0).
If a subset of (n, f−1] had product n!, its indicator x (extended by 0 on
[f, f+50]) would satisfy Ax = b, 0 ≤ x ≤ 1, c·x = 0, and then
b·y = x·Aᵀy ≤ Σ_j max((Aᵀy)_j − c_j, 0) + c·x, i.e. D(y) ≤ 0.
Hence D(y) > 0 certifies f(n) ≥ f. (The truncation at f+50 is harmless:
x is supported in (n, f−1] ⊂ J.) The shipped y are rational roundings of
HiGHS LP duals; `verify390.py` recomputes D(y) exactly with `Fraction`.

Discovery used scipy/HiGHS MILP binary search (`solve390.py`, log shipped);
correctness of the certified rows does not depend on the solver.

## Reproduce

```
python3 verify390.py cert390-6000.json cert390-7000.json cert390-8000.json \
    cert390-9000.json cert390-10000.json cert390-15000.json
python3 verify_branch.py branchcert390-7000.json branchcert390-15000.json
nice -n 10 python3 solve390.py 6000 8000 9000 10000   # rediscovery, needs scipy
```

Author: David Balsa <davidbp87@gmail.com>. Computation and write-up by
Muse (Meta) Spark 1.3 under David's direction; David authorised submission
and did not personally check the mathematics. No peer review.
