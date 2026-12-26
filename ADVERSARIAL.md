# Adversarial verification — Erdős 390

1. **Exact witness check.** `verify390.py` (stdlib only) checks for each n:
   witness elements distinct, in (n, f], max = f, no prime factor > n, and
   Σ v_p(j) = v_p(n!) for every prime p ≤ n. All six pass.
2. **Exact dual certificate.** D(y) recomputed with `Fraction` arithmetic:
   3/11, 0, 1/11, 1/11, 6/11, 0 for n = 6000, 7000, 8000, 9000, 10000,
   15000. The four positive values certify the lower bounds without
   trusting HiGHS (proof in README). n = 7000 and n = 15000 were
   originally solver-trusted (LP relaxation feasible at f−1); follow-up
   2026-12-26 certifies them by the aggregate-split duals in
   branchcert390-{7000,15000}.json, checked exactly by verify_branch.py
   with negative controls (zero duals and lambda=0 fail to certify).
   Branching on single fractional variables was tried first and does not
   close (LP objective stays 0 to depth 10); the total-count split does.
3. **Overlap with prior values.** The same code reproduces f(500) = 1020,
   f(1000) = 2025, f(5000) = 10126 from the Dec-2026 review.
4. **Bug caught by adversarial comparison.** An early pilot omitted the
   exclusion of j with a prime factor p > n and produced f(5000) = 10125,
   contradicting the Dec-2026 value; the witness check exposed elements
   2p (p > n) in the selection. Model fixed; all shipped values computed
   with the corrected formulation and exact witness verification.
5. **Negative controls.** Perturbing a witness element breaks the exponent
   equalities (checked in `verify390.py`); y = 0 gives D = 0, certifying
   nothing.
6. **Clean-copy test.** Fresh directory with the certificate JSONs and
   `verify390.py`; all checks rerun. See `clean_copy.log`. (Rediscovery
   via `solve390.py` needs scipy/HiGHS and is not part of the clean-copy
   verification path.)

Caveats: finite exact values only; the asymptotic constant question in
#390 remains open. No row is solver-trusted any more (2026-12-26).
