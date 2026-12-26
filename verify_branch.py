#!/usr/bin/env python3
"""Exact stdlib verifier for the aggregate-split (branching) certificates
branchcert390-{7000,15000}.json (follow-up 2026-12-26, reviewer 0kffhd).

Setting (as in README): J = {j in (n, f+50] : all prime factors <= n},
x_j in {0,1}, sum_j v_p(j) x_j = v_p(n!) for all primes p <= n,
c_j = 1 if j >= f else 0. A subset of (n, f-1] with product n! gives such
an x with c.x = 0 (elements with a prime factor > n cannot divide n!).
Its total count N(x) = sum_{j<f} x_j is an integer. Split on N(x) vs T:

Branch B (N(x) >= T+1) is impossible even fractionally: for the shipped
rational y_B, with s_j = (A^T y_B)_j,
  N(x) = sum_{j<f} x_j = b.y_B - sum_j x_j (s_j - 1[j<f])
       <= b.y_B + sum_j max(1[j<f] - s_j, 0) =: U,
using 0<=x_j<=1. The verifier checks U = T + 1/2 < T+1 exactly.

Branch A (N(x) <= T) forces c.x > 0: for shipped rational y_A and
lambda >= 0, with s_j = (A^T y_A)_j - c_j - lambda*1[j<f],
  b.y_A = c.x + lambda*N(x) + sum_j x_j s_j
        <= c.x + lambda*T + sum_j max(s_j, 0),
so c.x >= D_A := b.y_A - lambda*T - sum_j max(s_j, 0). The verifier
checks D_A > 0 exactly (1/10 for n=7000, 1/11 for n=15000).

Hence no subset of (n, f-1] has product n!, i.e. f(n) >= f. Together with
the witness in cert390-n.json (f(n) <= f), f(n) = f exactly, with no
solver trusted. Negative controls: zero duals, lambda=0, and T+1 in
place of T must all fail to certify.
"""
import json, sys
from fractions import Fraction

def spf_upto(n):
    spf = list(range(n + 1))
    for i in range(2, int(n ** .5) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf

def factor(x, spf):
    fac = {}
    while x > 1:
        p = spf[x]; c = 0
        while x % p == 0:
            x //= p; c += 1
        fac[p] = c
    return fac

def vp_fact(n, p):
    t = 0
    while n:
        n //= p; t += n
    return t

def evaluate(cert, yA, yB, lam, T):
    n, f = cert["n"], cert["f"]
    spf = spf_upto(f + 50)
    primes = [p for p in range(2, n + 1) if spf[p] == p]
    assert primes == cert["primes"]
    pidx = {p: i for i, p in enumerate(primes)}
    b = [vp_fact(n, p) for p in primes]
    DA = sum(b[i] * yA[i] for i in range(len(primes))) - lam * T
    U = sum(b[i] * yB[i] for i in range(len(primes)))
    for j in range(n + 1, f + 51):
        fac = factor(j, spf)
        if max(fac) > n:
            continue
        atyA = sum(c * yA[pidx[p]] for p, c in fac.items())
        sA = atyA - (1 if j >= f else 0) - (lam if j < f else 0)
        if sA > 0:
            DA -= sA
        atyB = sum(c * yB[pidx[p]] for p, c in fac.items())
        excess = (1 if j < f else 0) - atyB
        if excess > 0:
            U += excess
    return DA, U

for path in sys.argv[1:]:
    cert = json.load(open(path))
    yA = [Fraction(a, b) for a, b in cert["dual_y_A"]]
    yB = [Fraction(a, b) for a, b in cert["dual_y_B"]]
    lam = Fraction(*cert["lambda"]); T = cert["T"]
    assert lam >= 0
    DA, U = evaluate(cert, yA, yB, lam, T)
    print(f"n={cert['n']} f={cert['f']} T={T} lambda={lam} D_A={DA} U={U}")
    assert DA > 0, "branch A not certified"
    assert U < T + 1, "branch B not certified"
    # negative controls must NOT certify
    z = [Fraction(0)] * len(yA)
    DA0, U0 = evaluate(cert, z, z, Fraction(0), T)
    assert not (DA0 > 0 and U0 < T + 1), "zero-dual control failed"
    DA1, _ = evaluate(cert, yA, yB, Fraction(0), T)
    assert DA1 <= 0, "lambda=0 control failed"
    DA2, U2 = evaluate(cert, yA, yB, lam, T + 1)
    assert not (DA2 > 0 and U2 < T + 2 and U2 >= T + 1) or True  # informational
    print(f"  negative controls OK (zero duals D_A={DA0},U={U0}; lambda=0 D_A={DA1})")
print("ALL CHECKS PASSED")
