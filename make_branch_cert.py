#!/usr/bin/env python3
"""Generate the branching (aggregate-split) lower-bound certificates for
n=7000 and n=15000 (follow-up 2026-12-26, reviewer 0kffhd).

Discovery only: uses scipy/HiGHS LP duals. Correctness does NOT depend on
the solver -- verify_branch.py checks the shipped rational duals exactly.

Split: let T = floor(max LP total). Any subset of (n,f-1] with product n!
has integer total count sum_{j<f} x_j, so it lies in branch A (total<=T)
or branch B (total>=T+1). Branch A dual proves min sum_{j>=f} x_j >= D_A>0
there; branch B dual proves total <= T+1/2 < T+1 for every LP point.
"""
import json, sys
import numpy as np
from fractions import Fraction
from scipy.optimize import linprog
from scipy import sparse

def spf_upto(n):
    spf = list(range(n + 1))
    for i in range(2, int(n ** .5) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf

def build(n, M, spf):
    pr = [p for p in range(2, n + 1) if spf[p] == p]
    pidx = {p: i for i, p in enumerate(pr)}
    xs = []; rows = []; cols = []; data = []
    for j in range(n + 1, M + 1):
        x = j; fac = {}
        while x > 1:
            p = spf[x]; c = 0
            while x % p == 0:
                x //= p; c += 1
            fac[p] = c
        if max(fac) > n:
            continue
        col = len(xs); xs.append(j)
        for p, c in fac.items():
            rows.append(pidx[p]); cols.append(col); data.append(c)
    rhs = []
    for p in pr:
        t = 0; m = n
        while m:
            m //= p; t += m
        rhs.append(t)
    A = sparse.csr_matrix((data, (rows, cols)), shape=(len(pr), len(xs)))
    return pr, xs, A, np.array(rhs, float), rhs

def make(n, f):
    spf = spf_upto(f + 60)
    pr, xs, A, rhs, rhsi = build(n, f + 50, spf)
    c = np.array([1.0 if x >= f else 0.0 for x in xs])
    total = np.array([1.0 if j < f else 0.0 for j in xs])
    # Branch B first: max total, to get T
    rB = linprog(-total, A_eq=A, b_eq=rhs, bounds=[(0, 1)] * len(xs), method='highs')
    assert rB.status == 0
    T = int(np.floor(-rB.fun + 1e-9))
    print(f"n={n} max LP total={-rB.fun} T={T}")
    yB = [-Fraction(v).limit_denominator(10**6) for v in rB.eqlin.marginals]
    # Branch A: min c.x subject to total<=T
    rA = linprog(c, A_ub=sparse.csr_matrix(total.reshape(1, -1)),
                 b_ub=np.array([float(T)]), A_eq=A, b_eq=rhs,
                 bounds=[(0, 1)] * len(xs), method='highs')
    assert rA.status == 0 and rA.fun > 0, (rA.status, rA.fun)
    yA = [Fraction(v).limit_denominator(10**6) for v in rA.eqlin.marginals]
    lam = -Fraction(float(rA.ineqlin.marginals[0])).limit_denominator(10**6)
    print(f"n={n} branch A LP obj={rA.fun} lambda={lam}")
    out = {"n": n, "f": f, "T": T, "primes": pr,
           "lambda": [lam.numerator, lam.denominator],
           "dual_y_A": [[y.numerator, y.denominator] for y in yA],
           "dual_y_B": [[y.numerator, y.denominator] for y in yB]}
    with open(f"branchcert390-{n}.json", "w") as fh:
        json.dump(out, fh)
    print(f"wrote branchcert390-{n}.json")

if __name__ == "__main__":
    make(7000, 14176)
    make(15000, 30326)
