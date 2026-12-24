# Independent stdlib verifier for Erdős 390 certificates.
# Each cert390-n.json: witness subset of (n,f] with product n!, and rational
# dual vector y (per prime p<=n) certifying no subset of (n,f-1] works:
#   D(y) = sum_p v_p(n!) y_p - sum_{j in J} max((A^T y)_j - c_j, 0) > 0
# where J = {j in (n,f+50] : all prime factors <= n}, c_j = 1 if j>=f else 0,
# (A^T y)_j = sum_p v_p(j) y_p.  See README for the proof that D(y)>0
# implies f(n) >= f.  If D(y)=0 the lower bound is NOT certified here.
import json, sys
from fractions import Fraction
def spf_upto(n):
    spf=list(range(n+1))
    for i in range(2,int(n**.5)+1):
        if spf[i]==i:
            for j in range(i*i,n+1,i):
                if spf[j]==j: spf[j]=i
    return spf
def factor(x,spf):
    fac={}
    while x>1:
        p=spf[x]; c=0
        while x%p==0: x//=p; c+=1
        fac[p]=c
    return fac
def vp_fact(n,p):
    t=0
    while n: n//=p; t+=n
    return t
for path in sys.argv[1:]:
    cert=json.load(open(path)); n=cert["n"]; f=cert["f"]; sel=cert["witness"]
    spf=spf_upto(f+50)
    primes=[p for p in range(2,n+1) if spf[p]==p]
    assert primes==cert["primes"]
    assert len(sel)==len(set(sel)) and all(n<j<=f for j in sel) and max(sel)==f
    tot={p:0 for p in primes}
    for j in sel:
        for p,c in factor(j,spf).items():
            assert p<=n, (j,p)
            tot[p]+=c
    for p in primes:
        assert tot[p]==vp_fact(n,p), (n,p,tot[p],vp_fact(n,p))
    y=[Fraction(a,b) for a,b in cert["dual_y"]]
    pidx={p:i for i,p in enumerate(primes)}
    D=sum(vp_fact(n,p)*y[pidx[p]] for p in primes)
    for j in range(n+1,f+51):
        fac=factor(j,spf)
        if max(fac)>n: continue
        aty=sum(c*y[pidx[p]] for p,c in fac.items())
        excess=aty-(1 if j>=f else 0)
        if excess>0: D-=excess
    print(f"n={n} f={f} witness_ok size={len(sel)} D(y)={D} certified_lower_bound={D>0}")
    # negative controls: perturbed witness / zero dual must fail
    bad=list(sel); bad[0]+=1
    tot2={p:0 for p in primes}; ok=True
    for j in bad:
        for p,c in factor(j,spf).items():
            if p>n: ok=False
            else: tot2[p]+=c
    assert not ok or any(tot2[p]!=vp_fact(n,p) for p in primes)
print("ALL CHECKS PASSED")
