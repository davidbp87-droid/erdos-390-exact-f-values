import time, math, json, sys
import numpy as np
from fractions import Fraction
from scipy.optimize import milp, linprog, LinearConstraint, Bounds
from scipy import sparse
def spf_upto(n):
    spf=list(range(n+1))
    for i in range(2,int(n**.5)+1):
        if spf[i]==i:
            for j in range(i*i,n+1,i):
                if spf[j]==j: spf[j]=i
    return spf
def build(n,M,spf):
    pr=[p for p in range(2,n+1) if spf[p]==p]
    pidx={p:i for i,p in enumerate(pr)}
    xs=[]; rows=[];cols=[];data=[]
    for j in range(n+1,M+1):
        x=j; fac={}
        while x>1:
            p=spf[x]; c=0
            while x%p==0: x//=p;c+=1
            fac[p]=c
        if max(fac)>n: continue
        col=len(xs); xs.append(j)
        for p,c in fac.items():
            rows.append(pidx[p]);cols.append(col);data.append(c)
    rhs=[]
    for p in pr:
        t=0;m=n
        while m: m//=p;t+=m
        rhs.append(t)
    A=sparse.csr_matrix((data,(rows,cols)),shape=(len(pr),len(xs)))
    return pr,xs,A,np.array(rhs,float),rhs
def feasible(n,M,spf):
    pr,xs,A,rhs,_=build(n,M,spf); t0=time.time()
    r=milp(c=np.zeros(len(xs)),integrality=np.ones(len(xs)),bounds=Bounds(0,1),
           constraints=LinearConstraint(A,rhs,rhs),options={'time_limit':600})
    print(f" feas n={n} M={M} status={r.status} t={time.time()-t0:.1f}",flush=True)
    return r,xs
def solve_n(n):
    spf=spf_upto(2*n+1000)
    lo=int(2*n+0.05*n/math.log(n)); hi=int(2*n+0.30*n/math.log(n))+10
    while hi-lo>1:
        mid=(lo+hi)//2; r,_=feasible(n,mid,spf)
        if r.status==0: hi=mid
        elif r.status==2: lo=mid
        else: raise RuntimeError(f"unknown status {r.status}")
    r,xs=feasible(n,hi,spf)
    sel=[xs[j] for j in range(len(xs)) if r.x[j]>0.5]
    assert max(sel)==hi
    # LP dual certificate
    pr,xs2,A2,rhs2,rhsi=build(n,hi+50,spf)
    c=np.array([1.0 if x>=hi else 0.0 for x in xs2])
    res=linprog(c,A_eq=A2,b_eq=rhs2,bounds=(0,1),method='highs')
    y=[Fraction(v).limit_denominator(1000000) for v in res.eqlin.marginals]
    # exact D(y)
    D=sum(Fraction(rhsi[i])*y[i] for i in range(len(pr)))
    pidx={p:i for i,p in enumerate(pr)}
    for x in xs2:
        xx=x; aty=Fraction(0)
        while xx>1:
            p=spf[xx]; cc=0
            while xx%p==0: xx//=p;cc+=1
            aty+=cc*y[pidx[p]]
        excess=aty-(1 if x>=hi else 0)
        if excess>0: D-=excess
    print(f"f({n})={hi} witness={len(sel)} LPobj={res.fun} D_exact={D} ~{float(D):.6f}",flush=True)
    out={"n":n,"f":hi,"witness":sel,"primes":pr,
         "dual_y":[[y[i].numerator,y[i].denominator] for i in range(len(pr))],
         "D":[D.numerator,D.denominator],"lp_obj_float":float(res.fun)}
    json.dump(out,open(f"cert390-{n}.json","w"))
    return out
for n in [int(x) for x in sys.argv[1:]]:
    solve_n(n)
