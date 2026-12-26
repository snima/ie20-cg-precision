"""Nima Sahraneshinsamani. Standalone verifier. Only stdlib, integers and rational arithmetic."""
from fractions import Fraction as Q
import json
from pathlib import Path
from math import isqrt,prod
def above(y):
    d=10**14
    r=Q(1+isqrt(y.numerator*d*d//y.denominator),d)
    assert r>0 and r*r>y
    return r
def check(c):
    n,K=c['n'],c['K']
    a,d,v,w,mu,l,h=[list(map(Q,c[k])) for k in ('s','d','v','w','lam','feasible_s','feasible_d')]
    t=Q(c['t0'])
    assert len(mu)==n+1 and all(len(z)==n for z in (a,d,v,w,l,h))
    assert min(mu)>=0 and min(a+d+v+w+l+h)>0 and a[0]==l[0]==1
    # Primal. Recursively verify all leading minors of J-I/K and I-J.
    for sign,shift in [(1,-Q(1,K)),(-1,Q(1))]:
        z0,z1=0,1
        for i in range(n):
            diag=l[i]**2*(1/h[i]+(1/h[i-1] if i>0 else 0))
            sub=l[i]*l[i-1]/h[i-1] if i else 0
            z0,z1=z1,(sign*diag+shift)*z1-sub**2*z0
            assert z1>0
    def coords(y,z,j):
        return [sum(z[r]/y[i] for r in range(i,j)) for i in range(j)]
    lower=min([Q(1)]+[l[j]/(1+above(sum(q*q for q in coords(l,h,j)))) for j in range(1,n)])
    # Dual. Explicit monomial expansions instead of matrix derivatives.
    assert t>=1 and min(a)*t>=1 and min(d)*t*t>=1 and max(a)**2<=K and max(d)<=K
    radius=0
    while 2**radius<K*t*t:radius+=1
    dlog=[Q(0)]*(2*n)
    margin=Q(0)
    def accumulate(terms,denom,weight):
        nonlocal margin
        total=sum(v for v,idx in terms)
        margin+=weight*(1-denom/total)
        for value,indices in terms:
            for index in indices:
                dlog[abs(index)-1]+=(1 if index>0 else -1)*weight*value/total
    terms=[]
    for i in range(n):
        for j in range(i,min(i+2,n)):
            for k in range(i,min(i+2,n)):
                terms.append((v[j]*v[k]*a[j]*a[k]/d[i],(j+1,k+1,-n-i-1)))
    accumulate(terms,sum(q*q for q in v),mu[0])
    terms=[(w[j]*w[k]*d[i]/(a[j]*a[k]),(-j-1,-k-1,n+i+1)) for i in range(n) for j in range(i+1) for k in range(i+1)]
    accumulate(terms,K*sum(q*q for q in w),mu[1])
    for j in range(1,n):
        x=coords(a,d,j)
        norm=above(sum(r*r for r in x))
        terms=[(norm/a[j],(-j-1,))]+[(x[i]*d[k]/(a[i]*a[j]),(n+k+1,-i-1,-j-1)) for i in range(j) for k in range(i,j)]
        accumulate(terms,t*norm,mu[j+1])
    assert margin>radius*sum(map(abs,dlog[1:]))
    upper=1/t
    assert 0<lower<=upper
    if n==2:
        assert lower**2<(K-1)**2/Q(8*K*(K+1))<upper**2
    return ((lower*10**7).__floor__(),(upper*10**7).__ceil__())


if not __debug__: raise RuntimeError("Enable assertions")
base=Path(__file__).resolve().parent
S=10**14
cases=json.loads((base/'certificates.json').read_text())
assert [(c['n']-1,c['K']) for c in cases]==[(n,K) for n in (8,12,16) for K in (n*n//4,n**3)]
for c in cases:
    m,K=c['n'],c['K']
    check(c)
    for bad in (dict(c,lam=['0']*(m+1)),dict(c,feasible_d=[2*K]+c['feasible_d'][1:])):
        try:check(bad)
        except AssertionError: pass
        else: raise ValueError("invalid certificate accepted")
    s,d=[list(map(Q,c[name])) for name in ('feasible_s','feasible_d')]
    lo=min([Q(1)]+[s[j]/(1+above(sum((sum(d[i:j])/s[i])**2 for i in range(j)))) for j in range(1,m)])
    hi=1/Q(c['t0'])
    l,h=int(lo*S),-int((-hi*S).__floor__())
    assert 0<l<=h and (h-l)*10**6<l
    print("n",m-1,"K",K,"E_(n+1)",l,h,"units 1e-14, invalid primal and dual rejected")
