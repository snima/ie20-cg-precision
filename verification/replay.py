"""Nima Sahraneshinsamani. Exact scalar-operation replay on small diagonal instances.
The tiny final error in these smoke tests is not the asymptotic lower bound.
"""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Enable assertions")
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def times(a,b): return [x*y for x,y in zip(a,b)]
def axpy(x,c,y): return [v+c*w for v,w in zip(x,y)]
def rn(x,p):
    assert x>0
    e=x.numerator.bit_length()-x.denominator.bit_length()
    if x<Q(2)**e: e-=1
    step=Q(2)**(e-p+1)
    return step*round(x/step)
def trial(n,p):
    u=Q(1,2**p)
    tiny=u**8
    lam=[Q(3+i,7+i) for i in range(n-1)]+[Q(1),1-u**4]
    b=[Q(5+i,7+2*i) for i in range(n-1)]+[Q(1),tiny]
    def merge(y):return y[:-2]+[(y[-2]+y[-1])/(1+tiny)]
    A=[rn(x,p) for x in lam[:-2]]+[Q(1)]
    bstore=[rn(x,p) for x in merge(b)]
    assert all(rn(y,p)==y for y in A+bstore) and max(A)==1 and min(A)>=Q(1,8)
    M=[x/y for x,y in zip(lam,A)]
    delta=[x/y for x,y in zip(bstore,merge(b))]
    errors=[]
    def op(x,y):
        if x==0:assert y==0; return y
        err=abs(y/x-1)
        assert err<=u
        errors.append(err)
        return y
    def inner(v,w,l,r):
        T=Q(0)
        for i in range(n-1):
            t=l[i]*r[i]
            assert t>=0
            prod=op(v[i]*w[i],delta[i]*t)
            T=op(T+prod,T+t)
        return op(T+v[-1]*w[-1],dot(l,r))
    y=[Q(0)]*(n+1)
    r=b
    d=r
    x=[Q(0)]*n
    rr=bstore
    dd=rr
    rho=inner(rr,rr,r,r)
    for j in range(n):
        q=times(lam,d)
        qq=[op(v,w) for v,w in zip(times(A,dd),times(delta,merge(q)))]
        den=inner(dd,qq,d,q)
        alpha=rho/den
        y=axpy(y,alpha,d)
        r=axpy(r,-alpha,q)
        inc=[op(alpha*v,alpha*v*c) for v,c in zip(dd,M)]
        x=axpy(x,1,inc)
        rr=axpy(rr,-alpha,qq)
        assert rr==times(delta,merge(r)) and x==times(M,times(delta,merge(y)))
        true=axpy(bstore,-1,times(A,x))
        pred=rr[:]
        pred[-1]-=u**4*y[-1]/(1+tiny)
        assert true==pred and dot(true,true)>0
        if j+1<n:
            new=inner(rr,rr,r,r)
            d=axpy(r,new/rho,d)
            dd=axpy(rr,new/rho,dd)
            rho=new
            assert dd==times(delta,merge(d))
    assert 0<max(errors)<=u and rr!=true
    print('n',n,'p',p,'scalar checks',len(errors),'all legal, final gap nonzero, true residual identity OK')
for n in (2,3,4,5):
    for p in (8,13):trial(n,p)
