"""Nima Sahraneshinsamani. Rational identity checks and deliberate negative controls."""
from fractions import Fraction as Q
from math import comb
from collections import defaultdict

def logs(acc, c, t):
    assert t > 0
    for v, sign in ((t.numerator,1),(t.denominator,-1)):
        j=2
        while j*j<=v:
            while v%j==0:
                acc[j]+=sign*c
                v//=j
            j+=1
        if v>1: acc[v]+=sign*c

def flow(n,r):
    k=Q(11)
    b,g=Q(0),Q(1)
    out=[]
    for i in range(n):
        x=Q(1) if i==0 else Q(1+r+i%2,5+r+i%3)
        y=Q(1) if i==n-1 and not r else Q(2+r,7+i%4)
        b=b/(1-x) if i else g/k
        u,d=k*x*b/g,k*y*g/b
        out.append((x,y,b,g,u,d))
        assert u*g*g-d*b*b==k*(b*(g-d*b/k)-(b-u*g/k)*g)
        g*=1-y
    assert (g==0)==(r==0)
    return out

for n in (2,3,7,12,23):
    pos,comp=defaultdict(Q),defaultdict(Q)
    for (x,y,b,g,u,d),(X,Y,B,G,U,D) in zip(flow(n,0),flow(n,1)):
        for t,T in ((x,X),(y,Y)):
            logs(pos,11*b*g*t,t/T)
            if t!=1: logs(comp,11*b*g*(1-t),(1-t)/(1-T))
        logs(pos,u*g*g,U/u)
        logs(pos,d*b*b,D/d)
    assert any(pos.values()) and all(pos[j]+comp[j]==0 for j in set(pos)|set(comp))
    # Transport difference with local arbitrary input. No use of an optimizer.
    for i in range(1,n+1):
        k=Q(17); u=Q(3+i,4); d=Q(1,8+i); g=Q(5+i,7); b0=Q(1,i+5)
        b=b0+u*g/k; g1=g-d*b/k; c=Q(i,31)
        dl=d*(c+(b/k)**2)-u*(g/k)**2
        assert dl+(b*g1-b0*g)/k==d*c and dl!=d*c
    # Telescoping tau estimate from affine minorants, with length jumps.
    ds=[Q(2**(i%9),3+i) for i in range(n)]
    t=Q(0); h=Q(7); a=Q(5); cost=Q(0)
    for d in ds:
        cost+=d/(max(h,a*t)*max(h,a*(t+d)))
        t+=d
    assert cost<=4/a*(1/h-1/(h+a*t))
    # Boosted tail estimate, x decreases sharply.
    for b in (Q(1,n),Q(1,3),Q(1)):
        x=[Q(1,2**(i*i)) for i in range(n+1)]
        tau=b/n
        R=[sum(x[i+1:],Q(0))/n for i in range(n+1)]
        for i in range(n):
            mult=max(Q(1),b*x[i+1]/(R[i]+tau))
            assert x[i+1]**2/mult<=x[i+1]*(R[i]/b+Q(1,n))
            assert mult-1<=n*b*(1-(R[i+1]+tau)/(R[i]+tau))
    print("m",n,"KL residual zero in prime-log basis, omission rejected, flux, tau and boost OK")
for r in (12,24,64,127):
    h=(r+3)//4
    coeff=[0]*(r-1)
    for j in range(h,r+1):
        for l in range(j-1):
            coeff[r-j+l]+=comb(r,j)*comb(j-2,l)*(-1)**l
    assert sum(map(abs,coeff))<=3**r
    for i in range(257):
        x=Q(i,256)
        p=sum(c*(1-x)**l for l,c in enumerate(coeff))
        f=sum(comb(r,j)*x**j*(1-x)**(r-j) for j in range(h,r+1))
        assert p*x*x==f and 0<=p<=256**2
        if x>=Q(1,2): assert (1-f)**4<=(2*Q(3,4)**4)**r
    print("r",r,"257 rational evaluations and coefficient sum OK")
