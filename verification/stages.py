"""Nima Sahraneshinsamani. Exact finite tests for the revised proof."""
from fractions import Fraction as Q
import sympy as S
if not __debug__: raise RuntimeError("Assertions required")
for m in (3,4,7,10):
    k=S.Integer(3)
    rho=(k-1)/(k+1)
    I=S.eye(m)
    W=S.zeros(m)
    for i in range(1,m): W[i,i-1]=1
    J=(I-rho*W)*(I-rho*W.T)/(1+rho)**2
    R=J.inv()
    us=[rho**(-2*i) for i in range(m)]
    ds=[(1+rho)**2/u for u in us]
    T=lambda i,j: sum(ds[i:j])
    for i in range(m):
        for j in range(m): assert R[i,j]==rho**(-i-j)*T(max(i,j),m)
    for j in range(1,m+1):
        sq=sum(us[i]*T(i,j)**2 for i in range(j))
        mass=sum(us[:j])
        for b in range(1,j+1):
            ch=(rho**(j-b)+rho**(b-j))/2
            assert sq*mass>=b**4*ch**2
            assert mass>=sum(us[:b])*ch**2
        y=S.Matrix([rho**(-i)*T(i,j) if i<j else 0 for i in range(m)])
        assert I[:,0]-J*y==(rho**j*I[:,j] if j<m else S.zeros(m,1))
        for b in range(1,j):
            yp=S.Matrix([rho**(-i)*min(T(i,j),T(b,j)) if i<j else 0 for i in range(m)])
            assert yp.dot(J*yp)==T(b,j)
            assert b*b*T(b,j)<=sum(us[i]*T(i,j)**2 for i in range(b))
    for t in (S.Rational(1,8),S.Rational(2,5)):
        D=(J+t*I).inv()
        assert D[-1,0]*(I+t*R).det()==R[-1,0]
        corner=(J+(t/2)*I).inv()[-1,0]
        for j in range(5):assert 0<(D*(t*D)**j)[-1,0]<=2**j*corner
        for sign in (-1,1):
            R0=S.diag(*[1+sign*S.Rational(i+1,3*m) for i in range(m)])
            V=S.diag(*[1+sign*S.Rational(i+2,4*m) for i in range(m)])
            A=R0*J*R0
            h=I[:,-1]+I[:,0]/7
            G=V.T*V
            U=S.Matrix(m,m,lambda i,j: S.Rational(i+1,m+j) if j>i else 0)
            e=I[:,-1]
            L=A*V-V*J-h*e.T
            C=J*U-U*J-V.T*h*e.T
            Z=G-I-U-U.T
            B=(A+t*I).inv()
            # Exact remainder in the shifted identity for arbitrary local defects.
            main=D+D*U+U.T*D+h.dot(B*h)*D*e*e.T*D
            rem=Z*D+D*C*D+D*L.T*B*h*e.T*D-V.T*B*L*D
            assert V.T*B*V==main+rem and not rem.is_zero_matrix
            assert V.T*B*V!=main+rem-2*D*C*D
    print(m,'mass/length, all truncations, corners, shifted Gram remainder and sign controls passed')
for n in (16,64,256):
    k=4
    h=k
    u=[Q(25,9)**i for i in range(n)]
    for i in range(2*h+1,n):
        assert sum(u[:i+1])>=4*sum(u[:i-h+1])
        assert u[i]>=3*u[i-2*h]
    # The long-chain estimate uses geometric growth beyond block one.
    bound=sum(1/x for x in u[1:2*h+1])*Q(3,2)
    assert sum(1/x for x in u[1:])<=bound
    print(n,'geometric block sum on a trial prefix passed')
