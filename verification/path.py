"""Nima Sahraneshinsamani. Exact cosine checks in Q[z]/Phi_(4m) for Remark 4.3."""
from sympy import Poly, cyclotomic_poly, symbols, QQ
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Enable assertions")
z = symbols("z")
for m in (4, 6, 8, 12):
    order = 4*m
    phi = Poly(cyclotomic_poly(order, z), z, domain=QQ)
    def C(k):
        return Poly((z**(k % order)+z**(-k % order))/2, z, domain=QQ).rem(phi)
    modes=[]
    endpoint=Poly(0,z,domain=QQ)
    for l in range(m):
        v=[C(l*(2*i+1)) for i in range(m)]
        # H = I - L_path/8, so the eigenvalue is (3+cos(pi*l/m))/4.
        lam=(3+C(2*l)).mul_ground(Q(1,4))
        for i in range(m):
            lhs=(6*v[i]+v[max(i-1,0)]+v[min(i+1,m-1)]).mul_ground(Q(1,8))
            assert (lhs-lam*v[i]).rem(phi).is_zero
            if i==0: assert not (lhs-(lam+1)*v[i]).rem(phi).is_zero
        norm=Q(m,1 if l==0 else 2)
        assert (sum(x*x for x in v)-norm).rem(phi).is_zero
        for w in modes:
            assert sum(x*y for x,y in zip(w,v)).rem(phi).is_zero
        endpoint+=(v[-1]*v[-1]).mul_ground(1/norm)
        term=Poly(1,z,domain=QQ) if l==0 else 1+C(2*l)
        assert (m*v[-1]**2-term.mul_ground(norm)).rem(phi).is_zero
        modes.append(v)
    assert (endpoint-1).rem(phi).is_zero
    print(m,"path eigenpairs, all Gram entries, endpoint terms, completeness and negative controls OK")
