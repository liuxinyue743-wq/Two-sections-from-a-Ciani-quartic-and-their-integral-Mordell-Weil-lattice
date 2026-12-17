"""Exact model comparisons with the Auer--Top and BDD primary formulas."""
from itertools import permutations
from sympy import Rational, Poly, cancel, discriminant, factor, gcd, symbols

t, s, m, v, x = symbols("t s m v x")
P = t**6-4*t**5+6*t**4-2*t**3+t**2-2*t+1
D = t*(t-1)
u = (t**3-3*t+1)/D
q, h = v**2-4*v+8, v**2-3*v+9
a = t**2-t+1

assert cancel(P-D**2*q.subs(v,u)) == 0
assert cancel(a**3-D**2*h.subs(v,u)) == 0
assert Poly(h-v-1,v) == Poly(q,v)
assert gcd(Poly(q,v),Poly(v+1,v)).degree() == 0
assert q.subs(v,-1)*q.subs(v,Rational(23,4)) != 0  # j=0,1728 at q=0
assert P.subs(t,1) == 1 and P.subs(t,-1) == 17
assert gcd(Poly(P,t),Poly(P.diff(t),t)).degree() == 0
for r0,r1,r2 in permutations((0,1,t)):
    diff = r1-r0
    phi = cancel((r2-r0)/diff)
    scale = cancel(D*diff/(phi+3))
    num, den = scale.as_numer_denom()
    assert gcd(Poly(P,t),Poly(num,t)).degree() == 0
    assert gcd(Poly(P,t),Poly(den,t)).degree() == 0
print("PASS: all six Auer--Top twist comparisons have odd valuation at every P-root")

F = x**3+3*t*x**2+3*s*x+s*t
G = x**3+3*t*x**2+3*t*x+t**2
H = x**3+(8*t**2-7*t+3)*x**2-3*(2*t-1)*x+t+1
I = x**3+t*(t-7)*x**2-6*t*(t-6)*x+2*t*(5*t-27)
J = x**3+3*t**2*x**2-3*m*t*x+m**2
L = F.subs(t,t**2+v)
for name,cubic in zip("FGHIJL",(F,G,H,I,J,L)):
    delta = factor(discriminant(cubic,x))
    _, A, B, C = Poly(cubic,x).all_coeffs()
    j = cancel(256*(A*A-3*B)**3/delta)
    assert not j.as_numer_denom()[1].has(t)
    assert Poly(j,t).degree() > 0
    domain = Poly(delta,t).get_domain().get_field()
    bad_support = Poly(delta,t,domain=domain).sqf_part()
    assert Poly(j*(j-1728),t,domain=domain).rem(bad_support).is_zero
    print(f"{name}: disc={delta}, j={factor(j)}")
print("PASS: every finite zero of BDD's six discriminants maps to j=0 or j=1728")


# The normalized invariants of our marked Ciani quartic, by source coefficients.
N1 = t**3-2*t**2+t+1
N2 = t**3+t-1
N3 = t**3-4*t**2+3*t-1
k1 = -N1**2/D
k2 = N2**2/(t**4*(t-1))
k3 = -N3**2/(t*(t-1)**4)
eta = -N1*N2*N3/D**3
expressions = (
    (k1+k2+k3, -v**4+7*v**3-26*v**2+48*v-36),
    (k1*k2+k1*k3+k2*k3, -5*v**4+32*v**3-112*v**2+192*v-144),
    (k1*k2*k3, (v**3-6*v**2+16*v-24)**2),
    (eta, -v**3+6*v**2-16*v+24),
)
for found, claimed in expressions:
    assert cancel(found-claimed.subs(v,u)) == 0
eta_smaller_base = expressions[-1][1]
assert cancel(eta_smaller_base.subs(v,3-v)-eta_smaller_base-(2*v-3)*(v**2-3*v+7)) == 0
assert cancel(u.subs(t,1-t)-(3-u)) == 0
assert cancel(u.subs(t,(t-1)/t)-u) == 0
print("PASS: reduced Ciani invariants and nontrivial j-preserving transposition on eta")

# Buhler--Schoen--Top equation (4.1), with base parameter v.
A, B, C = 2*v**2-4*v, (v**2-4)**2, 0
disc = discriminant(x**3+A*x**2+B*x+C,x)
j_bst = cancel(256*(A*A-3*B)**3/disc)
assert cancel(j_bst + 16*(v**2-12*v-12)**3/((v+2)**4*(v+1))) == 0
print(f"PASS: BST pole comparison, j_BST={factor(j_bst)}")

