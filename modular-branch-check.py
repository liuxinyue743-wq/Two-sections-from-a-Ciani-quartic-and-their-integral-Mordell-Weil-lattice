"""Verify exact model changes and compare the two j-degrees at the t-base."""
import sympy as s

t,z = s.symbols("t z")
D=t*(t-1)
P=t**6-4*t**5+6*t**4-2*t**3+t**2-2*t+1
Q=t**6-2*t**5+t**4-2*t**3+6*t**2-4*t+1
u=(t**3-3*t+1)/D
v=u+1
assert s.expand(Q.subs(t,1-t)-P)==0
assert s.expand(((z**3+z**2+1)**2+4*(z*z+z)).subs(z,t-1)-P)==0
assert s.cancel(((z**3+4*z**2+z-1)/(z*(z+1))).subs(z,t-1)-v)==0
assert s.cancel((t*t-t+1)**3/D**2-(v*v-5*v+13))==0
assert s.cancel(P/D**2-(v*v-6*v+13))==0

j_lc=256*(t*t-t+1)**3/D**2
A1=-6*t**5+26*t**4-22*t**3-4*t**2+6*t
A0=4*t**6-8*t**5+37*t**4-74*t**3+57*t**2-16*t+4
a,b,c,d,e=P,A1,A0+4*P,4*A1,4*A0
I=12*a*e-3*b*d+c*c
J=72*a*c*e+9*b*c*d-27*a*d*d-27*b*b*e-2*c**3
j_elkies=s.cancel(6912*I**3/(4*I**3-J**2))
def degrees(expression):
    return tuple(int(s.degree(f,t)) for f in s.cancel(expression).as_numer_denom())

assert degrees(j_lc)==(6,4)
assert degrees(j_elkies)==(36,32)
print("PASS: X1(13) polynomial and completed square, X0(13) parameter v=u+1")
print("PASS: j numerator/denominator degrees for Legendre--Ciani and Elkies:", degrees(j_lc), degrees(j_elkies))

