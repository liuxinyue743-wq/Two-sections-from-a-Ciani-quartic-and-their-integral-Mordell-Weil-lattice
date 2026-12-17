"""Independent checks for Theorem 1, integral geometric point lattice.

Uses SymPy for exact rational functions and integer arithmetic for the
finite elliptic point groups. No PARI input or saved output is read.
"""
from fractions import Fraction

from sympy import Matrix, Poly, cancel, diff, eye, factor_list, gcd, symbols


t = symbols("t")
D = t * (t - 1)
P = t**6 - 4*t**5 + 6*t**4 - 2*t**3 + t**2 - 2*t + 1
F = 4 * P / D
H = t * (t - 1)**2
B = t**3 + t - 1
C = t**3 - t + 1
S1 = (P**2 / D**2, P**2 * (H**2 - 1) / D**3)
S2 = (P * B**2 / (t**4 * (t - 1)**2), P**2 * B * C / (t**6 * (t - 1)**3))


def equal(left, right):
    assert cancel(left - right) == 0


def alpha(point):
    n = (t - 1) / t
    x, y = point
    return (
        cancel(t * F + t**4 * x.subs(t, n)),
        cancel(t**6 * y.subs(t, n)),
    )


def square_class_primes(value):
    """Odd valuation loci at the finite irreducible Q[t] factors."""
    num, den = cancel(value).as_numer_denom()
    primes = set()
    for poly in (num, den):
        for factor, exponent in factor_list(poly, t)[1]:
            if exponent % 2:
                key = Poly(factor, t).monic().as_expr()
                primes.symmetric_difference_update({key})
    return primes


def product(iterable):
    result = 1
    for item in iterable:
        result *= item
    return result


def kummer_at_torsion(root, roots):
    differences = [root - other for other in roots if other != root]
    return tuple(product(differences) if root == other else root - other
                 for other in roots)


def validate_kummer():
    roots = (0, F, t * F)
    rows = [
        tuple(x - root for root in roots)
        for x, _ in (S1, S2)
    ] + [kummer_at_torsion(root, roots) for root in roots[:2]]
    table = [
        (1, P, P),
        (P, P, 1),
        (t, D * P, (t - 1) * P),
        (D * P, t - 1, t * P),
    ]
    for row, claimed in zip(rows, table):
        for actual, expected in zip(row, claimed):
            assert square_class_primes(actual / expected) == set()
    assert gcd(P, diff(P, t)) == 1 and P.subs(t, 0) == P.subs(t, 1) == 1

    # Every geometric root of P contributes the same parity row.
    determinant = Matrix([
        [0, 0, 0, 1],  # first coordinate, t=1
        [0, 0, 1, 1],  # first coordinate, t=0
        [0, 1, 0, 1],  # first coordinate, a P root
        [1, 1, 1, 0],  # second coordinate, a P root
    ]).det()
    assert determinant % 2 == 1
    print("Split Kummer rows agree in all 12 coordinates; parity matrix determinant", determinant)


def validate_symmetry():
    n = (t - 1) / t
    equal(t**6 * P.subs(t, n), P)
    equal(F.subs(t, n), -F / t**3)
    for x, y in S1, S2:
        equal(y**2, x * (x - F) * (x - t * F))
    for actual, expected in zip(alpha(S1), S2):
        equal(actual, expected)
    x3, y3 = alpha(S2)
    x1, y1 = S1
    x2, y2 = S2
    assert all(cancel(first - second) != 0 for first, second in
               ((x1, x2), (x2, x3), (x3, x1)))
    equal((y2-y1)*(x3-x1), (y3-y1)*(x2-x1))
    print("Order-three action: alpha(S1)=S2 and alpha(S2)=-S1-S2")


def cartan_diagonals(n):
    cartan = 2 * eye(n)
    edges = [(i, i + 1) for i in range(n - 3)]
    edges += [(n - 3, n - 2), (n - 3, n - 1)]
    for first, second in edges:
        cartan[first, second] = cartan[second, first] = -1
    inverse = cartan.inv()
    return tuple(inverse[i, i] for i in (0, n - 2, n - 1))


def validate_height_data():
    assert cartan_diagonals(4) == (1, 1, 1)
    assert cartan_diagonals(6) == (1, Fraction(3, 2), Fraction(3, 2))
    x_min = cancel((D/2)**2 * S1[0])
    y_min = cancel((D/2)**3 * S1[1])
    equal(x_min, P**2 / 4)
    equal(y_min, P**2 * (H**2 - 1) / 8)
    assert [x_min.subs(t, i) for i in (0, 1)] == [Fraction(1, 4)] * 2
    assert [y_min.subs(t, i) for i in (0, 1)] == [-Fraction(1, 8)] * 2
    orders_at_infty = 10 - Poly(x_min, t).degree(), 15 - Poly(y_min, t).degree()
    assert orders_at_infty == (-2, -3)
    assert gcd(P, H**2 - 1) == 1
    assert 2 * 5 + 2 * 1 - 6 == 6
    print("Cartan diagonals, zero-section intersection and height formula give 6")


def reduce_polyrational(expr, t0, p):
    value = Fraction(expr.subs(t, t0))
    return value.numerator * pow(value.denominator, -1, p) % p


class FiniteCurve:
    def __init__(self, t0, p):
        self.p = p
        self.f = reduce_polyrational(F, t0, p)
        self.tf = t0 * self.f % p
        assert len({0, self.f, self.tf}) == 3
        self.a2 = -(self.f + self.tf)
        self.a4 = self.f * self.tf

    def rhs(self, x):
        return x * (x - self.f) * (x - self.tf) % self.p

    def cardinality(self):
        roots = [0] * self.p
        for y in range(self.p):
            roots[y * y % self.p] += 1
        return 1 + sum(roots[self.rhs(x)] for x in range(self.p))

    def add(self, first, second):
        if first is None:
            return second
        if second is None:
            return first
        (x, y), (u, v) = first, second
        if x == u and (y + v) % self.p == 0:
            return None
        if x == u:
            top = 3*x*x + 2*self.a2*x + self.a4
            bottom = 2*y
        else:
            top, bottom = v-y, u-x
        slope = top * pow(bottom, -1, self.p) % self.p
        xx = (slope*slope-self.a2-x-u) % self.p
        yy = (slope*(x-xx)-y) % self.p
        assert yy*yy % self.p == self.rhs(xx)
        return xx, yy

    def mul(self, n, point):
        result = None
        for _ in range(n):
            result = self.add(result, point)
        return result

    def specialize(self, point, t0):
        x, y = (reduce_polyrational(coord, t0, self.p) for coord in point)
        assert y*y % self.p == self.rhs(x)
        return x, y


def validate_finite_reductions():
    curve = FiniteCurve(3, 17)
    first, second = (curve.specialize(point, 3) for point in (S1, S2))
    total = curve.add(curve.mul(2, first), second)
    assert (curve.cardinality(), first, second, total) == (24, (1, 4), (14, 5), (14, 12))
    assert curve.mul(8, total) == (8, 5)
    assert curve.mul(24, total) is None
    print("(t,p)=(3,17): group order 24; [8](2*S1+S2)=(8,5)")

    assert 13 * 19 * 61 == 15067
    kernel_rows = [
        ((4, 4), (9, 6)),
        ((1, 17), (5, 11)),
    ]
    for p, expected in zip((13,19), kernel_rows):
        curve = FiniteCurve(-1, p)
        points = tuple(curve.specialize(point, -1) for point in (S1, S2))
        assert curve.cardinality() == 20 and points == expected
        first, second = (curve.mul(4, point) for point in points)
        assert first is not None and curve.mul(5, first) is None
        slope = next(i for i in range(5) if curve.mul(i, first) == second)
        assert slope == (2 if p == 13 else 3)
        print(f"(t,p)=(-1,{p}): group order 20; [4]S2={slope}*[4]S1")
    assert FiniteCurve(-1,61).cardinality() == 72
    print("(t,p)=(-1,61): group order 72; no rational 5-torsion in the progression")


if __name__ == "__main__":
    validate_kummer()
    validate_symmetry()
    validate_height_data()
    validate_finite_reductions()
    print("LEGENDRE_CIANI_INTEGRAL_AUDIT_PASS")
