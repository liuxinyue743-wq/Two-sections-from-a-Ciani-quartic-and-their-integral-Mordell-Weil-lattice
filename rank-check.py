"""Independent exact rank checks over F_(3^r), F_(5^r), r=1..7.

Only Python standard library. No linked elliptic-curve routines or stored traces.
Power-basis field work and exact additive Fourier convolution are independent
of the manuscript's PARI fiberwise point counting.
"""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt

P = [1, -2, 1, -2, 6, -4, 1]  # increasing powers


def trim(poly):
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def monic_division(poly, divisor, p=None):
    assert divisor[-1] == 1
    work = trim(list(poly))
    quotient = [0] * max(0, len(work) - len(divisor) + 1)
    while len(work) >= len(divisor):
        k = len(work) - len(divisor)
        c = work[-1]
        quotient[k] = c
        for j, value in enumerate(divisor):
            value = work[k + j] - c * value
            work[k + j] = value if p is None else value % p
        trim(work)
    return quotient, work


def convolution_poly(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def discriminant(poly):
    n = len(poly) - 1
    deriv = [i * poly[i] for i in range(1, len(poly))]
    sylvester = []
    for rowpoly, rows in ((poly, n - 1), (deriv, n)):
        for offset in range(rows):
            row = [0] * (2 * n - 1)
            row[offset:offset + len(rowpoly)] = rowpoly[::-1]
            sylvester.append([Fraction(v) for v in row])
    determinant = Fraction(1)
    for i, row in enumerate(sylvester):
        pivot = next(j for j in range(i, len(sylvester)) if sylvester[j][i])
        if i != pivot:
            determinant = -determinant
            sylvester[i], sylvester[pivot] = sylvester[pivot], row
        pivot_row = sylvester[i]
        determinant *= pivot_row[i]
        for j in range(i + 1, len(sylvester)):
            row_j = sylvester[j]
            scale = row_j[i] / pivot_row[i]
            for k in range(i, len(sylvester)):
                row_j[k] -= scale * pivot_row[k]
    assert determinant.denominator == 1
    return (-1) ** (n * (n - 1) // 2) * int(determinant) // poly[-1]


def monic_irreducible(p, r):
    if r == 1:
        return [0, 1]
    possible_divisors = [
        list(coeffs) + [1]
        for degree in range(1, r // 2 + 1)
        for coeffs in product(range(p), repeat=degree)
    ]
    for coeffs in product(range(p), repeat=r):
        if not coeffs[0]:
            continue
        candidate = list(coeffs) + [1]
        if all(monic_division(candidate, d, p)[1] for d in possible_divisors):
            return candidate
    raise AssertionError("no irreducible polynomial")


class Field:
    def __init__(self, p, r):
        self.p = p
        self.r = r
        self.q = p ** r
        self.modulus = monic_irreducible(p, r)
        self.digits = [
            tuple((a // p ** j) % p for j in range(r)) for a in range(self.q)
        ]
        self.powers = [p ** j for j in range(r)]
        self.nonzero_modulus = [
            (j, c) for j, c in enumerate(self.modulus[:-1]) if c
        ]

    def multiply(self, a, b):
        p, r = self.p, self.r
        v = [0] * (2 * r - 1)
        for i, coeff in enumerate(self.digits[a]):
            if coeff:
                for j, right in enumerate(self.digits[b]):
                    v[i + j] += coeff * right
        for i in range(2 * r - 2, r - 1, -1):
            c = v[i] % p
            if c:
                for j, m in self.nonzero_modulus:
                    v[i - r + j] -= c * m
        return sum((v[i] % p) * self.powers[i] for i in range(r))

    def add_constant(self, a, c):
        low = a % self.p
        return a - low + (low + c) % self.p

    def minus(self, a, b):
        return sum(
            ((x - y) % self.p) * power
            for x, y, power in zip(self.digits[a], self.digits[b], self.powers)
        )

    def character(self):
        chi = [0] + [-1] * (self.q - 1)
        for a in range(1, self.q):
            a2 = self.multiply(a, a)
            assert a2
            chi[a2] = 1
        assert sum(chi) == 0
        return chi

    def twist_character(self, chi):
        ans = []
        for t in range(self.q):
            value = 1
            for c in reversed(P[:-1]):
                value = self.add_constant(self.multiply(value, t), c)
            ans.append(chi[value] * chi[t] * chi[self.add_constant(t, -1)])
        return ans


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


MODULUS = next(n for n in range(100_000_006, 100_001_000, 15) if is_prime(n))


def transform(values, p, r, omega):
    """Unnormalized DFT on the additive group (Z/p)^r, coordinate by coordinate."""
    weights = [[pow(omega, i * j, MODULUS) for j in range(p)] for i in range(p)]
    out = list(values)
    q = p ** r
    stride = 1
    for _ in range(r):
        for block in range(0, q, stride * p):
            for offset in range(block, block + stride):
                entries = out[offset:offset + stride * p:stride]
                for i, row in enumerate(weights):
                    out[offset + stride * i] = (
                        sum(x * y for x, y in zip(row, entries)) % MODULUS
                    )
        stride *= p
    return out


def trace_via_convolution(p, r):
    field = Field(p, r)
    q = field.q
    chi = field.character()
    tw = field.twist_character(chi)
    g = [chi[x] * chi[field.add_constant(x, -1)] for x in range(q)]
    omega = next(
        v
        for a in range(2, MODULUS)
        if (v := pow(a, (MODULUS - 1) // p, MODULUS)) != 1
    )
    assert pow(omega, p, MODULUS) == 1
    left = transform(tw, p, r, omega)
    right = transform(chi, p, r, omega)
    values = [(a * b) % MODULUS for a, b in zip(left, right)]
    inverted = transform(values, p, r, pow(omega, -1, MODULUS))
    answer = sum(a * b for a, b in zip(g, inverted)) * pow(q, -1, MODULUS)
    answer %= MODULUS
    if answer > MODULUS // 2:
        answer -= MODULUS
    hasse_bound = 2 * q * (isqrt(q) + 1)
    assert 2 * hasse_bound < MODULUS
    assert abs(answer) <= hasse_bound
    if q <= 25:
        direct = sum(
            tw[t] * g[x] * chi[field.minus(x, t)]
            for t in range(q) for x in range(q)
        )
        assert direct == answer
    return answer, field.modulus


def newton_half(rows, p):
    traces = [Fraction(a, p ** r) for r, a in enumerate(rows, 1)]
    low = [Fraction(1)]
    for n in range(1, 8):
        low.append(-sum(low[n - j] * traces[j - 1] for j in range(1, n + 1)) / n)
    return low


def full_reciprocal(low, sign):
    assert sign in (-1, 1)
    assert sign == 1 or low[7] == 0
    return low + [sign * x for x in low[6::-1]]


def cyclotomic_through(n):
    ans = {}
    for d in range(1, n + 1):
        current = [-1] + [0] * (d - 1) + [1]
        for e, smaller in ans.items():
            if d % e == 0:
                current, residue = monic_division(current, smaller)
                assert not residue
        ans[d] = current
    return ans


def value(poly, x):
    return sum(c * x ** i for i, c in enumerate(poly))


def main():
    print("disc(P) =", discriminant(P))
    assert discriminant(P) == -2 ** 12 * 13 ** 2 and P[0] == sum(P) == 1
    print("exact Fourier modulus =", MODULUS)
    assert (MODULUS - 1) % 15 == 0
    expected_traces = {
        3: [0, -6, 48, 258, 1920, 1902, -1344],
        5: [6, 50, -402, 3170, 4086, 12542, 133734],
    }
    q_factors = {
        3: [[3, 2, 3, 2, 3], [9, 12, 22, 22, 22, 12, 9]],
        5: [[25, 35, 24, 35, 25], [25, 10, -10, -2, -10, 10, 25]],
    }
    root_part = {
        3: [1, -2, 0, 2, -1],
        5: [1, -3, 4, -3, 1],
    }
    products = []
    cyclo = cyclotomic_through(72)
    for p in (3, 5):
        traces = []
        for r in range(1, 8):
            answer, model = trace_via_convolution(p, r)
            traces.append(answer)
            print(f"p={p}, r={r}, field polynomial (low to high)={model}, trace={answer}", flush=True)
        assert traces == expected_traces[p]
        half = newton_half(traces, p)
        if p == 3:
            positive_at_1 = value(full_reciprocal(half, 1), 1)
            assert positive_at_1 == Fraction(-124, 27)
            print("p=3 positive reciprocal candidate at X=1:", positive_at_1)
            actual = full_reciprocal(half, -1)
        else:
            assert half[7] != 0
            print("p=5 middle coefficient:", half[7])
            actual = full_reciprocal(half, 1)
        quot = [Fraction(1)]
        for factor in q_factors[p]:
            for n, phi_n in cyclo.items():
                if len(phi_n) <= len(factor):
                    assert len(phi_n) - 1 == sum(gcd(j, n) == 1 for j in range(1, n + 1))
                    assert monic_division(factor, phi_n)[1], (p, n, factor)
            quot = convolution_poly(quot, [Fraction(k, factor[0]) for k in factor])
        assert actual == convolution_poly(root_part[p], quot)
        prod = value(quot, 1) * value(quot, -1)
        products.append(prod)
        print(f"p={p}, D(X) coefficients (low to high)={actual}")
        print(f"p={p}, Q(1)Q(-1)={prod}")
    assert products == [Fraction(4160, 27), Fraction(576, 625) ** 2]
    assert products[0] / 195 == Fraction(8, 9) ** 2
    assert 195 % 11 not in {j * j % 11 for j in range(11)}
    print("PASS: independent traces, reciprocity, root-of-unity factors, and Q_11 square classes")


if __name__ == "__main__":
    main()

