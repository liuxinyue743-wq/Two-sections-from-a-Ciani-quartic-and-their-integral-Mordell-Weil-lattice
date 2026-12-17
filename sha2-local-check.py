"""Elementary upper bound for Sel_2 of E_* : y^2 = x(x-1878)(x+3756),
including exact specialization checks for U, V, j(E_*), minimal model,
and Kummer images computed directly from the rational points."""
from fractions import Fraction
from itertools import product

ROOTS = (0, 1878, -3756)
GENERATORS = (-1, 2, 3, 313)
IDENTITY = (0, 1)


def squarefree_int(value):
    if value == 0:
        raise ValueError("zero has no square class")
    result = -1 if value < 0 else 1
    remaining = abs(value)
    d = 2
    while d * d <= remaining:
        parity = 0
        while remaining % d == 0:
            remaining //= d
            parity ^= 1
        if parity:
            result *= d
        d += 1 if d == 2 else 2
    if remaining > 1:
        result *= remaining
    return result


def squarefree_frac(value):
    f = Fraction(value)
    assert f != 0
    return squarefree_int(f.numerator * f.denominator)


def squarefree_part(value):
    if value == 0:
        raise ValueError("zero has no square class")
    result = -1 if value < 0 else 1
    remaining = abs(value)
    for prime in GENERATORS[1:]:
        parity = 0
        while remaining % prime == 0:
            remaining //= prime
            parity ^= 1
        if parity:
            result *= prime
    if remaining != 1:
        raise ValueError("square class has unexpected prime support")
    return result


def verify_specialization_and_kummer_rows():
    t = Fraction(-2)
    P = t**6 - 4*t**5 + 6*t**4 - 2*t**3 + t**2 - 2*t + 1
    D = t * (t - 1)
    d = D * P
    assert P == 313 and D == 6 and d == 1878
    H = t * (t - 1)**2
    B = t**3 + t - 1
    C = t**3 - t + 1
    # Specialize S1, S2 from E_{t,F} and map to E_{t,d} via ((D/2)^2 x, (D/2)^3 y).
    scale = D / 2
    U = (scale**2 * P**2 / D**2, scale**3 * P**2 * (H**2 - 1) / D**3)
    V = (scale**2 * P * B**2 / (t**4 * (t - 1)**2),
         scale**3 * P**2 * B * C / (t**6 * (t - 1)**3))
    assert U == (Fraction(97969, 4), Fraction(31643987, 8))
    assert V == (Fraction(37873, 16), Fraction(-5388295, 64))
    for x, y in (U, V):
        assert y**2 == x * (x - 1878) * (x + 3756)

    # Verify j-invariant and short Weierstrass shift x = X - 626.
    a2, a4 = Fraction(1878), Fraction(-7053768)
    assert (0 - 1878) + (0 + 3756) == a2 and (-1878) * 3756 == a4
    b2, b4 = 4 * a2, 2 * a4
    c4 = b2**2 - 24 * b4
    c6 = -b2**3 + 36 * b2 * b4
    disc = (c4**3 - c6**2) / 1728
    assert c4**3 / disc == Fraction(21952, 9)
    # Check (X - 626)^3 + 1878*(X - 626)^2 - 7053768*(X - 626) == X^3 - 8229396*X + 4906287520.
    s = -626
    assert 3*s + a2 == 0
    assert 3*s**2 + 2*a2*s + a4 == -8229396
    assert s**3 + a2*s**2 + a4*s == 4906287520

    # Compute full split 2-Kummer triples directly from U, V, (0, 0), (1878, 0).
    kummer_triples = [
        tuple(squarefree_frac(pt[0] - r) for r in ROOTS)
        for pt in (U, V)
    ]
    kummer_triples.append((
        squarefree_int((0 - 1878) * (0 + 3756)),
        squarefree_int(0 - 1878),
        squarefree_int(0 + 3756),
    ))
    kummer_triples.append((
        squarefree_int(1878),
        squarefree_int(1878 * (1878 + 3756)),
        squarefree_int(1878 + 3756),
    ))
    assert kummer_triples == [
        (1, 313, 313),
        (313, 313, 1),
        (-2, -1878, 939),
        (1878, 3, 626),
    ]
    for c0, c1, c2 in kummer_triples:
        assert squarefree_int(c0 * c1 * c2) == 1
    return tuple((c0, c1) for c0, c1, _ in kummer_triples)


ROWS = verify_specialization_and_kummer_rows()


def local_class(value, prime):
    parity = 0
    while value % prime == 0:
        value //= prime
        parity ^= 1
    if prime == 2:
        return parity, value % 8
    return parity, 1 if value % 3 == 1 else -1


def combine(a, b, prime):
    unit = a[1] * b[1]
    return a[0] ^ b[0], (unit % 8 if prime == 2 else unit)


def local_upper_bound(prime, modulus):
    # Negative valuations give equal classes, hence all trivial if their
    # product is square. At most one root difference is unknown below.
    allowed = {(IDENTITY, IDENTITY)}
    for x in range(modulus):
        classes = [
            None if (x - root) % prime**3 == 0 else local_class(x - root, prime)
            for root in ROOTS
        ]
        missing = [j for j, value in enumerate(classes) if value is None]
        assert len(missing) <= 1
        total = IDENTITY
        for value in classes:
            if value is not None:
                total = combine(total, value, prime)
        if missing:
            classes[missing[0]] = total
        elif total != IDENTITY:
            continue
        allowed.add(tuple(classes[:2]))
    return allowed


global_classes = [squarefree_part(a * b * c * d)
                  for a, b, c, d in product(*((1, p) for p in GENERATORS))]
candidates = {(a, b) for a, b in product(global_classes, repeat=2) if a * b > 0}
assert len(candidates) == 128

for prime, modulus, expected in ((2, 32, 24), (3, 27, 16)):
    allowed = local_upper_bound(prime, modulus)
    candidates = {(a, b) for a, b in candidates
                  if (local_class(a, prime), local_class(b, prime)) in allowed}
    assert len(candidates) == expected
    print(f"R and local upper bounds through p={prime}: {len(candidates)}")

span = {(1, 1)}
for a, b in ROWS:
    span |= {(squarefree_part(a * x), squarefree_part(b * y)) for x, y in span}
assert len(span) == 16 and span == candidates
print(sorted(span))
print("EXACT_SHA2_LOCAL_BOUND_PASS")
