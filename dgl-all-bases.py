"""Compare both DGL formulas against the saturated Legendre--Ciani lattice."""
from itertools import permutations, product

MARKINGS = tuple(permutations(range(3)))
DGL_BRANCHES = {1: tuple(k for k in MARKINGS if k != (0, 1, 2)),
                2: tuple(k for k in MARKINGS if k != (0, 2, 1))}
FREE_ROWS = tuple(product(range(2), repeat=2))
CLASSES = tuple((i, j, k) for i, j in FREE_ROWS for k in range(4))


def reduce_model(p, t):
    d = t*(t-1) % p
    h = t*(t-1)**2 % p
    b = (t**3+t-1) % p
    c = (t**3-t+1) % p
    P = (t**6-4*t**5+6*t**4-2*t**3+t**2-2*t+1) % p
    if not d or not P:
        return None
    f = 4*P*pow(d, -1, p) % p
    s1 = (P**2*pow(d**2, -1, p) % p,
          P**2*(h**2-1)*pow(d**3, -1, p) % p)
    s2 = (P*b**2*pow(t**4*(t-1)**2, -1, p) % p,
          P**2*b*c*pow(t**6*(t-1)**3, -1, p) % p)
    return f, s1, s2


def group(p, t, f):
    a2 = -(1+t)*f
    a4 = t*f*f
    roots = (0, f, t*f % p)
    assert len(set(roots)) == 3

    def on_curve(point):
        return point is None or (
            point[1]**2 - point[0]*(point[0]-f)*(point[0]-t*f)) % p == 0

    def add(P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x, y = P
        z, w = Q
        if x == z:
            if (y+w) % p == 0:
                return None
            assert y == w
            m = (3*x*x + 2*a2*x + a4)*pow(2*y, -1, p) % p
        else:
            m = (w-y)*pow(z-x, -1, p) % p
        u = (m*m - a2 - x - z) % p
        return u, (m*(x-u)-y) % p

    def cycle(P):
        result = [None]
        Q = P
        while Q is not None:
            if Q in result:
                raise ArithmeticError("cycle did not return to the origin")
            result.append(Q)
            Q = add(Q, P)
        return result

    return (None,) + tuple((x, 0) for x in roots), on_curve, add, cycle


def coset_abscissas(p, t, f, s1, s2, modulus):
    tors, on_curve, add, cycle = group(p, t, f)
    assert all(on_curve(P) for P in (*tors, s1, s2))
    def multiples(point):
        result = [None]
        for _ in range(modulus):
            result.append(add(result[-1], point))
        return result

    multiples1, multiples2 = multiples(s1), multiples(s2)
    H = {add(P,Q) for P in cycle(multiples1[modulus])
         for Q in cycle(multiples2[modulus])}
    assert all(on_curve(P) for P in H)
    values = {}
    for i,j,k in product(range(modulus), range(modulus), range(4)):
        origin = add(add(multiples1[i], multiples2[j]), tors[k])
        points = {add(origin, P) for P in H}
        values[i,j,k] = {None if P is None else P[0]*pow(f,-1,p) % p
                         for P in points}
    curve_size = 1 + sum(1 for x,y in product(range(p), repeat=2)
                         if on_curve((x,y)))
    return values, len(H), curve_size


def abscissa_map(p, t, marking, branch, theorem):
    original = (0, 1, t)
    origin, first, second = (original[i] for i in marking)
    scale = (first-origin) % p
    lam = (second-origin)*pow(scale,-1,p) % p
    normalized = (0,1,lam)
    r,s,w = (normalized[i] for i in branch)
    A = (r-w)*pow(r-s,-1,p) % p if theorem == 1 else 1
    assert (A*(s-w)*scale) % p != 0

    def transform(x):
        if x is None:
            return (origin+scale*A) % p
        v = (x-origin)*pow(scale,-1,p) % p
        if v == w:
            return None
        return (origin+scale*A*(v-s)*pow(v-w,-1,p)) % p

    return transform


def run_sieve(candidates, samples, verbose=False, modulus=2):
    history = [len(candidates)]
    for p,t in samples:
        data = reduce_model(p,t)
        if data is None:
            continue
        coords, subgroup_size, curve_size = coset_abscissas(p,t,*data,modulus)
        allowed = []
        for theorem, marking, branch, P, Q in candidates:
            h = abscissa_map(p,t,marking,branch,theorem)
            if any(h(x) in coords[Q] for x in coords[P]):
                allowed.append((theorem,marking,branch,P,Q))
        changed = len(allowed) != len(candidates)
        candidates = allowed
        history.append(len(candidates))
        if verbose and changed:
            print(f"p={p}, t={t}, #E={curve_size}, #H={subgroup_size}: {len(candidates)}")
    return candidates, history


ALL = [(theorem,m,k,P,Q) for theorem,branches in DGL_BRANCHES.items()
       for m in MARKINGS for k in branches for P in CLASSES for Q in CLASSES]
SLICES = ((5,2),(5,3),(5,4),(7,2),(7,4))
primitive_first = [c for c in ALL if c[3][:2] != (0,0)]
assert len(primitive_first) == 11520
survivors, history = run_sieve(primitive_first, SLICES, verbose=True)
assert history == [11520,3648,1104,252,24,0], history
assert not survivors
print("PASS: DGL has no compatible pair with first point of nonzero free class modulo 2")

# Without the first-point parity hypothesis, test how far the same certificate goes.
survivors, history_all = run_sieve(ALL, SLICES)
print("All classes in the same five slices:", history_all)
print("Free rows among remaining class pairs:", sorted({(c[3][:2],c[4][:2])
                                                       for c in survivors}))

assert history_all == [15360,5376,1872,576,348,324]
assert all(c[3][:2] == c[4][:2] == (0,0) for c in survivors)
print("PASS: both points lie in twice the free lattice")

# Now every point has even coefficients; test all such classes modulo 4.
classes_mod4 = tuple(product((0,2), (0,2), range(4)))
mod4 = [(theorem,m,k,P,Q) for theorem,branches in DGL_BRANCHES.items()
        for m in MARKINGS for k in branches for P in classes_mod4 for Q in classes_mod4]
remaining_mod4, lifts = run_sieve(mod4, SLICES[:4], verbose=True, modulus=4)
assert lifts == [15360,3072,612,252,180], lifts
assert all(c[3][:2] == c[4][:2] == (0,0) for c in remaining_mod4)
print("PASS: any such DGL pair lies in four times the free lattice")

