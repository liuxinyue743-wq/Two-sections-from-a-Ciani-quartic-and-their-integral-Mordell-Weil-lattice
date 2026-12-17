"""Rigorous central second derivative for the lambda = -2 Legendre example."""

from os import environ
import ast
import subprocess
from shutil import which

from flint import acb, arb, ctx

GP = environ.get("PARI_GP") or which("gp")
BOUND = 48_000
END_LOG = 11


def arithmetic_data():
    if not GP:
        raise RuntimeError("install gp or set PARI_GP to its executable")
    program = (
        'E=ellinit([0,1878,0,-7053768,0]); '
        'print([ellglobalred(E)[1], ellrootno(E)]); '
        f'print(ellan(E,{BOUND}));'
    )
    run = subprocess.run([str(GP), "-q", "-f", "-s", "128M"],
                         input=program, text=True, capture_output=True, check=True)
    lines = run.stdout.splitlines()
    if run.stderr or len(lines) != 2:
        raise RuntimeError("unexpected PARI output")
    conductor, sign = ast.literal_eval(lines[0])
    coeffs = ast.literal_eval(lines[1])
    assert conductor == 56_430_144 and sign == 1
    assert len(coeffs) == BOUND and coeffs[0] == 1
    return conductor, coeffs


def run():
    ctx.prec = 80
    n, coeffs = arithmetic_data()
    c = 2 * arb.pi() / arb(n).sqrt()
    c_lower = c.lower()

    # Uniform Taylor/complex-ball quadrature for the finite q-expansion is
    # cheaper when each coefficient's kernel is accumulated by Horner.
    def integrand(u, analytic):
        t = u.exp()
        q = (-c * t).exp()
        value = acb(0)
        for coefficient in reversed(coeffs):
            value = (value + coefficient) * q
        return 2 * value * u**2 * t

    finite = acb.integral(integrand, 0, END_LOG, abs_tol=arb("0.0000000001"), rel_tol=arb("0.000000000001"))
    assert finite.is_finite()

    # For n>BOUND use |a_n|<=2n and log t <= t-1, and integrate to infinity.
    b = BOUND + 1
    q = (-c_lower).exp()
    coeff_tail = 8 * q**b / (c_lower**3 * b**2 * (1 - q))
    # For t>END, bound |theta(t)| <= 2q_t/(1-q_t)^2 and log^2(t)<=t^2.
    end = arb(END_LOG).exp()
    q_end = (-c_lower * end).exp()
    t_tail = (4 * q_end / (1 - q_end)**2
              * (end**2 / c_lower + 2 * end / c_lower**2 + 2/c_lower**3))
    worst = coeff_tail + t_tail
    print("c", c)
    print("finite integral", finite)
    print("coefficient tail", coeff_tail)
    print("t tail", t_tail)
    radius = (coeff_tail + t_tail).upper()
    enclosure = finite.real + arb(0, radius)
    print("completed second derivative", enclosure)
    print("ordinary second derivative", c * enclosure)
    if not finite.real > worst:
        raise ArithmeticError("initial independent analytic certificate inconclusive")
    print("ARITHMETIC_ANALYTIC_RANK_TWO_CERTIFICATE")


if __name__ == "__main__":
    run()
