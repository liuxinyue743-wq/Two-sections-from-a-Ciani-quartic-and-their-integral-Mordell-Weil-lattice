# Supplementary Verification Scripts

Accompanying code for:
**Two sections from a Ciani quartic and their integral Mordell--Weil lattice**
by Xinyue Liu and Hao Qin.

## Requirements and Tested Environment

- **Hardware (reference timings):** Single core on an Intel Core Ultra 9 275HX workstation (Windows); reported wall-clock runtimes include process startup overhead.
- **PARI/GP:** Tested with GP/PARI 2.19.1 (`development 31295-892d580469`, 64-bit GMP-6.1.2 kernel; run with `gp -q -f -s 128M <script.gp>`).
- **Python 3:** Tested with Python 3.10.9:
  - Standard library only for `rank-check.py`, `sha2-local-check.py`, and `dgl-all-bases.py`.
  - `sympy` (tested with 1.13.1) for `saturation-check.py`, `novelty-models.py`, and `modular-branch-check.py`.
  - `python-flint` (tested with 0.9.0 / FLINT--Arb) plus `gp` on `PATH` (or `PARI_GP=/path/to/gp`) for `legendre-analytic-v2.py`.

## Script Map

| Script | Article section / result | Description |
|---|---|---|
| `legendre-sec-symbolic.gp` | Section 2, Prop. 2.2 | Gluing parameter, $t = -1$ Ciani matrix smoothness, section membership identities, coincidence divisors, and $5 \times 5$ Riemann--Roch determinants over $\mathbf{Q}(t)(i,\sqrt{t},\sqrt{t-1})$ |
| `sign-norm-check.gp` | Section 2, Prop. 2.2 | Independent signed pushforward verification via elliptic norm remainders and mod $13, 19, 61$ specialization independence |
| `rank-check.py` | Section 3, Prop. 3.2 | Standard-library radix-$p$ additive Fourier convolution traces over $\mathbf{F}_{3^r}, \mathbf{F}_{5^r}$ ($1 \le r \le 7$), characteristic polynomials, and $\mathbf{Q}_{11}$ square classes |
| `saturation-check.py` | Section 3, Prop. 3.3 | Split $2$-Kummer table, order-$3$ automorphism $\alpha$, Shioda height computation, and mod $17$ non-$3$-divisibility |
| `sha2-local-check.py` | Section 4.1 | Specialization of $U, V$ on $E_*$, $j(E_*)$, short minimal model check, Kummer rows computed from rational points, and elementary local $2$-descent bounds ($128 \to 24 \to 16$) |
| `legendre-cyclotomic-313.gp` | Sections 4.1--4.2 | PARI invariants of $E_*$, `ell2cover` cross-check, $p = 5$ full Galois image ($a_5, a_7, a_{41}, \#E_*(\mathbf{F}_{41})$), and $5$-adic twisted modular-symbol moments for $n = 2, 3, 4$ (grouped by $a \bmod 5^n$) |
| `legendre-cyclotomic-independent.gp` | Section 4.2 | $5$-adic twisted modular-symbol moments for $n = 2, 3, 4$ (grouped by $j, b$; shares PARI `msfromell`) |
| `legendre-sha7.gp` | Section 4.2 | $p = 7$ full Galois image ($a_5, a_7, a_{29}, \#E_*(\mathbf{F}_{29})$) and $7$-adic twisted modular-symbol class sums and moments modulo $7$ in both summation orders |
| `legendre-analytic-v2.py` | Section 4.3 | Certified Arb ball-arithmetic enclosure for $L''(E_*, 1)$ with explicit truncation bounds |
| `novelty-models.py` | Section 5 | Ciani invariants $k_{ij}$, Auer--Top/BST comparisons, and Washington/BDD discriminant checks |
| `modular-branch-check.py` | Section 5 | Level-$13$ modular curve $X_1(13)/X_0(13)$ and Elkies quartic $j$-invariant degree comparisons |
| `dgl-all-bases.py` | Section 5 | Finite-field coset filtering showing any independent DGL coordinate pair on $E$ has index divisible by $16$ |

## Notes

- For each ordinary prime $p \in \{5, 7\}$, the two summation orders share PARI/GP's `msfromell` evaluation at level $576$.
- In `legendre-cyclotomic-313.gp`, `local_run(5)` can also be invoked to verify $(c_{5,0}, c_{5,1}, c_{5,2}, c_{5,3}) \equiv (0, 0, 276, 1) \pmod{625}$.
