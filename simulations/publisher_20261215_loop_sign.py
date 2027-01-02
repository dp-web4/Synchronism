"""
Publisher 2026-12-15: which way does each of the archive's two C-loops feed back?

Loop 1 (density, Session #66, Option B of S652):  C = tanh(K*C + h),  K = gamma*ln(1 + rho/rho_c)
Loop 2 (acceleration, the law S660/S661 test on SPARC):
        g_bar = g_obs*tanh(gamma*ln(1 + g_obs/a0)),  i.e. with y = g_bar/a0 and g_obs = g_bar/C
        C = tanh(gamma*ln(1 + y/C))

Both have C inside its own argument. The question is the sign of d(RHS)/dC at fixed input.
  Loop 1: d/dC tanh(K*C+h) = K*sech^2 > 0.  Positive feedback; h = 0 bifurcates at K = 1.
  Loop 2: the argument falls as C rises, so RHS is strictly decreasing in C while the LHS rises:
          exactly one root for every y > 0, gamma > 0. No threshold, no bifurcation, at any gamma.
The script checks both statements numerically by counting sign changes; the argument above is the proof.

Positive controls: the same root counter must find 2 non-negative roots (0 and C*) for loop 1 at K > 1, h = 0,
and 1 (C = 0) at K < 1; the gamma = 1/2 case of loop 2 must match its closed form.
"""
import numpy as np


def loop1(C, K, h):
    return np.tanh(K * C + h)


def loop2(C, y, g):
    return np.tanh(g * np.log1p(y / C))


def count_roots(f, lo, hi, n=200001):
    """Sign changes of f(C) - C on a log-spaced grid in (lo, hi]."""
    C = np.geomspace(lo, hi, n)
    s = np.sign(f(C) - C)
    s = s[s != 0]
    return int(np.sum(s[1:] != s[:-1]))


def solve2(y, g):
    lo, hi = 1e-12, 1.0
    for _ in range(200):
        m = np.sqrt(lo * hi)
        if loop2(m, y, g) > m:
            lo = m
        else:
            hi = m
    return np.sqrt(lo * hi)


print("CONTROL loop 1, h = 0: nonzero roots in (1e-6, 1]")
for K in (0.5, 0.9, 0.99, 1.01, 1.1, 2.0):
    n = count_roots(lambda C: loop1(C, K, 0.0), 1e-6, 1.0)
    print(f"  K = {K:<5} nonzero roots {n}  (expect {1 if K > 1 else 0})")

print("\nCONTROL loop 2, gamma = 1/2: numeric C vs closed form x/(x+2), x = [y + sqrt(y^2 + 8y)]/2")
worst = 0.0
for y in np.geomspace(1e-4, 1e4, 81):
    x = 0.5 * (y + np.sqrt(y * y + 8 * y))
    worst = max(worst, abs(solve2(y, 0.5) / (x / (x + 2)) - 1))
print(f"  worst relative difference {worst:.2e}")

print("\nLOOP 2: number of roots in (1e-9, 1] and gain d(RHS)/dC at the root, y = 1e-4 .. 1e4")
for g in (0.25, 0.5, 0.91, 1.0, 2.0, 4.0):
    counts, gains = set(), []
    for y in np.geomspace(1e-4, 1e4, 81):
        # 1 - C underflows for large y at large gamma: RHS rounds to 1.0, so extend the grid past C = 1
        counts.add(count_roots(lambda C: loop2(C, y, g), 1e-9, 1.5, 20001))
        C = solve2(y, g)
        # d/dC tanh(g ln(1+y/C)) = -(1 - tanh^2) * g*y / (C*(C + y))
        gains.append(-(1 - loop2(C, y, g) ** 2) * g * y / (C * (C + y)))
    print(f"  gamma = {g:<5} root counts {sorted(counts)}  gain min {min(gains):+.4f}  max {max(gains):+.2e}")

print("\nLOOP 1 gain at the nonzero root, h = 0 (positive, below 1; tends to 1 at K = 1)")
for K in (1.0005, 1.01, 1.092, 1.5, 2.0):
    lo, hi = 1e-9, 1.0
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if np.tanh(K * m) > m:
            lo = m
        else:
            hi = m
    print(f"  K = {K:<7} C* {lo:.4f}  gain {K * (1 - lo * lo):+.4f}")
