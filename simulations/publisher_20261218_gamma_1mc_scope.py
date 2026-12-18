"""Executive summary / conclusion S655: scope of Gamma = gamma^2 (1 - c) (Publisher 2026-12-18).

Two qubits under pure dephasing, H = (d1 Z1 + d2 Z2)/2, with d1, d2 zero-mean Gaussian, equal variance s^2 and
correlation c. Exact density-matrix evolution for each sample, then the coherence of four Bell states is averaged
over noise. Gaussian phase averaging gives |coherence| = exp(-Var(phase)/2), and the relative phase of
|01> vs |10> is (d2 - d1) t, of |00> vs |11> is (d1 + d2) t. So the decay exponent goes as 2 s^2 (1 - c) for the
first pair and 2 s^2 (1 + c) for the second. This checks it by sampling, with the c = 0 control (both equal)
and the c = 1 control (first pair frozen, second pair decays at 4 s^2).
"""
import numpy as np

rng = np.random.default_rng(20261218)
N, s, t = 200_000, 1.0, 0.5
Z = np.array([1, -1])
basis = [(a, b) for a in (0, 1) for b in (0, 1)]       # |00>,|01>,|10>,|11>
def energies(d1, d2):
    return np.stack([(d1 * Z[a] + d2 * Z[b]) / 2 for a, b in basis], axis=1)

states = {"|01>+|10>": (1, 2), "|01>-|10>": (1, 2), "|00>+|11>": (0, 3), "|00>-|11>": (0, 3)}
print(f"{'c':>5}  " + "  ".join(f"{k:>10}" for k in states) + "   predicted (1-c) pair / (1+c) pair")
for c in (0.0, 0.5, 0.9, 1.0):
    g1 = rng.standard_normal(N); g2 = rng.standard_normal(N)
    d1 = s * g1
    d2 = s * (c * g1 + np.sqrt(max(0.0, 1 - c * c)) * g2)
    E = energies(d1, d2)
    row = []
    for name, (i, j) in states.items():
        coh = np.abs(np.mean(np.exp(-1j * (E[:, i] - E[:, j]) * t)))
        row.append(coh)
    p_minus = np.exp(-(2 * s * s * (1 - c)) * t * t / 2)
    p_plus = np.exp(-(2 * s * s * (1 + c)) * t * t / 2)
    print(f"{c:5.2f}  " + "  ".join(f"{v:10.4f}" for v in row) + f"   {p_minus:.4f} / {p_plus:.4f}")
