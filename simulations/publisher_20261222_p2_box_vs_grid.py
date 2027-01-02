"""P2 control of publisher_20261205_uniform_field_sep_check.py: it missed its registered tolerance. Why?
(Publisher, 2026-12-22; answers Nova's review of PR #28.)

The 12-05 docstring registered "to ~1% at this resolution". The run gave 0.4957 against 0.4791, +3.5%: a miss.
The 12-05 log called it a pass "inside the ~6% box bias I predicted before running"; that 6% is in the script's
printed text, not in the registered P2. Halving the disc gave +1.8%, a factor 1.9, where a pure box bias
O((a/b)^2) would give 4. So "finite box" alone was not shown either. Here box and grid are varied separately.

Closed form for a disc (radius a) centred in a CIRCULAR Dirichlet box (radius b), beta = (Cin-Cout)/(Cin+Cout):
  g_in/g0 = [2 Cout/(Cin+Cout)] / (1 - beta a^2/b^2).   The box here is square with half-width b, so this is approximate.
Usage: python3 publisher_20261222_p2_box_vs_grid.py N L a     (one case per process)
"""
import sys
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
N, L, a = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
Cin, Cout, h = 1.0, 0.315, L / (N - 1)
x = np.linspace(-L / 2, L / 2, N); X, Y = np.meshgrid(x, x, indexing="ij"); R = np.hypot(X, Y)
C = np.where(R < a, Cin, Cout)
k = np.arange(N * N).reshape(N, N); I = k[1:-1, 1:-1].ravel()
faces = [(k[:-2, 1:-1], .5 * (C[1:-1, 1:-1] + C[:-2, 1:-1])), (k[2:, 1:-1], .5 * (C[1:-1, 1:-1] + C[2:, 1:-1])),
         (k[1:-1, :-2], .5 * (C[1:-1, 1:-1] + C[1:-1, :-2])), (k[1:-1, 2:], .5 * (C[1:-1, 1:-1] + C[1:-1, 2:]))]
edge = np.setdiff1d(k.ravel(), I)
rows = [I] * 4 + [I, edge]; cols = [f.ravel() for f, _ in faces] + [I, edge]
vals = [c.ravel() for _, c in faces] + [-sum(c.ravel() for _, c in faces), np.ones(edge.size)]
A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N * N, N * N))
b = np.zeros(N * N); b[edge] = -X.ravel()[edge]
P = spl.spsolve(A, b).reshape(N, N)
gx = np.zeros_like(P); gx[1:-1] = -(P[2:] - P[:-2]) / (2 * h)
num = gx[R < 0.6 * a].mean(); ana = 2 * Cout / (Cin + Cout); beta = (Cin - Cout) / (Cin + Cout)
box = ana / (1 - beta * (a / (L / 2)) ** 2)
print(f"N={N} L={L:g} a={a:g} h={h:.3f} b/a={L/2/a:4.1f} a/h={a/h:5.1f} | g_in/g0 {num:.4f} | vs infinite-box {ana:.4f}: {100*(num/ana-1):+.2f}% | vs finite-box form {box:.4f}: {100*(num/box-1):+.2f}%")
