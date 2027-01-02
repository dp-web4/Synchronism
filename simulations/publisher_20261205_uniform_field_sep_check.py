"""
Does a UNIFORM external field drop out of a system's internal motion under
div[C(rho) grad Phi] = 4 pi G rho ?   Publisher lane, 2026-12-05.

Why: whitepaper §5.15 (08-04, 08-24 amendments), the executive summary and the
conclusion print "EFE = 0 exactly" and "the Strong Equivalence Principle holds by
construction because C = C(rho_local), and a uniform external field leaves local
rho unchanged".  The 08-24 support figure (5.6e-13, efe_locality_vs_phi_dependence.py)
was back-annotated on 2026-09-17 as certifying SUPERPOSITION: the host field as
refracted by the dwarf's own C sits inside the subtracted reference solve.
Site back-annotation c09f9b35 (2026-12-04, (iii)) rescopes the site's wording the
same way.  This script checks the claim directly, written from the field equation,
no sibling-repo code imported.

Setup (2D, same conservative 5-point scheme as the 08-24 script): a Gaussian
"dwarf" of density rho_d; a uniform external field g0 imposed through the
Dirichlet boundary Phi = -g0 * x.  The external part of the field is
Phi_ext = Phi(dwarf + g0) - Phi(dwarf alone), solved with the SAME C both times
(C depends on rho only, so it is unchanged by g0, as the paper says).  SEP in
its operational form: g0 must enter internal motion only as a uniform
acceleration, i.e. grad Phi_ext must be constant across the system.

Predictions, written before running:
  P1 control, C uniform: grad Phi_ext uniform to solver precision (<1e-8 relative).
  P2 control, C = C_in on a disc, C_out outside: interior field = 2 C_out/(C_in+C_out) g0
     (2D dielectric cylinder), uniform inside, to ~1% at this resolution.
  P3 density-keyed C(rho_d): internal spread of grad Phi_ext is O(0.1-1) of g0, not ~0.
  P4 the effect is linear in g0 (field equation is linear in Phi).
  P5 the mass-weighted mean of g_ext over the dwarf (its centre-of-mass acceleration
     under L2, g = -grad Phi) differs from g0: composite free fall is not universal.
  P6 algebraic reading g = g_N/C: the external part g0/C(x) also varies across the dwarf.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl

N = 201; L = 40.0; h = L / (N - 1)
x = np.linspace(-L / 2, L / 2, N); X, Y = np.meshgrid(x, x, indexing="ij")
R = np.hypot(X, Y)
idx = lambda i, j: i * N + j


def operator(C):
    Cx = 0.5 * (C[1:, :] + C[:-1, :]); Cy = 0.5 * (C[:, 1:] + C[:, :-1])
    rows, cols, vals = [], [], []
    for i in range(N):
        for j in range(N):
            k = idx(i, j)
            if i in (0, N - 1) or j in (0, N - 1):
                rows.append(k); cols.append(k); vals.append(1.0); continue
            d = 0.0
            for di, dj, cf in ((-1, 0, Cx[i - 1, j]), (1, 0, Cx[i, j]), (0, -1, Cy[i, j - 1]), (0, 1, Cy[i, j])):
                rows.append(k); cols.append(idx(i + di, j + dj)); vals.append(cf / h**2); d -= cf / h**2
            rows.append(k); cols.append(k); vals.append(d)
    return sp.csr_matrix((vals, (rows, cols)), shape=(N * N, N * N)).tocsc()


def solve(A, rho, g0):
    b = (4 * np.pi * rho).ravel().copy()
    edge = np.zeros((N, N), bool); edge[0, :] = edge[-1, :] = edge[:, 0] = edge[:, -1] = True
    b[edge.ravel()] = (-g0 * X)[edge]
    return spl.spsolve(A, b).reshape(N, N)


def grad_x(P):
    gx = np.zeros_like(P); gx[1:-1, :] = -(P[2:, :] - P[:-2, :]) / (2 * h); return gx


def grad_y(P):
    gy = np.zeros_like(P); gy[:, 1:-1] = -(P[:, 2:] - P[:, :-2]) / (2 * h); return gy


def external_part(C, rho, g0):
    A = operator(C)
    P_both = solve(A, rho, g0); P_self = solve(A, rho, 0.0)
    Pe = P_both - P_self
    return grad_x(Pe), grad_y(Pe)


rho_d = np.exp(-R**2 / (2 * 1.5**2))            # the dwarf
inner = R < 4.5                                   # its body (3 sigma)
g0 = 1e-2

print("P1 control, C uniform")
gx, gy = external_part(np.ones((N, N)), rho_d, g0)
print(f"   gx/g0 over the body: min {gx[inner].min()/g0:.10f} max {gx[inner].max()/g0:.10f}; max|gy|/g0 {np.abs(gy[inner]).max()/g0:.2e}")

print("P2 control, dielectric disc C_in = 1 inside r < 5, C_out = 0.315 outside")
Cin, Cout = 1.0, 0.315
Cdisc = np.where(R < 5.0, Cin, Cout)
gx, gy = external_part(Cdisc, np.zeros((N, N)), g0)
core = R < 3.0
print(f"   interior gx/g0 mean {gx[core].mean()/g0:.4f} (spread {np.ptp(gx[core])/g0:.4f}); analytic 2Cout/(Cin+Cout) = {2*Cout/(Cin+Cout):.4f}")
print("   (finite box: the Dirichlet edge at 4x the disc radius biases this by O((5/20)^2) ~ 6%)")

# density-keyed C: the floored Hill form the paper identifies with RG's permittivity,
# C = Om + (1-Om) * x/(1+x), x = (rho/rho_c)^p, with the knee inside the dwarf.
Om, p = 0.315, 1.0
for rho_c in (0.1, 0.5):
    xx = (rho_d / rho_c) ** p
    C = Om + (1 - Om) * xx / (1 + xx)
    print(f"P3-P6 density-keyed C, rho_c = {rho_c} (C ranges {C[inner].min():.3f}..{C.max():.3f} over the body)")
    res = {}
    for gg in (g0, 2 * g0):
        gx, gy = external_part(C, rho_d, gg)
        res[gg] = (gx, gy)
    gx, gy = res[g0]
    spread = np.ptp(gx[inner]) / g0
    print(f"   P3 internal spread of g_ext,x over the body: {spread:.3f} g0  (centre {gx[N//2, N//2]/g0:.3f} g0, body edge min {gx[inner].min()/g0:.3f}, max {gx[inner].max()/g0:.3f})")
    print(f"      max |g_ext,y| over the body: {np.abs(gy[inner]).max()/g0:.3f} g0  (a uniform field has none)")
    gx2, _ = res[2 * g0]
    lin = np.abs(gx2[inner] - 2 * gx[inner]).max() / np.abs(gx[inner]).max()
    print(f"   P4 linearity: max|g(2 g0) - 2 g(g0)| / max|g(g0)| = {lin:.2e}")
    m = rho_d[inner]
    com = (m * gx[inner]).sum() / m.sum()
    print(f"   P5 L2 centre-of-mass acceleration from g0: {com/g0:.3f} g0")
    alg = g0 / C[inner]
    print(f"   P6 algebraic g0/C(x) over the body: {alg.min()/g0:.3f} .. {alg.max()/g0:.3f} g0 (spread {np.ptp(alg)/g0:.3f})")
