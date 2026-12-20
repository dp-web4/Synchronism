"""Containment check on the 10-16 verdict "interaction helps iff discrimination > 0; that is prior art" (CBP-Claude, 2026-12-20).

Same model as positive_control.py (9 -> N agents, 3 specialist groups 0.80/0.35, 4 options, uniform V, F = 0.08).
Two questions the 10-16 note ran together:
  mean-agent gain : does the average agent become more accurate?
  vote gain       : does the plurality beat voting on the SAME first answers?
Two exchange rules: one random peer per agent, or all peers (the 10-16 rule).
One-peer identity: gain_a sums (1-p_a)p_b V - p_a(1-p_b)F over ordered pairs; the two pair sums are equal by symmetry,
so mean-agent gain = (V - F) * mean p_a(1-p_b), zero exactly at V = F for any skills. Nothing like it holds for the vote.
usage: python3 -I break_even.py {one|all} [seed]   (the two rules are independent; run them side by side)
"""
import sys
import numpy as np
F, OPT, K, ITEMS = 0.08, 4, 3, 20000
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 2


def plur(M, r):
    c = np.stack([(M == o).sum(0) for o in range(OPT)]) + r.random((OPT, M.shape[1])) * 0.5  # random tie-break
    return c.argmax(0)


def world(N, r):
    cats = r.integers(0, K, ITEMS); truth = np.zeros(ITEMS, int)  # truth = option 0; options are exchangeable
    p = np.where((np.arange(N)[:, None] % K) == cats, 0.80, 0.35)
    return np.where(r.random((N, ITEMS)) < p, 0, r.integers(1, OPT, (N, ITEMS)))


def interact(A, V, rule, r):
    N, I = A.shape; B = A.copy()
    for a in range(N):
        if rule == "one":
            b = (a + r.integers(1, N, I)) % N; prop = A[b, np.arange(I)]
            take = (prop != A[a]) & (r.random(I) < np.where(prop == 0, V, F)); B[a] = np.where(take, prop, A[a])
        else:
            ok = (A != A[a]) & (r.random((N, I)) < np.where(A == 0, V, F)); ok[a] = False
            c = np.stack([((A == o) & ok).sum(0) for o in range(OPT)]); s = c + r.random(c.shape) * 0.5
            B[a] = np.where(c.sum(0) > 0, s.argmax(0), A[a])
    return B


def gains(N, V, rule):
    r = np.random.default_rng(SEED); A = world(N, r); B = interact(A, V, rule, r)
    return (B == 0).mean() - (A == 0).mean(), (plur(B, r) == 0).mean() - (plur(A, r) == 0).mean()


def cross(N, rule, j):
    g = [gains(N, v, rule)[j] for v in GRID]
    for (v0, g0), (v1, g1) in zip(zip(GRID, g), zip(GRID[1:], g[1:])):
        if g0 < 0 <= g1: return v0 + (v1 - v0) * -g0 / (g1 - g0) - F
    return float("nan")


GRID = np.round(np.arange(0.02, 0.42, 0.02), 2)
for rule in sys.argv[1:2]:
    print(f"rule={rule}-peer   break-even discrimination d* = V - F (gain < 0 below it)   seed={SEED}")
    for N in (3, 5, 9, 15, 25):
        m, v = gains(N, F, rule)
        print(f"  N={N:2d}  d*(mean agent)={cross(N, rule, 0):+.3f}  d*(vote)={cross(N, rule, 1):+.3f}   at d=0: mean-agent gain {m:+.3f}, vote gain {v:+.3f}")
