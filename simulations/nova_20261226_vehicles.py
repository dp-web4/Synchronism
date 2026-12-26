"""Exploratory two-rod encounter assay. Python 3 + NumPy. No imposed bond."""
import argparse
import numpy as np

SITES = np.array([-1., 0., 1.])
RANGE = 0.30
K = 12.
FORMATION = 20.
PROBE = 3.


def dot(a, b):
    return (a.conj() * b).real


def contact(p, h, k, reach=RANGE):
    """Every inter-body pair of beads feels the same radial force."""
    z = p[..., None] + h[..., None] * SITES
    d = z[:, 1, None, :] - z[:, 0, :, None]
    r = np.abs(d)
    gap = r - 1.
    # Continuous triangular attraction outside diameter, soft core inside.
    f = K * np.minimum(gap, 0) + k * np.maximum(0, np.minimum(gap, reach-gap))
    force = d * (f / np.maximum(r, 1e-12))
    net = force.sum(axis=(1, 2))
    moment = np.stack(((force * SITES[None, :, None]).sum(axis=(1, 2)),
                       -(force * SITES).sum(axis=(1, 2))), axis=1)
    torque = (h.conj() * moment).imag
    return np.stack((net, -net), axis=1), torque


def step(p, h, dt, k, speed=1., reach=RANGE):
    force, torque = contact(p, h, k, reach)
    p += dt * (speed * h + force)
    h *= np.exp(1j * dt * 1.5 * torque)


def incoming(n, seed):
    rng = np.random.default_rng(seed)
    h = np.exp(2j * np.pi * rng.random((n, 2)))
    u = h[:, 0] - h[:, 1]
    r = u / np.abs(u) * (3.5 + 1j * rng.uniform(-3.3, 3.3, n))
    return np.stack((-r/2, r/2), axis=1), h


def geometry(p, h, window):
    axis = h.sum(axis=1)
    axis /= np.maximum(np.abs(axis), 1e-12)
    d = p[:, 1] - p[:, 0]
    return ((dot(h[:, 0], h[:, 1]) > np.cos(np.deg2rad(15)))
            & (np.abs(dot(d, axis)) < window)
            & (np.abs(np.abs(dot(d, axis*1j))-1) < 0.2))


def form(n, seed, dt, k, reach, window):
    p, h = incoming(n, seed)
    kept = np.ones(n, dtype=bool)
    for i in range(round(FORMATION/dt)):
        step(p, h, dt, k, reach=reach)
        if i+1 >= round((FORMATION-PROBE)/dt):
            kept &= geometry(p, h, window)
    return p[kept], h[kept]


def probe(p0, h0, dt, k, reach, window, ghost=False, pooled=False):
    """Branch each encounter into mirrored fields and a flat field."""
    n = len(p0)
    origin = p0.mean(axis=1, keepdims=True)
    normal = np.exp(1j*np.angle(h0.mean(axis=1, keepdims=True))) * 1j
    grad = np.repeat(normal, 3, axis=0) * np.tile([.30, -.30, 0.], n)[:, None]
    p = np.repeat(p0-origin, 3, axis=0)
    h = np.repeat(h0, 3, axis=0)
    first = h.copy()
    kept = np.ones(len(p), dtype=bool)
    for _ in range(round(PROBE/dt)):
        speed = 1 + np.tanh(dot(p, grad))
        if pooled:
            speed = speed.mean(axis=1, keepdims=True)
        if ghost:
            p += dt * speed * h
        else:
            step(p, h, dt, k, speed, reach)
        kept &= geometry(p, h, window)
    angles = np.angle(h * first.conj()).reshape(n, 3, 2)
    plus, minus, flat = angles.transpose(1, 0, 2)
    # Both actual bodies must turn, in opposite senses under the two fields.
    signed = np.minimum(-plus, minus).min(axis=1)
    ok = (kept.reshape(n, 3).all(axis=1) & (signed > .10)
          & (np.abs(flat).max(axis=1) < .05))
    return ok, signed


def assay(n, seed, dt, k, reach, window):
    p, h = form(n, seed, dt, k, reach, window)
    print(f'k={k:g} reach={reach:g} candidates={len(p)}/{n}')
    if not len(p):
        return
    for label, opts in [('intact', {}), ('pooled', dict(pooled=True)),
                        ('ghost', dict(ghost=True)), ('repulsion_only', {})]:
        if k == 0 and label == 'repulsion_only':
            continue
        stiffness = 0 if label == 'repulsion_only' else k
        ok, signed = probe(p, h, dt, stiffness, reach, window, **opts)
        if label == 'intact':
            offset = np.abs(dot(p[:, 1]-p[:, 0], np.exp(1j*np.angle(h.mean(axis=1)))))
            print(f'  passes_with_initial_offset_within_0.02_of_0.5={np.sum(ok & (np.abs(offset-.5)<.02))}')
        print(f'  {label}: steering={ok.sum()}/{len(p)} '
              f'median_min_signed_turn={np.median(signed):.5f} rad')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n', type=int, default=1024)
    ap.add_argument('--dt', type=float, default=.01)
    ap.add_argument('--seed', type=int, default=20261226)
    ap.add_argument('--window', type=float, default=.65)
    args = ap.parse_args()
    if args.n < 1 or not 0 < args.dt <= .01 or args.window <= 0:
        ap.error('require n >= 1, 0 < dt <= .01 and a positive window')
    if any(abs(t/args.dt-round(t/args.dt)) > 1e-8 for t in (FORMATION, PROBE)):
        ap.error('dt must divide both formation and probe durations')
    print(f'n={args.n} seed={args.seed} dt={args.dt:g} window={args.window:g}')
    for strength, radius in [(0., RANGE), (K, RANGE), (K, .15)]:
        assay(args.n, args.seed, args.dt, strength, radius, args.window)
