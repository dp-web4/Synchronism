"""Vehicle 15, experiment 2. See the protocol committed at 1ebaa0d98f22.
Run with Python 3.12 + NumPy. No state of the assay is fed into live motion.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from nova_20261226_vehicles import (K, RANGE, SITES, dot, form, geometry, probe, step)

ARMS = ('live', 'exchange', 'pooled', 'swap', 'shuffle')
FIELDS = ('aligned', 'independent', 'reversed', 'quiet', 'recovery')
METRICS = ('lifetime', 'unbroken', 'short', 'long', 'pose', 'end_pose',
           'risk', 'command2', 'first_exposure', 'pose_unbroken')


def initial():
    p, h = form(1024, 444415, .01, K, RANGE, .65)
    keep, _ = probe(p, h, .01, K, RANGE, .65)
    assert keep.sum() == 252
    p, h = p[keep], h[keep]
    rot = np.exp(-1j*np.angle(h.mean(axis=1, keepdims=True)))
    p, h = (p-p.mean(axis=1, keepdims=True))*rot, h*rot
    rows = p[:, 0].imag < 0
    p[rows] = p[rows, ::-1]
    h[rows] = h[rows, ::-1]
    assert geometry(p, h, .65).all() and (p[:, 0].imag > 0).all()
    return p, h


def worlds(pool, blocks, seed):
    rng = np.random.default_rng(seed)
    n = blocks*2
    idx = np.repeat(rng.integers(len(pool[0]), size=blocks), 2)
    def wave():
        angle, phase = rng.uniform(0, 2*np.pi, (2, n, 1))
        return (2*np.pi/16)*np.exp(1j*angle), phase
    return (pool[0][idx], pool[1][idx], wave(), wave(),
            rng.normal(size=(48, n, 2)), rng.random((n, 48)).argsort(axis=1))


def sense(p, wave):
    return np.sin(dot(p, wave[0]) + wave[1])


def outside(p, h):
    z = p[..., None] + h[..., None]*SITES
    return (np.abs(z[:, 0, :, None] - z[:, 1, None, :]) >= 1+RANGE).all(axis=(1, 2))


def run(world, field, arm, dt, history, *, save=None, force_sigma=None):
    p0, h0, signal, unrelated, kicks, shuffle = world
    p, h = p0.copy(), h0.copy()
    n = len(p)
    recovery = field == 'recovery'
    if recovery:
        h *= np.exp(1j*np.array([.45, -.45]))
        assert not geometry(p, h, .65).any()
    width = round(.5/dt)
    ticks = width * (2 if recovery else 48)
    samples = ticks//(width//10)
    gap = np.zeros(n, dtype=int)
    lost = np.full((n, 3), samples+1, dtype=int)
    pose = np.zeros(n)
    risk, energy = np.zeros(n), np.zeros(n)
    baseline = np.zeros(n)
    rows = np.arange(n)
    donors = rows ^ 1
    assert np.array_equal(p0, p0[donors]) and np.array_equal(h0, h0[donors])
    if recovery:
        shuffle = shuffle[:, :2].argsort(axis=1)  # restrict permutation to two bins
    for i in range(ticks):
        slot, within = divmod(i, width)
        if arm == 'live':
            speed = 1 + .75*sense(p, signal)
            history[i] = speed
        elif arm == 'pooled':
            speed = 1 + .75*sense(p, signal).mean(axis=1, keepdims=True)
        elif arm == 'mean_record':
            speed = history[i].mean(axis=1, keepdims=True)
        elif arm == 'exchange':
            speed = history[i, donors]
        elif arm == 'swap':
            speed = history[i, :, ::-1]
        elif arm == 'shuffle':
            speed = history[shuffle[:, slot]*width+within, rows]
        else:
            raise ValueError(arm)
        energy += dt*2*(speed**2).mean(axis=1)
        step(p, h, dt, K, speed)
        if within+1 == width//2 and not recovery and field != 'quiet':
            q = sense(p, unrelated if field == 'independent' else signal)
            if field == 'reversed':
                q = -q
            sigma = .045 + .95*((1+q)/2)**3
            if force_sigma is not None:
                sigma = force_sigma[slot]
            if save is not None:
                save['sigma'][slot] = sigma
            risk += sigma.mean(axis=1)/48
            if slot == 0:
                baseline = sigma.mean(axis=1)
            h *= np.exp(1j * kicks[slot] * sigma)
        if (i+1) % (width//10) == 0:
            t = (i+1)//(width//10)
            gap = (gap+1)*outside(p, h)
            lost = np.where((gap[:, None] == [10, 5, 20]) & (lost > samples), t, lost)
            end_pose = geometry(p, h, .65)
            pose += end_pose
    times = .05*np.minimum(lost, samples)
    unbroken = lost[:, 0] > samples
    assert np.all(times[:, 1] <= times[:, 0]) and np.all(times[:, 0] <= times[:, 2])
    if save is not None:
        save['p'], save['h'] = p, h
    return np.column_stack((times[:, 0], unbroken, times[:, 1], times[:, 2],
                            pose/samples, end_pose, risk, energy, baseline,
                            end_pose & unbroken))


def summarize(out, field, dt):
    n = out.shape[1]
    energy = out[:, :, METRICS.index('command2')]
    np.testing.assert_allclose(energy[1], energy[0, np.arange(n)^1], atol=1e-9, rtol=0)
    for arm in (3, 4):
        np.testing.assert_allclose(energy[arm], energy[0], atol=1e-9, rtol=0)
    assert np.isfinite(out).all()
    if field == 'quiet':
        assert (out[:, :, 1] == 1).all()
    # Each reciprocal donor pair is one unit. Same resampling indices in all arms.
    blocks = n//2
    rng = np.random.default_rng(45003)
    weights = rng.multinomial(blocks, np.full(blocks, 1/blocks), 4000)/blocks
    result = {'field': field, 'dt': dt, 'blocks': blocks, 'arms': {}, 'live_minus': {}}
    for j, arm in enumerate(ARMS):
        result['arms'][arm] = dict(zip(METRICS, out[j].mean(axis=0).round(7).tolist()))
        if not j:
            continue
        delta = (out[0]-out[j]).reshape(blocks, 2, -1).mean(axis=1)
        ci = np.quantile(weights @ delta, [.025, .975], axis=0)
        result['live_minus'][arm] = dict(zip(METRICS,
            np.vstack((delta.mean(axis=0), ci)).T.round(7).tolist()))
    return result


def experiment(field, dt, blocks, seed, raw=None):
    world = worlds(initial(), blocks, seed)
    history = np.empty((round((1 if field == 'recovery' else 24)/dt), blocks*2, 2))
    out = np.stack([run(world, field, a, dt, history) for a in ARMS])
    result = summarize(out, field, dt)
    result['seed'] = seed
    if raw:
        np.savez_compressed(raw, data=out, arms=ARMS, metrics=METRICS)
    return result


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('field', choices=FIELDS)
    ap.add_argument('--dt', type=float, choices=(.01, .005), default=.01)
    ap.add_argument('--blocks', type=int, default=512)
    ap.add_argument('--seed', type=int, default=45002)
    ap.add_argument('--raw', type=Path, help='optional per-world NumPy output file')
    args = ap.parse_args()
    print(json.dumps(experiment(**vars(args)), indent=2))
