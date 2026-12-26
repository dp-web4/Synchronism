"""A sequence on the same bodies, plus mechanics checks for the encounter assay."""
import numpy as np
from nova_20261226_vehicles import K, RANGE, contact, dot, form, geometry, probe, step


def check():
    p = np.array([[0j, .48+.90j]])
    h = np.exp(1j*np.array([[.03, -.02]]))
    f, t = contact(p, h, K)
    assert np.max(np.abs(f.sum(axis=1))) < 1e-12
    assert np.max(np.abs((t+(p.conj()*f).imag).sum(axis=1))) < 1e-12
    for rot in (1, 1j):
        b, c = contact((p[:, ::-1]+8)*rot, h[:, ::-1]*rot, K)
        np.testing.assert_allclose(b, f[:, ::-1]*rot)
        np.testing.assert_allclose(c, t[:, ::-1])
    # Bodies far apart: changing the drive can never supply a torque.
    p *= 100
    old = h.copy()
    step(p, h, .01, K, np.array([[1.8, .2]]))
    np.testing.assert_array_equal(old, h)
    # Reference configuration for the instrument, excluded from encounter counts.
    p = np.array([[0j, .5+np.sqrt(.75)*1j]])
    h = np.ones_like(p)
    for opts in ({}, {'ghost': True}, {'pooled': True}):
        passed, _ = probe(p, h, .01, K, RANGE, .65, **opts)
        assert passed[0] == (not opts)
    print('force, torque, symmetry, isolation and reference checks passed')


def sequence(p, h, k, dt=.01):
    # All candidates enter, including any that failed the three-branch assay.
    n = len(p)
    p = p - p.mean(axis=1, keepdims=True)
    h = h.copy()
    normal = np.exp(1j*np.angle(h.mean(axis=1, keepdims=True))) * 1j
    keep = np.ones(n, dtype=bool)
    for direction in (1, -1, 1, -1):
        previous = h.copy()
        for _ in range(round(3/dt)):
            drive = 1 + np.tanh(dot(p, .30*direction*normal))
            step(p, h, dt, k, drive)
            keep &= geometry(p, h, .65)
        keep &= (-direction*np.angle(h*previous.conj()) > .10).all(axis=1)
        print(f'  {direction:+d} cumulative passes {keep.sum()}/{n}')
    return keep


if __name__ == '__main__':
    check()
    p, h = form(1024, 444415, .01, K, RANGE, .65)
    mirrored, _ = probe(p, h, .01, K, RANGE, .65)
    for k in [K, 0]:
        print(f'sequence k={k:g}')
        result = sequence(p, h, k)
        print(f"  also passed intact mirror test {(mirrored & result).sum()}")
