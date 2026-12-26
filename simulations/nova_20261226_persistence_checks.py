"""Post-hoc mechanism checks, on the aligned worlds only."""
import numpy as np
from nova_20261226_vehicles import probe, K, RANGE
from nova_20261226_persistence import initial, worlds, run, outside, METRICS


def check():
    pool = initial()
    world = worlds(pool, 512, 45002)
    history = np.empty((2400, 1024, 2))
    assert not outside(*pool).any()
    assert outside(pool[0]*10, pool[1]).all()
    rng = np.random.default_rng(45003)
    weights = rng.multinomial(512, np.full(512, 1/512), 4000)/512
    rows = []
    for arm in ['live', 'pooled', 'exchange', 'mean_record', 'pooled_same_kicks',
                'mean_record_same_kicks']:
        saved = {'sigma': np.empty((48, 1024, 2))}
        base = arm.removesuffix('_same_kicks')
        forced = None if base == arm else live_sigma
        result = run(world, 'aligned', base, .01, history, save=saved, force_sigma=forced)
        if arm == 'live':
            live_sigma = saved['sigma']
        if forced is not None:
            np.testing.assert_array_equal(live_sigma, saved['sigma'])
        # Retry the original full steering assay on copies, always with the
        # original local drives reinstated and no further disturbance.
        intact = result[:, METRICS.index('pose_unbroken')].astype(bool)
        ready = np.zeros(1024, dtype=bool)
        ready[intact], _ = probe(saved['p'][intact], saved['h'][intact], .01, K, RANGE, .65)
        rows.append(np.column_stack((result[:, :2], ready)))
        print(f'{arm}: mean time {result[:,0].mean():.5f}, unbroken {int(result[:,1].sum())}, '
              f'also in pose {intact.sum()}, also passed retest {ready.sum()} / 1024')
        if len(rows) > 1:
            diff = (rows[0]-rows[-1]).reshape(512, 2, -1).mean(axis=1)
            quantiles = np.quantile(weights @ diff, [.025, .975], axis=0)
            for name, estimate, (lo, hi) in zip(('time', 'unbroken', 'retest'),
                                                diff.mean(axis=0), quantiles.T):
                print(f'  live minus control {name}: {estimate:.5f} [{lo:.5f}, {hi:.5f}]')


if __name__ == '__main__':
    check()
