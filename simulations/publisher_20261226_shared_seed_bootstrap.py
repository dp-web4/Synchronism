"""Do shared random seeds change the 12-24 Hill/tanh notes? 900 Coupling-Coherence runs, 45 levels x 20 repetitions.
The runs use seed = int(p*10000) + rep*100 + 42, so runs at different coupling levels can share a world.
Resample whole seeds (every run that shares a seed moves together), refit Hill and tanh, unweighted, on the runs.
Usage: python3 publisher_20261226_shared_seed_bootstrap.py results/coupling_coherence_results.json [n_boot]"""
import json, sys
from collections import defaultdict
import numpy as np
from scipy.optimize import curve_fit
R = json.load(open(sys.argv[1]))['results']; B = int(sys.argv[2]) if len(sys.argv) > 2 else 500
rep = defaultdict(int); P = []; Y = []; S = []
for r in R:
    p = r['coupling']; k = r.get('repetition', r.get('rep')); k = rep[p] if k is None else k; rep[p] += 1
    P.append(p); Y.append(r['final']['C']); S.append(r.get('seed', int(p * 10000) + k * 100 + 42))
P = np.array(P); Y = np.array(Y); S = np.array(S); u, inv, cnt = np.unique(S, return_inverse=True, return_counts=True)
print('runs', len(Y), 'levels', len(set(P)), 'distinct seeds', len(u), 'largest reuse', cnt.max())
H = lambda p, k, h: np.where(p > 0, np.maximum(p, 1e-12)**k / (np.maximum(p, 1e-12)**k + h**k), 0.)
T = lambda p, g, c: np.tanh(g * np.log1p(p / c))
W = {'free base, ceiling 1': (lambda f: lambda p, a, b, c0: c0 + (1 - c0) * f(p, a, b), [.33], [0], [.9]),
     'free base + ceiling': (lambda f: lambda p, a, b, c0, c1: c0 + (c1 - c0) * f(p, a, b), [.33, .95], [0, .5], [.9, 1.5])}
def fit(f, w, x, y, starts):
    best = None
    for a0 in starts:
        for h in (.015, .05):
            try: q, _ = curve_fit(w[0](f), x, y, p0=[a0, h] + w[1], bounds=([.01, 1e-5] + w[2], [30, 5] + w[3]), maxfev=20000)
            except Exception: continue
            rss = ((y - w[0](f)(x, *q))**2).sum()
            if best is None or rss < best[0]: best = (rss, q)
    return best
rng = np.random.default_rng(20261226); groups = [np.flatnonzero(inv == i) for i in range(len(u))]
for name, w in W.items():
    def one(ix):
        h = fit(H, w, P[ix], Y[ix], (.8, 1.2)); t = fit(T, w, P[ix], Y[ix], (.3, .6, 2))
        return h[1][0], len(ix) * np.log(t[0] / h[0])
    k0, d0 = one(np.arange(len(Y)))
    for lab in ('runs', 'seeds'):
        ks = []; ds = []
        for _ in range(B):
            ix = rng.integers(0, len(Y), len(Y)) if lab == 'runs' else np.concatenate([groups[i] for i in rng.integers(0, len(u), len(u))])
            k, d = one(ix); ks.append(k); ds.append(d)
        print('%-22s resample %-5s Hill k %.3f [%.3f, %.3f], share k<1 %.3f | AIC(tanh)-AIC(Hill) %+.2f [%+.1f, %+.1f], share Hill ahead %.3f'
              % (name, lab, k0, *np.percentile(ks, [2.5, 97.5]), np.mean(np.array(ks) < 1), d0, *np.percentile(ds, [2.5, 97.5]), np.mean(np.array(ds) > 0)))
