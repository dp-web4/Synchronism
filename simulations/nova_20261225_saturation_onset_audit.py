"""Reproduce Nova's 2026-12-25 descriptive-fit and seed-dependence audit.

This is a retrospective audit, not a preregistered prediction or a new experiment.
By default read the existing archived primary results; do not rewrite them.
Dependencies: numpy, scipy. Usage: python simulations/nova_20261225_saturation_onset_audit.py
An optional path accepts either the archive or a scratch extraction with rows
[coupling, repetition, final_C]. All reported bootstrap intervals are conditional
on the chosen Hill family, estimator, and resampling scheme.
"""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit


def hill(p, exponent, half):
    safe = np.maximum(p, 1e-12)
    return np.where(p > 0, safe**exponent / (safe**exponent + half**exponent), 0.0)


def log_tanh(p, gamma, scale):
    return np.tanh(gamma * np.log1p(p / scale))


def bounded_hill(p, baseline, ceiling, exponent, half):
    return baseline + (ceiling - baseline) * hill(p, exponent, half)


def bounded_tanh(p, baseline, ceiling, gamma, scale):
    return baseline + (ceiling - baseline) * log_tanh(p, gamma, scale)


HILL_BOUNDS = ([0.3, 0.95, 1, 0.05], [0, 0.5, 0.05, 1e-4], [0.9, 1.5, 8, 5])
TANH_BOUNDS = ([0.3, 0.95, 1, 0.05], [0, 0.5, 0.01, 1e-4], [0.9, 1.5, 30, 5])


def weighted_fit(function, p, y, errors, bounds):
    return curve_fit(
        function, p, y, p0=bounds[0], bounds=bounds[1:], sigma=errors, maxfev=40000
    )[0]


def best_unweighted(function, x, y, extra, starts):
    best = None
    for shape in starts:
        for scale in (0.003, 0.015, 0.05, 0.2):
            try:
                q, _ = curve_fit(
                    function, x, y, p0=[shape, scale] + extra[0],
                    bounds=([0.01, 1e-5] + extra[1], [30, 5] + extra[2]),
                    maxfev=40000,
                )
            except (RuntimeError, ValueError):
                continue
            rss = np.sum((y - function(x, *q)) ** 2)
            if best is None or rss < best[0]:
                best = (rss, q)
    if best is None:
        raise RuntimeError("All descriptive fits failed")
    return best


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent / "results/coupling_coherence_results.json")
    args = parser.parse_args()
    archive = json.loads(args.data.read_text())
    if "rows" in archive:
        data = np.asarray(archive["rows"], dtype=float)
    else:
        data = np.asarray([[r["coupling"], r["repetition"], r["final"]["C"]]
                           for r in archive["results"]], dtype=float)
    p = np.unique(data[:, 0])
    groups = [data[data[:, 0] == level, 2] for level in p]
    means = np.asarray([a.mean() for a in groups])
    std = np.asarray([a.std() for a in groups])
    se = std / np.sqrt([len(a) for a in groups])
    print("Retrospective audit; no prediction counts or ledger verdicts change.")
    print("Input: %d archived rows, %d sharing levels" % (len(data), len(p)))
    print("Zero-sharing mean: %.6f" % means[0])
    qh = weighted_fit(hill, p, means, std,
                      ([1, 0.02], [0.01, 1e-4], [10, 1]))
    qt = weighted_fit(log_tanh, p, means, std,
                      ([2, 0.02], [0.01, 1e-4], [20, 1]))
    rh, rt = means - hill(p, *qh), means - log_tanh(p, *qt)
    print("Published weighted fit: Hill k=%.6f half=%.8f; tanh gamma=%.6f scale=%.8f"
          % (*qh, *qt))
    print("Published unweighted RSS score, tanh minus Hill: %.6f"
          % (len(p) * np.log((rt @ rt) / (rh @ rh))))
    print("Zero-sharing contribution to Hill RSS: %.6f" % (rh[0] ** 2 / (rh @ rh)))
    h = weighted_fit(bounded_hill, p, means, se, HILL_BOUNDS)
    t = weighted_fit(bounded_tanh, p, means, se, TANH_BOUNDS)
    rh, rt = means - bounded_hill(p, *h), means - bounded_tanh(p, *t)
    print("Free endpoints, weighted Hill (baseline, ceiling, k, half):", np.round(h, 8))
    print("Free endpoints, weighted tanh (baseline, ceiling, gamma, scale):", np.round(t, 8))
    print("Unweighted RSS score at weighted fits, tanh minus Hill: %.6f"
          % (len(p) * np.log((rt @ rt) / (rh @ rh))))
    print("Fixed-SE Gaussian residual criterion, tanh minus Hill: %.6f"
          % (np.sum((rt / se) ** 2) - np.sum((rh / se) ** 2)))
    print("Note: the last criterion omits cross-level covariance and uncertainty in SE estimates.")
    slopes = np.diff(means) / np.diff(p)
    first = int(slopes.argmax())
    print("Largest sampled slope %.6f, interval %.6f to %.6f"
          % (slopes[first], p[first], p[first + 1]))

    rng = np.random.default_rng(20261223)
    within = []
    for _ in range(1000):
        y = np.asarray([rng.choice(a, len(a)).mean() for a in groups])
        within.append(weighted_fit(bounded_hill, p, y, se, HILL_BOUNDS)[2])
    print("Within-level bootstrap k, 1000 resamples, percentile interval:",
          np.round(np.percentile(within, [2.5, 97.5]), 8))

    # Reconstruct exactly the archived run_suite seed formula from saved p and rep.
    seeds = np.asarray([int(level * 10000) + int(rep) * 100 + 42
                        for level, rep in data[:, :2]])
    counts = Counter(seeds)
    print("Distinct seed values: %d of %d rows; maximum reuse: %d"
          % (len(counts), len(data), max(counts.values())))
    print("Seed 142 occurrences:", [(float(level), int(rep))
          for level, rep, seed in zip(data[:, 0], data[:, 1], seeds) if seed == 142])
    unique = np.unique(seeds)
    seed_index = np.searchsorted(unique, seeds)
    level_index = np.searchsorted(p, data[:, 0])
    block = []
    for _ in range(1000):
        # Reuse a cluster's multiplicity at every level where its seed occurs.
        weights = rng.multinomial(len(unique), np.full(len(unique), 1 / len(unique)))[seed_index]
        denominator = np.bincount(level_index, weights=weights, minlength=len(p))
        if (denominator == 0).any():
            continue
        y = np.bincount(level_index, weights=weights * data[:, 2], minlength=len(p)) / denominator
        block.append(weighted_fit(bounded_hill, p, y, se, HILL_BOUNDS)[2])
    print("Exploratory shared-seed bootstrap k, %d completed resamples, percentile interval:" % len(block),
          np.round(np.percentile(block, [2.5, 97.5]), 8))
    print("This is a sensitivity check, not a calibrated replacement confidence interval.")

    models = {
        "fixed zero baseline, ceiling 1": (lambda f: f, [], [], []),
        "free baseline, ceiling 1": (
            lambda f: lambda x, a, b, c0: c0 + (1 - c0) * f(x, a, b),
            [0.33], [0], [0.9]),
        "free baseline and ceiling": (
            lambda f: lambda x, a, b, c0, cm: c0 + (cm - c0) * f(x, a, b),
            [0.33, 0.95], [0, 0.5], [0.9, 1.5]),
    }
    print("PR #42 reproduction: unweighted independent-residual AIC convention; descriptive only.")
    for unit, (x, y) in {"45 means": (p, means), "900 rows": (data[:, 0], data[:, 2])}.items():
        for label, (wrap, starts, low, high) in models.items():
            hh = best_unweighted(wrap(hill), x, y, (starts, low, high), (0.6, 1, 1.5))
            tt = best_unweighted(wrap(log_tanh), x, y, (starts, low, high), (0.3, 0.6, 2))
            # Both families use the same number of fitted parameters here.
            delta = len(y) * np.log(tt[0] / hh[0])
            print("%-8s | %-32s | Hill k=%.6f | tanh-Hill=%+.6f"
                  % (unit, label, hh[1][0], delta))


if __name__ == "__main__":
    main()
