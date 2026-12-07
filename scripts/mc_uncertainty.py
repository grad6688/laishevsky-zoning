#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
mc_uncertainty.py — error propagation for downscaled SAT/GDD10.

Uses the REAL district-mean daily temperature profile (1991-2020, from
fields_1991_2025.npz: tdist) rather than an idealised seasonal cycle, so that
the fraction of days hovering near the 10 C threshold is realistic.

Experiments (N = 20000):
  E1  AR(1) daily errors, rho = 0.7, sigma from MAE 0.5 C (sigma = MAE*sqrt(pi/2))
  E2  E1 + year-to-year calibration-bias uncertainty (SD 0.25 C)
  E3  systematic shifts of +0.15 / +0.25 / +0.40 C (threshold-crossing effects)
  E4  white-noise baseline (rho = 0) for contrast
Outputs: JSON with SD and 95% intervals of seasonal-sum error (C-day), plus
sensitivity of warm-zone area to lambda / A / b.
"""
import numpy as np, json, os

SCR = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(42)
N = 20000


def sat_of(t):
    return np.where(t > 10, t, 0).sum()


def gdd_of(t):
    return np.where(t > 10, t - 10, 0).sum()


def ar1_errors(n_days, sigma, rho, shape):
    e = np.zeros(shape)
    innov = rng.standard_normal(shape) * sigma * np.sqrt(1 - rho ** 2)
    e[0] = rng.standard_normal(shape[1]) * sigma
    for d in range(1, n_days):
        e[d] = rho * e[d - 1] + innov[d]
    return e


def main():
    F = np.load(f'{SCR}/fields_1991_2025.npz')
    tdist = F['tdist']  # 1991-2025 district-mean daily T
    import pandas as pd
    dates = pd.date_range('1991-01-01', '2025-12-31')
    base_years = range(1991, 2021)

    # seasonal segments: Apr 1 - Oct 31 per year (covers veg period + margins)
    segs = []
    for yr in base_years:
        m = (dates.year == yr) & (dates.month >= 4) & (dates.month <= 10)
        segs.append(tdist[np.asarray(m)])
    ndays = min(len(s) for s in segs)
    T = np.array([s[:ndays] for s in segs])           # (30, ndays)
    Tm = T.mean(0)                                     # mean seasonal profile

    MAE = 0.5
    sigma = MAE * np.sqrt(np.pi / 2)

    out = {}
    # E1: AR(1)
    e = ar1_errors(ndays, sigma, 0.7, (ndays, N))
    dSAT = np.where(Tm[:, None] + e > 10, Tm[:, None] + e, 0).sum(0) - sat_of(Tm)
    out['E1_AR1_rho0.7'] = {'SD': float(dSAT.std()),
                            'p95_lo': float(np.percentile(dSAT, 2.5)),
                            'p95_hi': float(np.percentile(dSAT, 97.5))}
    # E2: + bias drift SD 0.25 per season
    b = rng.standard_normal(N) * 0.25
    dSAT2 = np.where(Tm[:, None] + e + b[None, :] > 10,
                     Tm[:, None] + e + b[None, :], 0).sum(0) - sat_of(Tm)
    out['E2_AR1_plus_biasSD0.25'] = {'SD': float(dSAT2.std()),
                                     'p95_lo': float(np.percentile(dSAT2, 2.5)),
                                     'p95_hi': float(np.percentile(dSAT2, 97.5))}
    # E3: systematic shifts
    out['E3_shifts'] = {}
    for sh in [0.15, 0.25, 0.40]:
        tsh = Tm + sh
        d = sat_of(tsh) - sat_of(Tm)
        out['E3_shifts'][f'+{sh}C'] = {'dSAT': float(d),
                                       'pct_of_mean': float(100 * d / sat_of(Tm))}
    # E4: white noise
    e4 = rng.standard_normal((ndays, N)) * sigma
    d4 = np.where(Tm[:, None] + e4 > 10, Tm[:, None] + e4, 0).sum(0) - sat_of(Tm)
    out['E4_white_noise'] = {'SD': float(d4.std()),
                             'p95_lo': float(np.percentile(d4, 2.5)),
                             'p95_hi': float(np.percentile(d4, 97.5))}
    out['sat_mean_profile'] = float(sat_of(Tm))
    out['gdd10_mean_profile'] = float(gdd_of(Tm))

    with open(f'{SCR}/mc_results.json', 'w') as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
