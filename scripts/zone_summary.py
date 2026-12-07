#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zone_summary.py — probabilistic zoning + summary statistics from fields."""
import numpy as np, pandas as pd, json, os

SCR = os.path.dirname(os.path.abspath(__file__))
Z = np.load(f'{SCR}/grid_static.npz')
F = np.load(f'{SCR}/fields_1991_2025.npz')
S = np.load(f'{SCR}/soil_ph.npz')
agri, slope, inb = Z['mask_agri'], Z['slope'], Z['inb']
asp_f = Z['asp_f']
SAT, GDD10, GTC, FROST = F['SAT'], F['GDD10'], F['GTC'], F['FROST']
norm = slice(0, 30); modern = slice(30, 35)
sat_n, gtc_n, frost_n = SAT[norm], GTC[norm], FROST[norm]
sn = sat_n.mean(0)
gtc_mean = np.nanmean(gtc_n, 0)
mm = np.isfinite(gtc_mean)
km2 = 0.0625

joint = ((sat_n >= 2400) & (gtc_n >= 0.8) & (frost_n <= 1)).mean(0)
wheat = ((sat_n >= 1800) & (gtc_n >= 0.6) & (frost_n <= 2)).mean(0)
sl = slope[agri]
zones = np.zeros(agri.sum(), int)
zones[joint >= 0.5] = 1
zones[(joint >= 0.3) & (joint < 0.5)] = 2
zones[joint < 0.3] = 3
zones[sl >= 3] = 4
areas = {int(z): round(float((zones == z).sum() * km2), 1) for z in [1, 2, 3, 4]}

summary = {
 'district_km2': round(float(inb.sum() * km2), 1),
 'agri_km2_wc': round(float(agri.sum() * km2), 1),
 'sat_norm_mean': float(sat_n.mean()),
 'sat_norm_p5': float(np.percentile(sn, 5)),
 'sat_norm_p95': float(np.percentile(sn, 95)),
 'sat_modern_mean': float(SAT[modern].mean()),
 'gdd10_norm_mean': float(GDD10[norm].mean()),
 'gdd10_modern_mean': float(GDD10[modern].mean()),
 'spatial_sd': float(sn.std()),
 'interannual_sd': float(sat_n.std(0).mean()),
 'ratio_spatial_to_interannual': float(sn.std() / sat_n.std(0).mean()),
 'sat_trend_per_decade': float(np.polyfit(np.arange(1991, 2026), SAT.mean(1), 1)[0] * 10),
 'gtc_norm_mean': float(np.nanmean(gtc_n)),
 'gtc_dry_year_share': float((gtc_n < 0.8).mean()),
 'corr_sat_gtc': float(np.corrcoef(sn[mm], gtc_mean[mm])[0, 1]),
 'corr_joint_slope': float(np.corrcoef(joint, sl)[0, 1]),
 'corr_sat_asp': float(np.corrcoef(sn, asp_f[agri])[0, 1]),
 'p_heat_moist_mean': float(joint.mean()),
 'p_wheat_mean': float(wheat.mean()),
 'frost_prob_mean': float((frost_n > 0).mean()),
 'zone_areas_km2': areas,
}
json.dump(summary, open(f'{SCR}/summary_results.json', 'w'), indent=1)
print(json.dumps(summary, indent=1))
