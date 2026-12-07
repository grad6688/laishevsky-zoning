#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""figures.py — article figures (PNG, 300 dpi)."""
import numpy as np, pandas as pd, json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
import geopandas as gpd

L = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCR = os.path.join(L, 'scripts')
OUT = os.path.join(L, 'figures_en')
os.makedirs(OUT, exist_ok=True)

Z = np.load(f'{SCR}/grid_static.npz')
F = np.load(f'{SCR}/fields_1991_2025.npz')
S = np.load(f'{SCR}/soil_ph.npz')
SUM = json.load(open(f'{SCR}/summary_results.json'))
ABL = json.load(open(f'{SCR}/ablation_results.json'))
MC = json.load(open(f'{SCR}/mc_results.json'))

agri, inb = Z['mask_agri'], Z['inb']
wc, dem, slope = Z['wc250'], Z['dem'], Z['slope']
lon2d = Z['lon2d']; lat2d = Z['lat2d']
rows, cols = agri.shape

bnd = gpd.read_file(f'{L}/граница_Лаишевского_района.geojson').to_crs('EPSG:4326')
def draw_boundary(ax, lw=1.0):
    bnd.boundary.plot(ax=ax, color='k', linewidth=lw)
    ax.set_aspect(1.0 / np.cos(np.radians(55.45)))   # square km on screen

extent = [lon2d.min(), lon2d.max(), lat2d.min(), lat2d.max()]

def panel(a, ax, cmap, vmin, vmax, label, mask=None, bad='white'):
    arr = np.ma.masked_where(~(mask if mask is not None else inb), a)
    cmap = plt.get_cmap(cmap).copy(); cmap.set_bad(bad)
    im = ax.imshow(arr, extent=extent, cmap=cmap, vmin=vmin, vmax=vmax, origin='upper', interpolation='nearest')
    ax.set_xlabel('Longitude, °E'); ax.set_ylabel('Latitude, °N')
    cb = plt.colorbar(im, ax=ax, shrink=0.85); cb.set_label(label)
    draw_boundary(ax)
    return im

# ---------- Fig 1: land cover (WorldCover) + stations ----------
fig, ax = plt.subplots(figsize=(7.2, 4.4))
wcshow = np.where(inb, wc, np.nan)
cmap = ListedColormap(['#006400', '#ffbb22', '#ffff4c', '#f096ff', '#b4b4b4',
                       '#ff0000', '#0032c8', '#0096a0'])
# WC classes present: 10,20?,30,40,50,60,80,90 — map to indices
codes = {10: 0, 20: 1, 30: 2, 40: 3, 50: 4, 60: 5, 80: 6, 90: 7}
wci = np.full(wcshow.shape, np.nan)
for k, v in codes.items():
    wci[wcshow == k] = v
im = ax.imshow(np.ma.masked_invalid(wci), extent=extent, cmap=cmap, origin='upper',
               interpolation='nearest', vmin=-0.5, vmax=7.5)
ax.set_xlabel('Longitude, °E'); ax.set_ylabel('Latitude, °N')
labs = ['Tree cover', 'Shrubland', 'Grassland', 'Cropland', 'Built-up', 'Bare', 'Water', 'Wetland']
handles = [Patch(color=cmap(i), label=labs[i]) for i in range(8)]
st = {'Agropark': (55.5277, 49.2637), 'UWKD (airport)': (55.606, 49.279)}
for name, (la, lo) in st.items():
    ax.plot(lo, la, '^', color='black', ms=8, mec='white')
    ax.annotate(name, (lo, la), textcoords='offset points', xytext=(6, 6), fontsize=9)
ax.legend(handles=handles, loc='lower right', fontsize=8, framealpha=0.9)
draw_boundary(ax)
fig.tight_layout(); fig.savefig(f'{OUT}/fig1_landcover.png', dpi=300); plt.close(fig)

# ---------- Fig 2: SAT norm 1991-2020 ----------
sat_n = F['SAT'][:30].mean(0)
fig, ax = plt.subplots(figsize=(7.0, 4.6))
arr = np.full(inb.shape, np.nan); arr[agri] = sat_n
panel(arr, ax, 'RdYlGn_r', 2250, 2520, 'SAT norm 1991–2020, °C·day')
fig.tight_layout(); fig.savefig(f'{OUT}/fig2_sat_norm.png', dpi=300); plt.close(fig)

# ---------- Fig 3: GTC + frost probability + RH norm ----------
gtc_n = np.nanmean(F['GTC'][:30], axis=0)
fr = (F['FROST'][:30] > 0).mean(0)
H = np.load(f'{SCR}/humidity_fields.npz')
rh_n = H['RH'][:30].mean(0)
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.5))
arr = np.full(inb.shape, np.nan); arr[agri] = gtc_n
panel(arr, axes[0], 'BrBG', 0.4, 1.8, 'GTC norm (Selyaninov)')
arr2 = np.full(inb.shape, np.nan); arr2[agri] = fr
panel(arr2, axes[1], 'cividis', 0, 0.8, 'Late-spring frost probability')
arr3 = np.full(inb.shape, np.nan); arr3[agri] = rh_n
panel(arr3, axes[2], 'YlGnBu', 72.5, 77.5, 'RH norm May-Sep, %')
fig.tight_layout(); fig.savefig(f'{OUT}/fig3_gtc_frost.png', dpi=300); plt.close(fig)

# ---------- Fig 4: SAT time series ----------
yrs = np.arange(1991, 2026)
sat_y = F['SAT'].mean(1)
fig, ax = plt.subplots(figsize=(7.2, 3.6))
ax.bar(yrs, sat_y, color=['#7fbf7f' if y <= 2020 else '#d95f02' for y in yrs])
k = np.polyfit(yrs, sat_y, 1)
ax.plot(yrs, np.polyval(k, yrs), 'k--', lw=1.5,
        label=f'trend +{k[0]*10:.0f} °C·day/decade')
ax.axhline(sat_y[:30].mean(), color='green', lw=1, ls=':', label='1991–2020 norm')
ax.set_xlabel('Year'); ax.set_ylabel('District-mean SAT, °C·day')
ax.legend(fontsize=9); ax.set_xlim(1990.3, 2025.7)
fig.tight_layout(); fig.savefig(f'{OUT}/fig4_sat_series.png', dpi=300); plt.close(fig)

# ---------- Fig 5: probabilistic zones ----------
joint = ((F['SAT'][:30] >= 2400) & (F['GTC'][:30] >= 0.8) & (F['FROST'][:30] <= 1)).mean(0)
cells = np.argwhere(agri)
z = np.zeros(len(cells), int)
z[joint >= 0.5] = 0                     # stable warm
z[(joint >= 0.3) & (joint < 0.5)] = 1  # transitional
z[joint < 0.3] = 2                     # marginal
z[slope[agri] >= 3] = 3                # erosion-risk overlay
zz = np.full(inb.shape, np.nan)
zz[agri] = z
fig, ax = plt.subplots(figsize=(7.0, 4.6))
zcmap = ListedColormap(['#1a9850', '#fee08b', '#f46d43', '#7f7f7f'])
zlab = ['Stable warm (P ≥ 0.5) — 71.3 km²', 'Transitional (0.3–0.5) — 770.0 km²',
        'Marginal (< 0.3) — 94.6 km²', 'Erosion-risk slopes (≥ 3°) — 20.5 km²']
im = ax.imshow(np.ma.masked_invalid(zz), extent=extent, cmap=zcmap, origin='upper',
               vmin=-0.5, vmax=3.5, interpolation='nearest')
ax.set_xlabel('Longitude, °E'); ax.set_ylabel('Latitude, °N')
handles = [Patch(color=zcmap(i), label=zlab[i]) for i in range(4)]
ax.legend(handles=handles, loc='lower right', fontsize=8.5, framealpha=0.9)
draw_boundary(ax)
fig.tight_layout(); fig.savefig(f'{OUT}/fig5_zones.png', dpi=300); plt.close(fig)

# ---------- Fig 6: MC uncertainty ----------
fig, ax = plt.subplots(figsize=(7.0, 3.4))
rng = np.random.default_rng(1)
sigma = 0.5 * np.sqrt(np.pi / 2)
nd = 214
tm = None
# reconstruct mean profile from tdist
dates = pd.date_range('1991-01-01', '2025-12-31')
segs = [F['tdist'][np.asarray((dates.year == y) & (dates.month >= 4) & (dates.month <= 10))][:214]
        for y in range(1991, 2021)]
tm = np.array(segs).mean(0)
e = np.zeros((nd, 20000), 'float32')
inn = rng.standard_normal((nd, 20000)) * sigma * np.sqrt(1 - 0.7**2)
e[0] = rng.standard_normal(20000) * sigma
for d in range(1, nd):
    e[d] = 0.7 * e[d - 1] + inn[d]
d1 = np.where(tm[:, None] + e > 10, tm[:, None] + e, 0).sum(0) - np.where(tm > 10, tm, 0).sum()
b = rng.standard_normal(20000) * 0.25
d2 = np.where(tm[:, None] + e + b[None, :] > 10, tm[:, None] + e + b[None, :], 0).sum(0) - np.where(tm > 10, tm, 0).sum()
ax.hist(d1, bins=120, density=True, alpha=0.6, label='AR(1) ρ=0.7 (SD %.0f)' % d1.std())
ax.hist(d2, bins=120, density=True, alpha=0.6, label='+ bias drift SD 0.25 (SD %.0f)' % d2.std())
ax.set_xlabel('Seasonal SAT error, °C·day'); ax.set_ylabel('Density')
ax.legend(fontsize=9)
fig.tight_layout(); fig.savefig(f'{OUT}/fig6_mc.png', dpi=300); plt.close(fig)

print('figures saved to', OUT)
for f in sorted(os.listdir(OUT)):
    print(' ', f)
