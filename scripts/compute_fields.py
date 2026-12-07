#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
compute_fields.py — downscaled daily temperature fields and agroclimatic
statistics for Laishevsky district, 1991–2025.

Model: T(cell, day) = IDW_k4(ERA5-Land nodes) + dT_elev + f_rad(day)*A*asp + b
  dT_elev = -lambda*(z - z_smooth),  lambda = 0.6 C/100 m, sigma_smooth = 4 km
  asp     = sin(slope)*cos(aspect-180 deg)  (south-facing positive)
  f_rad   = SWR_mean_nodes(day)/SWR_clear(doy), clipped to [0.05, 1.0]
  SWR_clear(doy) = envelope (max over 1991-2020 of district-mean SWR for that DOY)
  b = calibration bias, A = 4 C, c_pool for TPI cold pooling on Tmin
Outputs per agricultural cell (WorldCover 30/40 inside OSM boundary):
  per-year SAT, GDD10, veg start/end, frost days, GTC; 1991-2020 norms.
"""
import numpy as np, pandas as pd, os, json
import rasterio
from rasterio.warp import reproject, Resampling
from scipy import sparse
from scipy.ndimage import uniform_filter, gaussian_filter
from scipy.signal import convolve2d
from pyproj import Transformer
from rasterio.features import geometry_mask
from rasterio import Affine
import geopandas as gpd

L = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # laishevo/
SCR = os.path.join(L, 'scripts')
RES = 250.0
LAM = 0.006          # C per m  (0.6 C / 100 m)
A_ASP = 4.0          # C amplitude of aspect correction at sin(slope)=1
C_POOL = 0.5         # C per sigma(TPI) cold pooling on Tmin
B_CAL = -0.334        # calibration bias (recalibrated in ablation.py)

YEARS = list(range(1991, 2026))
DATES = pd.date_range('1991-01-01', '2025-12-31')

EL_LATS = [55.10, 55.25, 55.40, 55.55, 55.70]
EL_LONS = [48.90, 49.05, 49.20, 49.35, 49.50, 49.65, 49.80, 49.95, 50.10]
ER_NODES = [(55.3359, 49.1576), (55.4542, 49.0827), (55.6232, 49.0827),
            (55.2852, 49.3325), (55.4542, 49.3325), (55.6232, 49.3325),
            (55.2852, 49.5823), (55.4542, 49.5823), (55.5894, 49.5823),
            (55.3528, 49.8570), (55.4373, 49.8321), (55.5725, 49.8071)]


def read_om_csv(path, ncols):
    """Open-Meteo CSV with 4-line preamble."""
    return pd.read_csv(path, skiprows=3).iloc[:, 1:1 + ncols]


def load_nodes():
    el_tmean = np.full((45, len(DATES)), np.nan, 'float32')
    el_tmin = np.full((45, len(DATES)), np.nan, 'float32')
    for i, la in enumerate(EL_LATS):
        for j, lo in enumerate(EL_LONS):
            k = i * 9 + j
            d = read_om_csv(f'{L}/era5land/era5land_{la:.2f}_{lo:.2f}.csv', 2)
            el_tmean[k] = d.iloc[:, 0].values
            el_tmin[k] = d.iloc[:, 1].values
    er_tmean = np.full((12, len(DATES)), np.nan, 'float32')
    er_tmin = np.full((12, len(DATES)), np.nan, 'float32')
    er_swr = np.full((12, len(DATES)), np.nan, 'float32')
    er_p = np.full((12, len(DATES)), np.nan, 'float32')
    import glob as _glob
    for k, (la, lo) in enumerate(ER_NODES):
        pat = f'{L}/archive_1991_2025/era5_{la}_*.csv'
        cands = [f for f in _glob.glob(pat) if abs(float(f.split('_')[-1][:-4]) - lo) < 1e-4]
        d = read_om_csv(sorted(cands)[0], 4)
        er_tmean[k] = d.iloc[:, 0].values
        er_tmin[k] = d.iloc[:, 1].values
        er_swr[k] = d.iloc[:, 2].values
        er_p[k] = d.iloc[:, 3].values
    return el_tmean, el_tmin, er_tmean, er_tmin, er_swr, er_p


def idw_weights(clat, clon, nodes, k=4):
    nl = np.asarray(nodes)
    dy = (clat[:, None] - nl[None, :, 0]) * 111.0
    dx = (clon[:, None] - nl[None, :, 1]) * 111.0 * np.cos(np.radians(55.45))
    dist = np.hypot(dx, dy)
    idx = np.argsort(dist, axis=1)[:, :k]
    d = np.take_along_axis(dist, idx, 1)
    w = 1.0 / d ** 2
    w /= w.sum(1, keepdims=True)
    return sparse.csr_matrix(
        (w.ravel(), (np.repeat(np.arange(len(clat)), k), idx.ravel())),
        shape=(len(clat), len(nodes)))


def main():
    Z = np.load(f'{SCR}/grid_static.npz')
    agri = Z['mask_agri']
    lat2d, lon2d = Z['lat2d'], Z['lon2d']
    dem, zsm, asp_f, tpi = Z['dem'], Z['zsmooth'], Z['asp_f'], Z['tpi']
    cells = np.argwhere(agri)
    n = len(cells)
    clat, clon = lat2d[agri], lon2d[agri]
    d_elev = -LAM * (dem[agri] - zsm[agri])
    asp = asp_f[agri]
    tpi_z = (tpi[agri] - tpi[agri].mean()) / tpi[agri].std()

    el_tmean, el_tmin, er_tmean, er_tmin, er_swr, er_p = load_nodes()

    # --- f_rad from district-mean SWR envelope (1991-2020 climatology) ---
    swr_mean = np.nanmean(er_swr, axis=0)
    doy = DATES.dayofyear.values
    clear = np.zeros(366)
    for d in range(1, 367):
        m = (doy == d) & (DATES.year <= 2020)
        clear[d - 1] = np.nanmax(swr_mean[m])
    f_rad = np.clip(swr_mean / clear[doy - 1], 0.05, 1.0)

    W_el = idw_weights(clat, clon, [(la, lo) for la in EL_LATS for lo in EL_LONS])
    W_er = idw_weights(clat, clon, ER_NODES)

    ny, nd = len(YEARS), len(DATES)
    SAT = np.zeros((ny, n), 'float32')
    GDD10 = np.zeros((ny, n), 'float32')
    GTC = np.zeros((ny, n), 'float32')
    VSTART = np.zeros((ny, n), 'int16')
    VEND = np.zeros((ny, n), 'int16')
    FROST = np.zeros((ny, n), 'int16')
    tdist = np.zeros(nd, 'float32')   # district-mean daily T (for MC)

    idx = 0
    for yi, yr in enumerate(YEARS):
        m = DATES.year == yr
        ndy = int(m.sum())
        T = np.zeros((ndy, n), 'float32')
        Tn = np.zeros((ndy, n), 'float32')
        P = np.zeros((ndy, n), 'float32')
        for di, d in enumerate(np.where(m)[0]):
            T[di] = W_el @ el_tmean[:, d] + d_elev + f_rad[d] * A_ASP * asp + B_CAL
            Tn[di] = W_el @ el_tmin[:, d] + d_elev - C_POOL * tpi_z + B_CAL
            P[di] = W_er @ er_p[:, d]
        tdist[m] = T.mean(axis=1)
        # rolling 5-day mean for vegetation period
        csum = np.vstack([np.zeros((1, n)), np.cumsum(T, axis=0)])
        rm = (csum[5:] - csum[:-5]) / 5.0
        warm = rm > 10.0
        any_w = warm.any(axis=0)
        ws = np.where(any_w, np.argmax(warm, axis=0), -1)
        we = np.where(any_w, ndy - 1 - np.argmax(warm[::-1], axis=0), -1)
        VSTART[yi] = np.where(ws >= 0, ws + 3, -1)   # centre of 5-d window
        VEND[yi] = np.where(we >= 0, we + 3, -1)
        SAT[yi] = np.where(T > 10, T, 0).sum(0)
        GDD10[yi] = np.where(T > 10, T - 10, 0).sum(0)
        # frost: days with Tmin <= -1 C in [vstart, vstart+45]
        fr = np.zeros(n, 'int16')
        for k in range(46):
            day_idx = ws + k
            valid = (day_idx >= 0) & (day_idx < ndy) & (ws >= 0)
            hit = np.zeros(n, bool)
            hit[valid] = Tn[day_idx[valid], np.where(valid)[0]] <= -1.0
            fr += hit.astype('int16')
        FROST[yi] = np.where(ws >= 0, fr, -1)
        m59 = (DATES[m].month >= 5) & (DATES[m].month <= 9)
        sat_safe = np.where(SAT[yi] > 0, SAT[yi], np.nan)
        GTC[yi] = 10.0 * P[m59].sum(0) / sat_safe
        print(yr, 'done', flush=True)

    np.savez_compressed(f'{SCR}/fields_1991_2025.npz',
        SAT=SAT, GDD10=GDD10, GTC=GTC, VSTART=VSTART, VEND=VEND, FROST=FROST,
        tdist=tdist, f_rad=f_rad, dates=str(DATES[0].date()) + '..' + str(DATES[-1].date()))
    print('saved fields_1991_2025.npz')


if __name__ == '__main__':
    main()
