#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""compute_humidity.py — downscaled warm-period (May-Sep) RH and VPD fields.

RH: IDW-4 of ERA5 nodes (relative_humidity_2m_mean). T: same downscaling as
compute_fields (ERA5-Land IDW + elevation + radiation-modulated aspect + b).
VPD (Tetens): es = 0.6108*exp(17.27 T/(T+237.3)) kPa; VPD = es*(1-RH/100).
Outputs per agricultural cell: per-year RH mean, VPD mean (May-Sep), and
July means (grain filling); saved to humidity_fields.npz.
"""
import numpy as np, pandas as pd, os, glob
from scipy import sparse

L = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCR = os.path.join(L, 'scripts')
LAM = 0.006
A_ASP = 4.0
B_CAL = -0.334
EL_LATS = [55.10, 55.25, 55.40, 55.55, 55.70]
EL_LONS = [48.90, 49.05, 49.20, 49.35, 49.50, 49.65, 49.80, 49.95, 50.10]
ER_NODES = [(55.3359, 49.1576), (55.4542, 49.0827), (55.6232, 49.0827),
            (55.2852, 49.3325), (55.4542, 49.3325), (55.6232, 49.3325),
            (55.2852, 49.5823), (55.4542, 49.5823), (55.5894, 49.5823),
            (55.3528, 49.8570), (55.4373, 49.8321), (55.5725, 49.8071)]
DATES = pd.date_range('1991-01-01', '2025-12-31')
YEARS = list(range(1991, 2026))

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

def read_om(path, ncols):
    return pd.read_csv(path, skiprows=3).iloc[:, 1:1 + ncols]

def main():
    Z = np.load(f'{SCR}/grid_static.npz')
    agri = Z['mask_agri']
    lat2d, lon2d = Z['lat2d'], Z['lon2d']
    dem, zsm, asp_f = Z['dem'], Z['zsmooth'], Z['asp_f']
    clat, clon = lat2d[agri], lon2d[agri]
    d_elev = -LAM * (dem[agri] - zsm[agri])
    asp = asp_f[agri]
    n = agri.sum()

    # --- nodes ---
    el_tmean = np.zeros((45, len(DATES)), 'float32')
    for i, la in enumerate(EL_LATS):
        for j, lo in enumerate(EL_LONS):
            el_tmean[i * 9 + j] = read_om(f'{L}/era5land/era5land_{la:.2f}_{lo:.2f}.csv', 1).iloc[:, 0].values
    rh = np.zeros((12, len(DATES)), 'float32')
    for k, (la, lo) in enumerate(ER_NODES):
        cands = [f for f in glob.glob(f'{L}/humidity/era5_rh_{la}_*.csv')
                 if abs(float(f.split('_')[-1][:-4]) - lo) < 1e-4]
        rh[k] = read_om(sorted(cands)[0], 1).iloc[:, 0].values
    er_swr = np.zeros((12, len(DATES)), 'float32')
    for k, (la, lo) in enumerate(ER_NODES):
        cands = [f for f in glob.glob(f'{L}/archive_1991_2025/era5_{la}_*.csv')
                 if abs(float(f.split('_')[-1][:-4]) - lo) < 1e-4]
        er_swr[k] = read_om(sorted(cands)[0], 4).iloc[:, 2].values

    swr_mean = np.nanmean(er_swr, axis=0)
    doy = DATES.dayofyear.values
    clear = np.zeros(366)
    for d in range(1, 367):
        m = (doy == d) & (DATES.year <= 2020)
        clear[d - 1] = np.nanmax(swr_mean[m])
    f_rad = np.clip(swr_mean / clear[doy - 1], 0.05, 1.0)

    W_el = idw_weights(clat, clon, [(la, lo) for la in EL_LATS for lo in EL_LONS])
    W_er = idw_weights(clat, clon, ER_NODES)

    ny = len(YEARS)
    RH = np.zeros((ny, n), 'float32')      # May-Sep mean RH, %
    VPD = np.zeros((ny, n), 'float32')     # May-Sep mean VPD, hPa
    RHj = np.zeros((ny, n), 'float32')     # July mean RH
    VPDj = np.zeros((ny, n), 'float32')    # July mean VPD
    months = DATES.month.values
    for yi, yr in enumerate(YEARS):
        m = np.asarray(DATES.year == yr)
        idx = np.where(m)[0]
        T = np.zeros((len(idx), n), 'float32')
        R = np.zeros((len(idx), n), 'float32')
        for di, d in enumerate(idx):
            T[di] = W_el @ el_tmean[:, d] + d_elev + f_rad[d] * A_ASP * asp + B_CAL
            R[di] = W_er @ rh[:, d]
        warm = months[idx] >= 5
        july = months[idx] == 7
        rhw = R[warm]; tw = T[warm]
        RH[yi] = rhw.mean(0)
        es = 0.6108 * np.exp(17.27 * tw / (tw + 237.3)) * 10.0  # hPa
        VPD[yi] = (es * (1.0 - rhw / 100.0)).mean(0)
        RHj[yi] = R[july].mean(0)
        esj = 0.6108 * np.exp(17.27 * T[july] / (T[july] + 237.3)) * 10.0
        VPDj[yi] = (esj * (1.0 - R[july] / 100.0)).mean(0)
        print(yr, 'done', flush=True)

    np.savez_compressed(f'{SCR}/humidity_fields.npz',
                        RH=RH, VPD=VPD, RH_july=RHj, VPD_july=VPDj)
    print('saved humidity_fields.npz')

if __name__ == '__main__':
    main()
