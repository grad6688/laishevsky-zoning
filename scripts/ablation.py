#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ablation.py — multi-stage model ablation and calibration at weather stations.

Stages (same daily series, same stations):
  V0  nearest ERA5 node (0.25 deg), raw
  V1  IDW-4 ERA5-Land nodes (0.1 deg), raw
  V2  V1 + elevation lapse correction (lambda = 0.6 C/100 m vs 4-km smoothed DEM)
  V3  V2 + static aspect correction (A = 4 C, sin(slope)*cos(aspect-180))
  V4  V2 + radiation-modulated aspect (A * f_rad(day)), f_rad from ERA5 SWR — full model
Stations: Agropark (55.5277 N, 49.2637 E, z=70 m), UWKD airport (55.606 N,
49.279 E, z=126 m), Kukmor 27595 (2026, SYNOP). Obs periods: May-Sep 2026,
UWKD May-Sep 2020-2025 (Iowa State ASOS archive).
Calibration: b (additive bias of V4) fitted on Agropark May-Sep 2026.
"""
import numpy as np, pandas as pd, os, json
import rasterio
from scipy import sparse
from scipy.spatial import cKDTree

L = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCR = os.path.join(L, 'scripts')
LAM = 0.006
A_ASP = 4.0

EL_LATS = [55.10, 55.25, 55.40, 55.55, 55.70]
EL_LONS = [48.90, 49.05, 49.20, 49.35, 49.50, 49.65, 49.80, 49.95, 50.10]
ER_NODES = [(55.3359, 49.1576), (55.4542, 49.0827), (55.6232, 49.0827),
            (55.2852, 49.3325), (55.4542, 49.3325), (55.6232, 49.3325),
            (55.2852, 49.5823), (55.4542, 49.5823), (55.5894, 49.5823),
            (55.3528, 49.8570), (55.4373, 49.8321), (55.5725, 49.8071)]

STATIONS = {
    'Agropark': {'lat': 55.5277, 'lon': 49.2637, 'z': 70.0,
                 'obs': f'{SCR}/obs_agropark_2026_clean.csv',
                 'cols': ('date', 't_station'), 'years': [2026], 'months': (5, 9)},
    'UWKD_2026': {'lat': 55.606, 'lon': 49.279, 'z': 126.0,
                  'obs': f'{L}/UWKD_rp5_суточные_2026.csv',
                  'cols': ('date', 'metar_t'), 'years': [2026], 'months': (5, 9)},
    'UWKD_2020_25': {'lat': 55.606, 'lon': 49.279, 'z': 126.0,
                     'obs': f'{L}/archive_1991_2025/UWKD_daily_2020_2025.csv',
                     'cols': ('date', 'tmean'), 'years': list(range(2020, 2026)),
                     'months': (5, 9)},
    'Kukmor_27595': {'lat': 55.74, 'lon': 49.204, 'z': 160.0,
                     'obs': f'{L}/archive_1991_2025/Kukmor27595_daily_2026.csv',
                     'cols': ('date', 'tmean'), 'years': [2026], 'months': (5, 9)},
}


def idw4(lat, lon, nodes):
    nl = np.asarray(nodes)
    dy = (nl[:, 0] - lat) * 111.0
    dx = (nl[:, 1] - lon) * 111.0 * np.cos(np.radians(55.45))
    d = np.hypot(dx, dy)
    i4 = np.argsort(d)[:4]
    w = 1.0 / d[i4] ** 2
    return i4, w / w.sum()


def load_2026(varcols, pattern, n):
    files = sorted(__import__('glob').glob(f'{L}/era5land/{pattern}'))
    out = {}
    dates = None
    for f in files:
        d = pd.read_csv(f, skiprows=3)
        if dates is None:
            dates = pd.to_datetime(d.iloc[:, 0])
        key = os.path.basename(f).replace(pattern.replace('*', ''), '').replace('.csv', '')
        out[key] = d.iloc[:, 1:1 + n].values.astype('float32')
    return dates, out


def station_static(lat, lon):
    """elevation correction vs 4-km smoothed DEM + aspect factor at station."""
    Z = np.load(f'{SCR}/grid_static.npz')
    dem, zsm, asp_f = Z['dem'], Z['zsmooth'], Z['asp_f']
    lat2d, lon2d = Z['lat2d'], Z['lon2d']
    i = np.argmin((lat2d - lat) ** 2 + (lon2d - lon) ** 2)
    r, c = np.unravel_index(i, lat2d.shape)
    return -LAM * (dem[r, c] - zsm[r, c]), asp_f[r, c], dem[r, c]


def load_archive():
    """1991-2025 node arrays (as in compute_fields.load_nodes)."""
    import pandas as pd
    dates = pd.date_range('1991-01-01', '2025-12-31')
    el_t = np.zeros((45, len(dates)), 'float32')
    el_tn = np.zeros((45, len(dates)), 'float32')
    for i, la in enumerate(EL_LATS):
        for j, lo in enumerate(EL_LONS):
            d = pd.read_csv(f'{L}/era5land/era5land_{la:.2f}_{lo:.2f}.csv', skiprows=3)
            k = i * 9 + j
            el_t[k] = d.iloc[:, 1].values
            el_tn[k] = d.iloc[:, 2].values
    er_t = np.zeros((12, len(dates)), 'float32')
    er_swr = np.zeros((12, len(dates)), 'float32')
    import glob as _glob
    for k, (la, lo) in enumerate(ER_NODES):
        cands = [f for f in _glob.glob(f'{L}/archive_1991_2025/era5_{la}_*.csv')
                 if abs(float(f.split('_')[-1][:-4]) - lo) < 1e-4]
        d = pd.read_csv(sorted(cands)[0], skiprows=3)
        er_t[k] = d.iloc[:, 1].values
        er_swr[k] = d.iloc[:, 3].values
    return dates, el_t, el_tn, er_t, er_swr


def frad_from_swr(swr_mean, doy):
    p90 = np.zeros(366)
    for d in range(1, 368):
        m = doy == d
        if m.any():
            p90[d - 1] = np.nanpercentile(swr_mean[m], 90)
    return np.clip(swr_mean / p90[doy - 1], 0.05, 1.0)


def station_series(lat, lon, dates, el_t, er_t, er_swr):
    """V0..V4 daily series at a station for 1991-2025."""
    i4e, w_e = idw4(lat, lon, [(la, lo) for la in EL_LATS for lo in EL_LONS])
    i4r, w_r = idw4(lat, lon, ER_NODES)
    d_elev, asp, zdem = station_static(lat, lon)
    nr = int(np.argmin([abs(n[0] - lat) + abs(n[1] - lon) for n in ER_NODES]))
    doy = pd.DatetimeIndex(dates).dayofyear.values
    f_rad = frad_from_swr(er_swr.mean(0), doy)
    out = pd.DataFrame({'date': dates})
    out['V0'] = er_t[nr]
    out['V1'] = w_e @ el_t[i4e]
    out['V2'] = out['V1'] + d_elev
    out['V3'] = out['V2'] + A_ASP * asp
    out['V4'] = out['V2'] + A_ASP * f_rad * asp
    return out, zdem


def metrics(m):
    res = {}
    for v in ['V0', 'V1', 'V2', 'V3', 'V4']:
        e = m[v] - m['t_obs']
        res[v] = {'n': int(len(m)), 'MAE': float(np.abs(e).mean()),
                  'RMSE': float(np.sqrt((e ** 2).mean())),
                  'bias': float(e.mean()),
                  'R2': float(np.corrcoef(m[v], m['t_obs'])[0, 1] ** 2)}
    return res


def main():
    dates, el_t, el_tn, er_t, er_swr = load_archive()
    doy = pd.DatetimeIndex(dates).dayofyear.values
    f_rad = frad_from_swr(er_swr.mean(0), doy)

    el_dates, el26 = load_2026(2, 'eland2026_*', 2)
    er_dates, er26 = load_2026(4, 'era52026_*', 4)
    # keys '55.10_48.90' etc.; build arrays in EL node order
    def el_arr(key_prefix=None):
        arr_t, arr_tn = [], []
        for la in EL_LATS:
            for lo in EL_LONS:
                k = f'{la:.2f}_{lo:.2f}'
                arr_t.append(el26[k][:, 0]); arr_tn.append(el26[k][:, 1])
        return np.array(arr_t), np.array(arr_tn)
    el_t26, el_tn26 = el_arr()

    def erget(idx):
        for k0, v in er26.items():
            la0, lo0 = k0.split('_')
            if abs(float(la0) - ER_NODES[idx][0]) < 1e-4 and abs(float(lo0) - ER_NODES[idx][1]) < 1e-4:
                return v
        raise KeyError(idx)
    er_t26 = np.array([erget(i)[:, 0] for i in range(12)])
    er_swr26 = np.array([erget(i)[:, 2] for i in range(12)])

    # f_rad for 2026: ratio of district-mean SWR to its per-DOY 90th percentile
    swr26 = er_swr26.mean(0)
    doy26 = pd.DatetimeIndex(pd.to_datetime(el_dates, format='mixed')).dayofyear.values
    p90 = np.zeros(366)
    for d in range(1, 368):
        m = doy26 == d
        if m.any():
            p90[d - 1] = np.nanpercentile(swr26[m], 90)
    f_rad26 = np.clip(swr26 / p90[doy26 - 1], 0.05, 1.0)

    results = {}
    for name, st in STATIONS.items():
        obs = pd.read_csv(st['obs'])
        obs.columns = ['date', 't_obs'] + list(obs.columns[2:])
        obs['date'] = pd.to_datetime(obs['date'])
        obs = obs[obs['date'].dt.month.between(*st['months'])]
        obs = obs[obs['date'].dt.year.isin(st['years'])]
        if st['years'] == [2026]:
            i4e, w_e = idw4(st['lat'], st['lon'], [(la, lo) for la in EL_LATS for lo in EL_LONS])
            d_elev, asp, zdem = station_static(st['lat'], st['lon'])
            d26 = pd.DataFrame({'date': el_dates})
            d26['V0'] = er_t26[np.argmin([abs(n[0] - st['lat']) + abs(n[1] - st['lon']) for n in ER_NODES])]
            d26['V1'] = w_e @ el_t26[i4e]
            d26['V2'] = d26['V1'] + d_elev
            d26['V3'] = d26['V2'] + A_ASP * asp
            d26['V4'] = d26['V2'] + A_ASP * f_rad26 * asp
            m = obs.merge(d26, on='date', how='inner').dropna(subset=['t_obs'])
        else:
            ser, zdem = station_series(st['lat'], st['lon'], dates, el_t, er_t, er_swr)
            m = obs.merge(ser, on='date', how='inner').dropna(subset=['t_obs'])
        res = metrics(m)
        # seasonal sums per observation year
        sat_err = {}
        for yr, g in m.groupby(m['date'].dt.year):
            sat_err[int(yr)] = {
                'obs': float(np.where(g['t_obs'] > 10, g['t_obs'], 0).sum()),
                'V2': float(np.where(g['V2'] > 10, g['V2'], 0).sum()),
                'V4': float(np.where(g['V4'] > 10, g['V4'], 0).sum())}
        res['SAT_by_year'] = sat_err
        res['z_dem'] = float(zdem)
        results[name] = res
        print(name, json.dumps({k: (round(x, 3) if isinstance(x, float) else x)
                                for k, x in res.items() if isinstance(x, (int, float))},
                               ensure_ascii=False), flush=True)

    # --- b calibration: pooled bias of V2 over all 2026 + multi-year obs ---
    biases = []
    for name, st in STATIONS.items():
        obs = pd.read_csv(st['obs'])
        obs.columns = ['date', 't_obs'] + list(obs.columns[2:])
        obs['date'] = pd.to_datetime(obs['date'])
        obs = obs[obs['date'].dt.month.between(*st['months'])]
        obs = obs[obs['date'].dt.year.isin(st['years'])]
        if st['years'] == [2026]:
            i4e, w_e = idw4(st['lat'], st['lon'], [(la, lo) for la in EL_LATS for lo in EL_LONS])
            d_elev, asp, _ = station_static(st['lat'], st['lon'])
            d26 = pd.DataFrame({'date': el_dates})
            d26['V2'] = w_e @ el_t26[i4e] + d_elev
            m = obs.merge(d26, on='date', how='inner').dropna(subset=['t_obs'])
        else:
            ser, _ = station_series(st['lat'], st['lon'], dates, el_t, er_t, er_swr)
            m = obs.merge(ser, on='date', how='inner').dropna(subset=['t_obs'])
        biases.append((m['V2'] - m['t_obs']).mean())
    results['b_calibration'] = {'per_station_bias_V2': [float(b) for b in biases],
                              'b_fit': float(-np.mean(biases))}

    with open(f'{SCR}/ablation_results.json', 'w') as f:
        json.dump(results, f, indent=1)
    print('saved ablation_results.json')


if __name__ == '__main__':
    main()
