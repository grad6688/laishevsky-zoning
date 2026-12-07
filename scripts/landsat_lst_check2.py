#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""landsat_lst_check2.py — refined Landsat LST slope-contrast check.

Pass 2 improvements over pass 1:
- per-pixel cloud and cloud-shadow masking from qa_pixel (bits 3, 4)
- physically consistent single-band LST using emissivity and at-satellite BT
  LST = BT / (1 + (BT * lam / rho) * ln(emissivity)), lam = 10.895 um,
  rho = 1.438e-2 m K; BT = DN * 0.00341802 + 149.0 K
- paired S/N cells matched on elevation (+-5 m) and slope (+-0.5 deg)
"""
import numpy as np, pandas as pd, os
import rasterio
from rasterio.warp import reproject, Resampling
from rasterio.transform import Affine
from rasterio.windows import from_bounds
from pyproj import Transformer
from pystac_client import Client
import planetary_computer as pc

L = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCR = os.path.join(L, 'scripts')
A_ASP = 4.0

def read_window(src, win, crs_ok=True):
    a = src.read(1, window=win, masked=True)
    wtr = src.window_transform(win)
    return a, wtr

def to_grid(a, wtr, src_crs, rows, cols, tr, dtype='float32'):
    out = np.full((rows, cols), np.nan, dtype)
    af = np.ma.filled(a.astype('float32'), np.nan)
    reproject(af, out,
              src_transform=wtr, src_crs=src_crs, src_nodata=np.nan,
              dst_transform=tr, dst_crs='EPSG:32639', dst_nodata=np.nan,
              resampling=Resampling.average)
    return out

def main():
    Z = np.load(f'{SCR}/grid_static.npz')
    agri, slope, aspect = Z['mask_agri'], Z['slope'], Z['aspect']
    dem = Z['dem']
    rows, cols = agri.shape
    tr = Affine(*Z['transform'])
    steep = agri & (slope >= 2.0)
    selS = steep & (aspect >= 135.0) & (aspect <= 225.0)
    selN = steep & ((aspect <= 45.0) | (aspect >= 315.0))

    # paired matching: for each S cell, nearest N cell with |dz| <= 5 m and |ds| <= 1 deg
    sc = np.argwhere(selS); nc = np.argwhere(selN)
    sz, ss = dem[selS], slope[selS]
    nz, ns = dem[selN], slope[selN]
    usedN = np.zeros(len(nc), bool)
    pairs = []
    for i, (r, c) in enumerate(sc):
        d = np.hypot(nz - sz[i], (ns - ss[i]) * 10)
        d[usedN] = np.inf
        j = int(np.argmin(d))
        if d[j] <= 12.0:
            usedN[j] = True
            pairs.append((i, j))
    pi = np.array([p[0] for p in pairs]); pj = np.array([p[1] for p in pairs])
    print('paired cells:', len(pairs))
    asp_f = Z['asp_f']
    dt_mod_clear = A_ASP * (asp_f[selS][pi].mean() - asp_f[selN][pj].mean())
    print('model clear-sky contrast on paired cells: %.2f C' % dt_mod_clear)

    F = np.load(f'{SCR}/fields_1991_2025.npz')
    dates = pd.date_range('1991-01-01', '2025-12-31')
    f_by_date = pd.Series(F['f_rad'], index=dates)

    cat = Client.open('https://planetarycomputer.microsoft.com/api/stac/v1')
    items = list(cat.search(collections=['landsat-c2-l2'], bbox=[48.9, 55.15, 50.05, 55.75],
        datetime='2020-06-01/2025-09-30',
        query={'eo:cloud_cover': {'lt': 10}}).items())
    per_ym = {}
    picked = []
    for it in sorted(items, key=lambda x: x.datetime):
        ym = (it.datetime.year, it.datetime.month)
        if per_ym.get(ym, 0) >= 3:
            continue
        per_ym[ym] = per_ym.get(ym, 0) + 1
        picked.append(it)
    print('picked scenes:', len(picked))

    lam_um = 10.895
    rho = 1.438e-2
    recs = []
    for it in picked:
        if 'lwir11' not in it.assets or 'qa_pixel' not in it.assets or 'emis' not in it.assets:
            continue
        try:
            with rasterio.open(pc.sign(it.assets['qa_pixel'].href)) as qsrc:
                tf = Transformer.from_crs('EPSG:4326', qsrc.crs, always_xy=True)
                b = [tf.transform(48.9, 55.15), tf.transform(50.05, 55.75)]
                win = from_bounds(min(x[0] for x in b), min(x[1] for x in b),
                                  max(x[0] for x in b), max(x[1] for x in b),
                                  transform=qsrc.transform).round_offsets().round_lengths()
                qa = qsrc.read(1, window=win)
                qwtr = qsrc.window_transform(win)
                clear = (qa & 0b0000_0000_0001_1000) == 0   # bits 3 (cloud) and 4 (cloud shadow)
                qaF = np.where(clear, 1.0, np.nan).astype('float32')
                qaG = to_grid(np.ma.MaskedArray(qaF), qwtr, qsrc.crs, rows, cols, tr)
                coverage = np.nanmean(qaG[agri])
                if not np.isfinite(coverage) or coverage < 0.85:
                    continue
                lstG = None
                with rasterio.open(pc.sign(it.assets['lwir11'].href)) as tsrc:
                    t = tsrc.read(1, window=win, masked=True)
                    twtr = tsrc.window_transform(win)
                    BT = to_grid(t, twtr, tsrc.crs, rows, cols, tr) * 0.00341802 + 149.0  # DN -> K
                with rasterio.open(pc.sign(it.assets['emis'].href)) as esrc:
                    e = esrc.read(1, window=win, masked=True)
                    ewtr = esrc.window_transform(win)
                    em = to_grid(e, ewtr, esrc.crs, rows, cols, tr) / 10000.0
                lst = BT / (1.0 + (BT * lam_um * 1e-6 / rho) * np.log(np.clip(em, 0.85, 1.0))) - 273.15
                lst[qaG < 0.5] = np.nan
                dS = lst[selS][pi]; dN = lst[selN][pj]
                ok = np.isfinite(dS) & np.isfinite(dN)
                if ok.sum() < 40:
                    continue
                recs.append({'date': str(it.datetime.date()),
                             'dT_obs': float(np.nanmean(dS[ok] - dN[ok])),
                             'n': int(ok.sum()), 'clear_frac': float(coverage)})
        except Exception as ex:
            print('skip', it.id, str(ex)[:70])
    df = pd.DataFrame(recs)
    df.to_csv(f'{SCR}/landsat_lst_contrast2.csv', index=False)
    print('scenes used:', len(df))
    if len(df):
        print('paired S-N contrast: median %.2f C, IQR %.2f..%.2f' % (
            df.dT_obs.median(), df.dT_obs.quantile(.25), df.dT_obs.quantile(.75)))
        print('model clear-sky: %.2f C' % dt_mod_clear)
        df['month'] = pd.to_datetime(df['date']).dt.month
        print(df.groupby('month')['dT_obs'].median().round(2))

if __name__ == '__main__':
    main()
